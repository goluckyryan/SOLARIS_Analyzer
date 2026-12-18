#!/usr/bin/env python3
"""solConvertor: old HELIOS raw data (GRETINA digitizer, GEB files) -> SOLARIS .sol (PHA, Minimum or OneTrace).

    cleopatra/solConvertor.py ~/ExpData/h097_16N_dp 1 21          # runs 1 and 21
    cleopatra/solConvertor.py ~/ExpData/h097_16N_dp 3-7 -M 100     # runs 3..7
    cleopatra/solConvertor.py ~/ExpData/h097_16N_dp 21 --run 5     # HELIOS run 21 written as run 5
    cleopatra/solConvertor.py ~/ExpData/h097_16N_dp 1 --trace      # with the traces (OneTrace format)

Input: <exp>_run_<RRR>.gtd<NN>_<PPP>_<BBBB> in the source folder, one digitizer board BBBB per file, the
parts PPP of a board read in turn. Output: ./convertedSol/ under the CURRENT folder:
    <exp>_<run:03d>_<bd:02d>_<board>_<part>.sol bd = board - 101 (the digios id = board*10 + ch - 1010,
                                               so a digios mapping.h row of 10 channels = a Mapping.h row)
    expInfo.jsonc                               expName, runID = the highest run converted
A run's old .sol files in convertedSol/ are removed before it is written.

What is kept of a hit (everything else is dropped; the trace too, unless --trace):
    channel    = payload word 0 [3:0]
    energy     = |post_rise - pre_rise| / M, rounded (M = energy-filter M of the digitizer setting, -M);
                 the sums are over M samples, so this is the pulse height in ADC units, either polarity
    timestamp  = GEB header timestamp x 10 (100 MHz ticks -> ns, as .sol)
    pre_rise   = word 7 [23:0];  post_rise = word 7 [31:24] | word 8 [15:0] << 8
                 (digios EventBuilder/GEBSort shift word 7 by 28, not 24, and lose 4 bits of post_rise)
    trace      = --trace only: words 13 .. packet length - 1 (word 0 [26:16]), two samples per word, the low
                 half first, 14 bits each (bit 14 marks the filter-window samples: masked off); the length
                 can differ per board and run. Written as OneTrace (analog probe type 0 = ADC, int32 per
                 sample, so about twice the size of the GEB file); fine timestamp and flags are 0.
Minimum format without --trace (11 bytes per hit). A new .sol part starts at 2 GB, as in the DAQ.
Each board's hits are sorted by time (the GEB files are slightly out of order) and exact duplicates
(same timestamp, channel, pre and post rise) are dropped: every HELIOS file starts with one.
"""
import os
import re
import struct
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent


def _use_project_python():
    """Re-run with the repo's .venv Python (numpy), or $SOLARIS_PYTHON."""
    if os.environ.get("_SOLARIS_REEXEC"):
        return
    target = os.environ.get("SOLARIS_PYTHON") or str(_HERE.parent / ".venv" / "bin" / "python")
    if not os.path.isfile(target) or not os.access(target, os.X_OK):
        return
    if os.path.realpath(sys.prefix) == os.path.realpath(str(Path(target).parent.parent)):
        return
    os.environ["_SOLARIS_REEXEC"] = "1"
    os.execv(target, [target, str(Path(__file__).resolve())] + sys.argv[1:])


if __name__ == "__main__":
    _use_project_python()
for _p in (_HERE, _HERE.parent / "armory"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import numpy as np  # noqa: E402

import solGen  # noqa: E402  block_dtype, write_expinfo

OUT_DIR = "convertedSol"
GEB_TYPE = 14                    # GEB type of a digitizer hit
HEADER_WORDS = 13                # payload words before the trace
TICK_NS = 10                     # GRETINA digitizer clock 100 MHz
FIRST_BOARD = 101                # bd = board - FIRST_BOARD
MAX_FILE_BYTES = 2 * 1024 ** 3   # a new .sol part at 2 GB, as the DAQ
FILE_RE = re.compile(r"^(?P<exp>.+)_run_(?P<run>\d+)\.gtd(?P<gtd>\d+)_(?P<part>\d+)_(?P<board>\d+)$")


class ConvError(Exception):
    pass


# =============================================================================================== input
def find_runs(src):
    """{run: {board: [(part, path)...]}} and the experiment names seen."""
    runs, exps = {}, set()
    for p in sorted(Path(src).iterdir()):
        m = FILE_RE.match(p.name)
        if not m or not p.is_file():
            continue
        exps.add(m["exp"])
        runs.setdefault(int(m["run"]), {}).setdefault(int(m["board"]), []).append((int(m["part"]), p))
    for boards in runs.values():
        for parts in boards.values():
            parts.sort()
    return runs, exps


def record_offsets(buf, path, warn):
    """Offsets of the GEB records in buf, walking the length field; stops at a bad or cut-off record."""
    n = len(buf)
    up = struct.Struct("<II").unpack_from
    offs = []
    pos = 0
    while pos + 16 <= n:
        typ, ln = up(buf, pos)
        if typ != GEB_TYPE or ln < 4 * HEADER_WORDS or ln % 4:
            warn(f"{path.name}: bad GEB header (type {typ}, length {ln}) at byte {pos} of {n}; rest skipped")
            break
        if pos + 16 + ln > n:
            warn(f"{path.name}: last record cut off at byte {pos} of {n}; skipped")
            break
        offs.append(pos)
        pos += 16 + ln
    return np.asarray(offs, np.int64)


def _be32(a, o):
    """big-endian uint32 at byte offsets o of the uint8 array a."""
    return ((a[o].astype(np.uint32) << 24) | (a[o + 1].astype(np.uint32) << 16)
            | (a[o + 2].astype(np.uint32) << 8) | a[o + 3].astype(np.uint32))


def _le64(a, o):
    v = np.zeros(len(o), np.uint64)
    for k in range(8):
        v |= a[o + k].astype(np.uint64) << np.uint64(8 * k)
    return v


def _le32(a, o):
    return (a[o].astype(np.uint32) | (a[o + 1].astype(np.uint32) << 8)
            | (a[o + 2].astype(np.uint32) << 16) | (a[o + 3].astype(np.uint32) << 24))


class Board:
    """One board's hits, time-sorted, duplicates dropped: ts_ns, ch, e; and for the traces the file (an
    index into maps), payload offset and sample count of every hit."""

    def __init__(self, ts_ns, ch, e, fidx, pay, nsamp, maps):
        self.ts_ns, self.ch, self.e = ts_ns, ch, e
        self.fidx, self.pay, self.nsamp, self.maps = fidx, pay, nsamp, maps

    def __len__(self):
        return len(self.ts_ns)


def read_board(board, parts, M, st, warn):
    """All hits of one board (its parts in turn) -> Board, or None when there is no hit."""
    TS, CH, PRE, POST, FI, PAY, NS, maps = [], [], [], [], [], [], [], []
    for _, path in parts:
        if path.stat().st_size == 0:
            continue
        a = np.memmap(path, dtype=np.uint8, mode="r")
        o = record_offsets(a, path, warn)
        if len(o) == 0:
            continue
        p = o + 16                                       # payload
        ts = _le64(a, o + 8)
        w0 = _be32(a, p)
        w7 = _be32(a, p + 28).astype(np.int64)
        w8 = _be32(a, p + 32).astype(np.int64)
        nw = np.minimum((w0 >> 16) & 0x7FF, _le32(a, o + 4) // 4).astype(np.int64)   # packet length, words
        st["headerTypes"].update(np.unique((_be32(a, p + 8) >> 16) & 0xF).tolist())
        bd = (w0 >> 4) & 0xFFF
        bad = bd != board
        if bad.any():
            warn(f"{path.name}: {int(bad.sum())} hits from board(s) {np.unique(bd[bad]).tolist()}, "
                 f"not {board}; dropped")
            keep = ~bad
            ts, w0, w7, w8, p, nw = ts[keep], w0[keep], w7[keep], w8[keep], p[keep], nw[keep]
        TS.append(ts)
        CH.append((w0 & 0xF).astype(np.uint8))
        PRE.append(w7 & 0xFFFFFF)
        POST.append(((w7 >> 24) & 0xFF) | ((w8 & 0xFFFF) << 8))
        FI.append(np.full(len(ts), len(maps), np.int32))
        PAY.append(p)
        NS.append(2 * np.maximum(nw - HEADER_WORDS, 0))
        maps.append(a)
    if not TS:
        return None
    ts, ch, pre, post, fidx, pay, nsamp = (np.concatenate(x) for x in (TS, CH, PRE, POST, FI, PAY, NS))
    n = len(ts)
    st["outOfOrder"] = int((np.diff(ts.astype(np.int64)) < 0).sum()) if n > 1 else 0

    order = np.lexsort((post, pre, ch, ts))              # by time; identical hits next to each other
    ts, ch, pre, post = ts[order], ch[order], pre[order], post[order]
    dup = np.zeros(n, bool)
    if n > 1:
        dup[1:] = (ts[1:] == ts[:-1]) & (ch[1:] == ch[:-1]) & (pre[1:] == pre[:-1]) & (post[1:] == post[:-1])
    st["duplicates"] = int(dup.sum())
    keep = order[~dup]
    ts, ch, pre, post = ts[~dup], ch[~dup], pre[~dup], post[~dup]
    fidx, pay, nsamp = fidx[keep], pay[keep], nsamp[keep]

    diff = post - pre
    st["negative"] = int((diff < 0).sum())
    e = np.rint(np.abs(diff) / M)
    over = e > 0xFFFF
    st["clipped"] = int(over.sum())
    e[over] = 0xFFFF

    ts_ns = ts * np.uint64(TICK_NS)
    if len(ts_ns) and int(ts_ns[-1]) >= 1 << 48:
        raise ConvError(f"board {board}: timestamp {int(ts_ns[-1])} ns does not fit the 48-bit .sol field")
    st["hits"] = len(ts_ns)
    st["channels"] = np.unique(ch).tolist()
    st["traceLengths"] = np.unique(nsamp).tolist()
    return Board(ts_ns, ch, e.astype(np.uint16), fidx, pay, nsamp, maps)


# =============================================================================================== output
class PartWriter:
    """base_000.sol, base_001.sol, ...: a new part when the next block would pass MAX_FILE_BYTES."""

    def __init__(self, base):
        self.base, self.paths, self.f, self.size = base, [], None, 0
        self._next()

    def _next(self):
        if self.f:
            self.f.close()
        self.paths.append(Path(f"{self.base}_{len(self.paths):03d}.sol"))
        self.f = open(self.paths[-1], "wb")
        self.size = 0

    def write(self, rec):
        """rec: blocks of one size."""
        while len(rec):
            fit = (MAX_FILE_BYTES - self.size) // rec.dtype.itemsize
            if fit <= 0:
                self._next()
                continue
            rec[:fit].tofile(self.f)
            self.size += rec[:fit].nbytes
            rec = rec[fit:]

    def close(self):
        self.f.close()
        return self.paths


def _fill_common(rec, fmt, B, sel):
    rec["id"] = 0xAA00 + solGen.FORMATS[fmt]
    rec["ch"] = B.ch[sel]
    rec["energy"] = B.e[sel]
    ts = B.ts_ns[sel]
    rec["ts_lo"] = ts & np.uint64(0xFFFFFFFF)
    rec["ts_hi"] = (ts >> np.uint64(32)) & np.uint64(0xFFFF)


def trace_samples(B, sel, L):
    """(len(sel), L) int32 ADC samples of the hits sel, all with L samples."""
    out = np.empty((len(sel), L), np.int32)
    if L == 0:
        return out
    col = 4 * HEADER_WORDS + 4 * np.arange(L // 2, dtype=np.int64)
    for f in np.unique(B.fidx[sel]):
        rows = np.flatnonzero(B.fidx[sel] == f)
        w = _be32(B.maps[f], B.pay[sel[rows]][:, None] + col[None, :])
        out[rows, 0::2] = w & 0x3FFF                     # low half first
        out[rows, 1::2] = (w >> 16) & 0x3FFF
    return out


def write_board(base, B, trace):
    """-> base_000.sol, ...: Minimum format, or OneTrace with --trace."""
    W = PartWriter(base)
    if not trace:
        dt = solGen.block_dtype("minimum", False)
        rec = np.zeros(len(B), dt)
        _fill_common(rec, "minimum", B, slice(None))
        W.write(rec)
        return W.close()
    # OneTrace: blocks of one trace length at a time, a bounded number of samples in memory
    chunk = max(1, 4_000_000 // max(1, int(B.nsamp.max())))
    for s in range(0, len(B), chunk):
        idx = np.arange(s, min(s + chunk, len(B)))
        ns = B.nsamp[idx]
        cut = np.flatnonzero(np.diff(ns)) + 1            # runs of equal length, time order kept
        for run in np.split(idx, cut):
            L = int(B.nsamp[run[0]])
            rec = np.zeros(len(run), solGen.block_dtype("onetrace", False, L))
            _fill_common(rec, "onetrace", B, run)
            rec["traceLen"] = L
            rec["ap_type0"] = 0                          # ADC
            rec["ap0"] = trace_samples(B, run, L)
            W.write(rec)
    return W.close()


def convert_run(exp, run, boards, out_dir, M, trace, log):
    old = sorted(out_dir.glob(f"{exp}_{run:03d}_*.sol"))
    for p in old:
        p.unlink()
    if old:
        log(f"  removed {len(old)} old .sol file(s) of run {run}")
    total = 0
    for board in sorted(boards):
        bd = board - FIRST_BOARD
        if bd < 0:
            raise ConvError(f"board {board} < {FIRST_BOARD}: no board index")
        st = {"headerTypes": set()}
        notes = []
        got = read_board(board, boards[board], M, st, notes.append)
        for n in notes:
            log(f"\033[1;33m  {n}\033[m")
        if got is None:
            log(f"  board {board}: no hits")
            continue
        files = write_board(out_dir / f"{exp}_{run:03d}_{bd:02d}_{board}", got, trace)
        del got
        total += st["hits"]
        extra = [f"{k} {st[k]}" for k in ("duplicates", "outOfOrder", "negative", "clipped") if st[k]]
        if trace:
            extra.append(f"traceLen {st['traceLengths']}")
        log(f"  board {board} (bd {bd:2d})  ch {st['channels']}  hits {st['hits']:9d}"
            f"  headerType {sorted(st['headerTypes'])}  {', '.join(extra)}  -> {', '.join(f.name for f in files)}")
    return total


def parse_runs(tokens):
    runs = []
    for t in tokens:
        m = re.fullmatch(r"(\d+)(?:-(\d+))?", t)
        if not m:
            raise ConvError(f"bad run {t!r}: expected N or N-M")
        a = int(m[1])
        b = int(m[2]) if m[2] else a
        runs += range(min(a, b), max(a, b) + 1)
    return sorted(set(runs))


def main(argv=None):
    import argparse
    p = argparse.ArgumentParser(prog="solConvertor.py", description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split("\n\n", 1)[1])
    p.add_argument("src", help="folder of the HELIOS GEB files")
    p.add_argument("runs", nargs="+", help="run numbers: N or N-M")
    p.add_argument("-M", type=float, default=100, help="energy-filter M (samples) of the digitizer setting (default 100)")
    p.add_argument("--exp", help="experiment name for the .sol files (default: from the GEB file names)")
    p.add_argument("--trace", action="store_true", help="keep the traces (OneTrace format, about 2x the GEB size)")
    p.add_argument("--run", type=int, help="run number of the .sol files (default: the HELIOS run); one run only")
    opt = p.parse_args(argv)
    try:
        if opt.M <= 0:
            raise ConvError("-M must be > 0")
        runs = parse_runs(opt.runs)
        if opt.run is not None:
            if len(runs) != 1:
                raise ConvError(f"--run renumbers one run; {len(runs)} runs given")
            if not 0 <= opt.run <= 999:
                raise ConvError("--run must be 0..999")
        found, exps = find_runs(opt.src)
        if not found:
            raise ConvError(f"no <exp>_run_<RRR>.gtd<NN>_<PPP>_<BBBB> files in {opt.src}")
        exp = opt.exp
        if exp is None:
            if len(exps) > 1:
                raise ConvError(f"several experiment names in {opt.src}: {sorted(exps)}; pick one with --exp")
            exp = exps.pop()
        out_dir = Path.cwd() / OUT_DIR
        out_dir.mkdir(exist_ok=True)
        print(f"solConvertor: {opt.src} -> {out_dir}/  (exp {exp}, M {opt.M:g}, {'OneTrace' if opt.trace else 'Minimum'})")
        done = []
        for run in runs:
            if run not in found:
                print(f"\033[1;33mrun {run}: no files, skipped\033[m")
                continue
            out_run = run if opt.run is None else opt.run
            print(f"run {run}:" if out_run == run else f"run {run} -> run {out_run}:")
            n = convert_run(exp, out_run, found[run], out_dir, opt.M, opt.trace, print)
            print(f"  {n} hits")
            done.append(out_run)
        if not done:
            raise ConvError("no run converted")
        for note in solGen.write_expinfo(out_dir, exp, max(done)):
            print(f"\033[1;33m{note}\033[m")
    except (ConvError, OSError) as e:
        print(f"ERR {e}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
