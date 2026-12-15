#!/usr/bin/env python3
"""solGen: synthetic SOLARIS runs written as the DAQ's .sol files, for DEVELOPMENT only (testing the event
builders and Monitor without beam). Not part of the Solaris CLI; run it directly:

    cleopatra/solGen.py                       # physics: ./transfer.root, else working/transfer.root (SimTransfer)
    cleopatra/solGen.py --toy 100000          # no simulation needed: random array + recoil events
    cleopatra/solGen.py --help                # all options

What is written (--out-dir, default ./solgen):
    <exp>_<run>_<bd>_<sn>_<idx>.sol   one stream per board of Mapping.h, named as MainWindow::StartACQ names
                                     them; split at --max-file-mb like the DAQ's MaxOutFileSize rollover
    expInfo.jsonc                     expName and runID, as the DAQ keeps it in its raw-data folder

The tests (tests/solgen, tests/builder) import this module: generate() also returns the truth of every hit
and event in memory, which they compare the builders' output against. Nothing else is written.

The .sol layout is the one Aux/SolReader.h reads (SOLARIS_DAQ docs/sol-file-format.md): blocks of a 2-byte
identifier 0xAA00 | format (+0x10 for PSD), little-endian, packed; 6-byte timestamp in ns, a multiple of the
board tick; fine timestamp = the 10-bit fraction of a tick times tick2ns (the DAQ's 1/1024 ns convention).
Each board's stream is sorted by time, as a digitizer's is.

How the energies are made: one gain for every channel, ADC_PER_MEV = 250 ch/MeV, no offsets, no
correction_*.dat read or written. From the simulated E [MeV] and detX in [-1, 1] (x01 = (detX + 1) / 2):
    xCal = x01 upstream (firstPos < 0), 1 - x01 downstream
    e = 250 E;   xf = e xCal;   xn = e (1 - xCal)        (so xf + xn = e, and xCal = xf / e)
Recoil: a hit when innerR <= rhoRecoil <= outerR; the sector (of NRDT / 2) from the azimuth; TB is split into
the dE and E deposits of the Si telescope (dE_um, E_um of config.jsonc) with pycatima; rdt[2s] = E, rdt[2s+1]
= dE, as Monitor reads them; channel = 250 x deposit [MeV]. A value above 65535 (262 MeV) is not written.
"""
import hashlib
import math
import os
import re
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent


def _use_project_python():
    """Re-run with the repo's .venv Python (numpy, uproot, pycatima), or $SOLARIS_PYTHON."""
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
for _p in (_HERE, _HERE.parent / "armory"):          # jsonc, configcheck, recoil; expinfo
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import numpy as np  # noqa: E402


class GenError(Exception):
    pass


# =============================================================================================== Mapping.h
def _strip_comments(text):
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    return re.sub(r"//[^\n]*", "", text)


def _braced_list(code, name, path):
    m = re.search(r"\b" + name + r"\s*=\s*\{([^}]*)\}", code)
    if not m:
        raise GenError(f"{path}: no '{name} = {{...}}'")
    return m.group(1)


class Mapping:
    """working/Mapping.h, read the way the compiled code sees it (comments removed first). The DAQ panel
    parses the same file by its //C markers; both read the same numbers."""

    def __init__(self, path):
        self.path = str(path)
        try:
            self.text = Path(path).read_text(encoding="utf-8")
        except OSError as e:
            raise GenError(f"cannot read {path}: {e.strerror}") from None
        code = _strip_comments(self.text)
        self.detTypeName = re.findall(r'"([^"]*)"', _braced_list(code, "detTypeName", path))
        self.detMaxID = [int(v) for v in re.findall(r"-?\d+", _braced_list(code, "detMaxID", path))]
        try:
            self.detParity = [int(v) for v in re.findall(r"-?\d+", _braced_list(code, "detParity", path))]
        except GenError:
            self.detParity = [1] * len(self.detTypeName)
        if not (len(self.detTypeName) == len(self.detMaxID) == len(self.detParity)) or not self.detTypeName:
            raise GenError(f"{path}: detTypeName, detMaxID and detParity must have the same length")
        if any(b <= a for a, b in zip(self.detMaxID, self.detMaxID[1:])) or self.detMaxID[0] <= 0:
            raise GenError(f"{path}: detMaxID must be increasing and > 0")

        m = re.search(r"\bmap\s*=\s*\{", code)
        if not m:
            raise GenError(f"{path}: no 'map = {{...}}'")
        depth, i = 1, m.end()
        while i < len(code) and depth:
            depth += {"{": 1, "}": -1}.get(code[i], 0)
            i += 1
        if depth:
            raise GenError(f"{path}: unbalanced braces in map")
        boards = re.findall(r"\{([^{}]*)\}", code[m.end():i - 1])
        self.map = [[int(v) for v in re.findall(r"-?\d+", b)] for b in boards]
        if not self.map:
            raise GenError(f"{path}: map has no board")

        self.where = {}                         # detID -> (board, channel)
        for bd, row in enumerate(self.map):
            for ch, d in enumerate(row):
                if d < 0:
                    continue
                if d in self.where:
                    b0, c0 = self.where[d]
                    raise GenError(f"{path}: detID {d} is on board {b0} ch {c0} and on board {bd} ch {ch}")
                self.where[d] = (bd, ch)
        self.detNum = [0] * len(self.detTypeName)
        for d in self.where:
            k = self.type_of(d)
            if k >= 0:
                self.detNum[k] += 1

    def base(self, k):
        return 0 if k == 0 else self.detMaxID[k - 1]

    def type_of(self, detID):
        for k, hi in enumerate(self.detMaxID):
            if self.base(k) <= detID < hi:
                return k
        return -1

    def type_index(self, name):
        if name not in self.detTypeName:
            raise GenError(f"{self.path}: no detector type '{name}' in detTypeName {self.detTypeName}")
        return self.detTypeName.index(name)

    def locate(self, name, slot):
        """(board, channel) of slot `slot` of type `name`, or None when that detID is not in map."""
        return self.where.get(self.base(self.type_index(name)) + slot)

    def unmapped(self):
        """[(board, channel)] of every -1 entry."""
        return [(bd, ch) for bd, row in enumerate(self.map) for ch, d in enumerate(row) if d < 0]

    def sha1(self):
        return hashlib.sha1(self.text.encode()).hexdigest()


# =============================================================================================== .sol writer
FORMATS = {"all": 0x00, "onetrace": 0x01, "notrace": 0x02, "minimum": 0x03, "minifine": 0x04}


def block_dtype(fmt, psd, trace_len=0):
    """numpy dtype of one block, field for field what SolReader::ReadNextBlock reads (packed, little-endian)."""
    f = [("id", "<u2"), ("ch", "u1"), ("energy", "<u2")]
    if psd:
        f.append(("energy_short", "<u2"))
    f += [("ts_lo", "<u4"), ("ts_hi", "<u2")]               # the 6-byte timestamp
    if fmt in ("all", "onetrace", "notrace", "minifine"):
        f.append(("fine", "<u2"))
    if fmt in ("all", "onetrace", "notrace"):
        f += [("flags_high", "u1"), ("flags_low", "<u2")]
    L = trace_len
    if fmt == "all":
        f += [("downSampling", "u1"), ("board_fail", "u1"), ("flush", "u1"), ("threshold", "<u2"),
              ("event_size", "<u8"), ("aggCounter", "<u4"), ("traceLen", "<u8"),
              ("ap_type", "u1", (2,)), ("dp_type", "u1", (4,)),
              ("ap0", "<i4", (L,)), ("ap1", "<i4", (L,)), ("dp", "u1", (4, L))]
    elif fmt == "onetrace":
        f += [("traceLen", "<u8"), ("ap_type0", "u1"), ("ap0", "<i4", (L,))]
    return np.dtype(f)


# trace model = GeneralSort's fitFunc: baseline + A (1 - exp(-(t-t0)/rise)) exp(-(t-t0)/decay), t >= t0
def pulse(n, amp, t0, rise, decay, baseline):
    t = np.arange(n, dtype=float)[None, :] - np.asarray(t0, float)[:, None]
    amp, rise, decay = (np.asarray(v, float)[:, None] for v in (amp, rise, decay))
    with np.errstate(over="ignore", invalid="ignore"):
        y = amp * (1 - np.exp(-t / rise)) * np.exp(-t / decay)
    return baseline + np.where(t >= 0, y, 0.0)


# =============================================================================================== gain
ADC_PER_MEV = 250.0     # every channel, array and recoil


def array_raw(E, xCal):
    """(e, xf, xn) as float ADC channels for energy E [MeV] at xCal."""
    e = ADC_PER_MEV * np.asarray(E, float)
    return e, e * xCal, e * (1 - xCal)


# =============================================================================================== events
KIND_E, KIND_XF, KIND_XN, KIND_RDT_E, KIND_RDT_DE, KIND_NOISE, KIND_UNMAPPED, KIND_DUP = range(8)
KIND_NAMES = ["e", "xf", "xn", "rdtE", "rdtDE", "noise", "unmapped", "dup"]


class Hits:
    """Hits under construction: parallel lists of numpy arrays, concatenated at the end."""

    def __init__(self):
        self.parts = []

    def add(self, bd, ch, t_ns, energy, event, kind, detID, energy_mev):
        n = len(t_ns)
        if n == 0:
            return
        P = dict(bd=np.broadcast_to(bd, n), ch=np.broadcast_to(ch, n), t=np.asarray(t_ns, float),
                 energy=np.asarray(energy, float), event=np.broadcast_to(event, n),
                 kind=np.broadcast_to(kind, n), detID=np.broadcast_to(detID, n),
                 energy_mev=np.broadcast_to(energy_mev, n))
        self.parts.append({k: np.array(v) for k, v in P.items()})

    def merged(self):
        if not self.parts:
            return {k: np.zeros(0) for k in ("bd", "ch", "t", "energy", "event", "kind", "detID", "energy_mev")}
        return {k: np.concatenate([p[k] for p in self.parts]) for k in self.parts[0]}


def array_layout(mapping, cfg):
    """global detID -> (array index, nPos) for every enabled array of config.jsonc, checked against Mapping.h:
    each array detID must have e, xf and xn channels (a missing one is reported, not fatal)."""
    notes = []
    for t in ("e", "xf", "xn"):
        mapping.type_index(t)
    for A in cfg.arrays:
        if not A.enabled:
            continue
        missing = [d for d in range(A.firstDetID, A.firstDetID + A.numDet)
                   for t in ("e", "xf", "xn") if mapping.locate(t, d) is None]
        if missing:
            notes.append(f"array '{A.name}': {len(missing)} of its e/xf/xn channels are not in Mapping.h "
                         f"(those hits are not written)")
    return notes


def channel_table(mapping, name, n):
    """board and channel arrays (−1 when unmapped) of slots 0..n-1 of type name."""
    bd, ch = np.full(n, -1), np.full(n, -1)
    for s in range(n):
        loc = mapping.locate(name, s)
        if loc:
            bd[s], ch[s] = loc
    return bd, ch


def add_array_hits(hits, mapping, ev, det, E, xCal, t_ns, rng, single_side_frac):
    """e, xf, xn hits of array detectors det (global detID) for events ev."""
    n = mapping.detNum[mapping.type_index("e")]
    e, xf, xn = array_raw(E, xCal)
    keep_xf = np.ones(len(det), bool)
    keep_xn = np.ones(len(det), bool)
    if single_side_frac > 0:
        drop = rng.random(len(det)) < single_side_frac
        side = rng.random(len(det)) < 0.5
        keep_xf &= ~(drop & side)
        keep_xn &= ~(drop & ~side)
    for name, kind, val, keep in (("e", KIND_E, e, None), ("xf", KIND_XF, xf, keep_xf), ("xn", KIND_XN, xn, keep_xn)):
        bd, ch = channel_table(mapping, name, n)
        ok = bd[det] >= 0
        if keep is not None:
            ok &= keep
        hits.add(bd[det][ok], ch[det][ok], t_ns[ok], val[ok], ev[ok], kind,
                 mapping.base(mapping.type_index(name)) + det[ok], E[ok])


def add_recoil_hits(hits, mapping, ev, sector, dE, Er, t_ns):
    """rdt[2s] = E, rdt[2s+1] = dE (Monitor.C's pairing)."""
    k = mapping.type_index("rdt")
    nr = mapping.detNum[k]
    bd, ch = channel_table(mapping, "rdt", nr)
    for off, kind, dep in ((0, KIND_RDT_E, Er), (1, KIND_RDT_DE, dE)):
        slot = 2 * sector + off
        ok = (slot < nr) & np.isfinite(dep) & (dep > 0)
        ok[ok] &= bd[slot[ok]] >= 0
        hits.add(bd[slot[ok]], ch[slot[ok]], t_ns[ok], dep[ok] * ADC_PER_MEV, ev[ok], kind,
                 mapping.base(k) + slot[ok], dep[ok])


def _geometry(cfg):
    """what places a hit: array IDs and positions, recoil detector, Si telescope"""
    arr = [(A.name, A.enabled, A.firstDetID, A.firstPos, tuple(A.pos), A.rowDet, A.length) for A in cfg.arrays]
    return arr, (cfg.recoil_pos, cfg.recoil_innerR, cfg.recoil_outerR, cfg.recoil_dE_um, cfg.recoil_E_um)


def sim_config(opt, notes):
    """The config the events were simulated with (TMacro "config" in transfer.root, which SimTransfer writes):
    the hits must be placed with the geometry that made them. --config is used only when the file has none,
    and otherwise compared: a geometry difference is reported, since Monitor (which reads config.jsonc) then
    reconstructs z with the other positions -- exactly as it would on real data."""
    import configcheck
    import jsonc
    current = None
    try:
        current = configcheck.load_file(opt.config)
        current.source_text = Path(opt.config).read_text(encoding="utf-8")
    except (jsonc.Error, OSError) as e:
        cur_err = str(e)
    text = None
    if not opt.use_config:
        try:
            import uproot
            m = uproot.open(opt.source).get("config")
            if m is not None:
                text = "\n".join(str(s) for s in m.member("fLines"))
        except Exception:                                    # noqa: BLE001  no / unreadable TMacro: fall back
            text = None
    if text is None:
        if current is None:
            raise GenError(cur_err)
        return current, f"{opt.config}"
    try:
        cfg = configcheck.load_text(text, f"{opt.source}:config")
    except jsonc.Error as e:
        raise GenError(f"the config stored in {opt.source} does not load ({e}); --use-config to use {opt.config}") from None
    cfg.source_text = text
    if current is not None and _geometry(current) != _geometry(cfg):
        a, b = _geometry(cfg), _geometry(current)
        diff = [f"array '{x[0]}'" for x, y in zip(a[0], b[0]) if x != y] + (["recoil"] if a[1] != b[1] else [])
        notes.append(f"{opt.config} differs from the config {Path(opt.source).name} was simulated with "
                     f"({', '.join(diff) or 'number of arrays'}): hits placed with the simulated one; Monitor "
                     f"reads {Path(opt.config).name}, so its z will be shifted (rerun Solaris sim to match)")
    return cfg, f"{opt.source}:config"


def physics_events(path, cfg, mapping, rng, opt, notes):
    """Events of a SimTransfer transfer.root -> hits + per-event truth."""
    try:
        import uproot
    except ImportError:
        raise GenError("--from needs uproot (pip install -r requirements.txt, or ./initialSetup); "
                       "--toy works without it") from None
    try:
        tree = uproot.open(path)["tree"]
    except Exception as e:                                  # noqa: BLE001  uproot raises many kinds
        raise GenError(f"cannot read the tree of {path}: {e}") from None
    names = ["hit", "arrayID", "detID", "detRowID", "e", "x", "z", "t", "tB", "TB", "thetaB",
             "rhoRecoil", "xRecoil", "yRecoil", "rID", "bID", "Ex", "thetaCM", "ExCal"]
    missing = [b for b in names if b not in tree.keys()]
    if missing:
        raise GenError(f"{path}: no branch {missing} (made by an older SimTransfer? rerun Solaris sim)")
    stop = None if opt.events <= 0 else opt.events
    T = tree.arrays(names, entry_stop=stop, library="np")
    N = len(T["hit"])
    t0 = opt.t_start_ns + np.cumsum(rng.exponential(1e9 / opt.rate, N))

    # ---- array
    arr = np.where(T["hit"] == 1)[0]
    aID = T["arrayID"][arr]
    det = np.full(len(arr), -1)
    xCal = np.full(len(arr), np.nan)
    for ai, A in enumerate(cfg.arrays):
        m = aID == ai
        if not m.any():
            continue
        det[m] = A.firstDetID + T["detRowID"][arr][m] * len(A.pos) + T["detID"][arr][m]
        x01 = (T["x"][arr][m] + 1) / 2
        xCal[m] = x01 if A.firstPos < 0 else 1 - x01
    ok = (det >= 0) & (det < mapping.detNum[mapping.type_index("e")])
    if (~ok).any():
        notes.append(f"{int((~ok).sum())} array hits have a detID outside e[] of Mapping.h: skipped")
    arr, det, xCal = arr[ok], det[ok], xCal[ok]
    t_arr = t0[arr] + T["t"][arr] + rng.normal(0, opt.jitter_ns, len(arr))
    add_array_hits(HITS, mapping, arr, det, T["e"][arr], xCal, t_arr, rng, opt.single_side_frac)

    # ---- recoil
    nSec = mapping.detNum[mapping.type_index("rdt")] // 2
    rho, TB = T["rhoRecoil"], T["TB"]
    rec = np.where(np.isfinite(rho) & (rho >= cfg.recoil_innerR) & (rho <= cfg.recoil_outerR)
                   & np.isfinite(TB) & (TB > 0))[0]
    dE = np.full(N, np.nan)
    Er = np.full(N, np.nan)
    sector = np.full(N, -1)
    if nSec > 0 and len(rec):
        phi = np.mod(np.arctan2(T["yRecoil"][rec], T["xRecoil"][rec]), 2 * math.pi)
        sector[rec] = np.minimum((phi / (2 * math.pi / nSec)).astype(int), nSec - 1)
        cosi = np.cos(np.radians(T["thetaB"][rec]))
        split = None
        try:
            import recoil
            tables = recoil.Tables(cfg)
            split = "pycatima"
        except ImportError:
            pass
        rIDs = T["rID"][rec]
        for r in np.unique(rIDs):
            m = rIDs == r
            if split == "pycatima":
                try:
                    R = cfg.channels[int(r)]
                    S = tables.si(R.heavyA, R.heavyZ, float(np.nanmax(TB[rec][m])))
                    a, b, _ = recoil.telescope(S, TB[rec][m], cosi[m], cfg.recoil_dE_um, cfg.recoil_E_um)
                except ImportError:
                    split = None
            if split != "pycatima":
                a, b = TB[rec][m] * opt.dE_fraction, TB[rec][m] * (1 - opt.dE_fraction)
            dE[rec[m]], Er[rec[m]] = a, b
        if split != "pycatima":
            notes.append(f"pycatima not available: recoil dE = {opt.dE_fraction:g} * TB (--dE-fraction)")
        t_rec = t0[rec] + T["tB"][rec] + rng.normal(0, opt.jitter_ns, len(rec))
        add_recoil_hits(HITS, mapping, rec, sector[rec], dE[rec], Er[rec], t_rec)

    ev_det = np.full(N, -1)
    ev_x = np.full(N, np.nan)
    ev_det[arr], ev_x[arr] = det, xCal
    truth = dict(t0=t0, rID=T["rID"], bID=T["bID"], Ex=T["Ex"], thetaCM=T["thetaCM"], ExCal=T["ExCal"],
                 hit=T["hit"], e=np.where(ev_det >= 0, T["e"], np.nan), z=np.where(ev_det >= 0, T["z"], np.nan),
                 detID=ev_det, xCal=ev_x, sector=sector, rdtDE=dE, rdtE=Er)
    return truth, t0[-1] if N else opt.t_start_ns


def toy_events(n, mapping, rng, opt):
    """Random events, no simulation: an array detector with e, xf, xn all mapped, E ~ U(1, 9) MeV,
    xCal ~ U(0.05, 0.95); a recoil hit (random sector, dE, E) with probability 0.7."""
    cand = [s for s in range(mapping.detNum[mapping.type_index("e")]) if all(mapping.locate(t, s) for t in ("e", "xf", "xn"))]
    if not cand:
        raise GenError("--toy: no detID has e, xf and xn all in Mapping.h")
    t0 = opt.t_start_ns + np.cumsum(rng.exponential(1e9 / opt.rate, n))
    ev = np.arange(n)
    det = rng.choice(np.array(cand), n)
    E = rng.uniform(1, 9, n)
    xCal = rng.uniform(0.05, 0.95, n)
    add_array_hits(HITS, mapping, ev, det, E, xCal, t0 + 20 + rng.normal(0, opt.jitter_ns, n), rng,
                   opt.single_side_frac)
    nSec = mapping.detNum[mapping.type_index("rdt")] // 2
    sector = np.full(n, -1)
    dE = np.full(n, np.nan)
    Er = np.full(n, np.nan)
    if nSec:
        r = rng.random(n) < 0.7
        sector[r] = rng.integers(0, nSec, int(r.sum()))
        dE[r] = rng.uniform(25, 60, int(r.sum()))
        Er[r] = rng.uniform(40, 120, int(r.sum()))
        rr = np.where(r)[0]
        add_recoil_hits(HITS, mapping, rr, sector[rr], dE[rr], Er[rr], t0[rr] + 22 + rng.normal(0, opt.jitter_ns, len(rr)))
    truth = dict(t0=t0, e=E, xCal=xCal, detID=det, sector=sector, rdtDE=dE, rdtE=Er)
    return truth, t0[-1] if n else opt.t_start_ns


def add_defects(hits, mapping, rng, opt, t_end):
    """noise singles, hits on unmapped channels, and duplicates of real hits (D9 / nDup)."""
    T = max(t_end - opt.t_start_ns, 1.0)
    if opt.noise_rate > 0:
        for d, (bd, ch) in mapping.where.items():
            k = rng.poisson(opt.noise_rate * T * 1e-9)
            hits.add(bd, ch, rng.uniform(opt.t_start_ns, t_end, k), rng.uniform(opt.threshold, 4000, k),
                     -1, KIND_NOISE, d, np.nan)
    if opt.unmapped_rate > 0:
        for bd, ch in mapping.unmapped():
            k = rng.poisson(opt.unmapped_rate * T * 1e-9)
            hits.add(bd, ch, rng.uniform(opt.t_start_ns, t_end, k), rng.uniform(opt.threshold, 4000, k),
                     -1, KIND_UNMAPPED, -1, np.nan)
    if opt.dup_frac > 0:
        H = hits.merged()
        real = np.where(H["kind"] <= KIND_RDT_DE)[0]
        pick = real[rng.random(len(real)) < opt.dup_frac]
        hits.add(H["bd"][pick], H["ch"][pick], H["t"][pick] + rng.uniform(16, 80, len(pick)),
                 H["energy"][pick] * rng.uniform(0.2, 0.5, len(pick)), H["event"][pick], KIND_DUP,
                 H["detID"][pick], np.nan)


HITS = None   # the Hits of the run being made (set in generate)


# =============================================================================================== output
def run_files(out_dir, exp, run, bd, sn):
    return Path(out_dir) / f"{exp}_{run:03d}_{bd:02d}_{sn}"


def write_board(base, H, idx, fmt, psd, opt, rng):
    """the hits idx (already time-sorted) of one board -> base_000.sol, base_001.sol, ..."""
    L = opt.trace_len if fmt in ("all", "onetrace") else 0
    dt = block_dtype(fmt, psd, L)
    n = len(idx)
    rec = np.zeros(n, dt)
    rec["id"] = 0xAA00 + FORMATS[fmt] + (0x10 if psd else 0)
    rec["ch"] = H["ch"][idx]
    rec["energy"] = H["adc"][idx]
    if psd:
        rec["energy_short"] = (H["adc"][idx] * 0.8).astype(np.uint16)
    ts = H["ts"][idx]
    rec["ts_lo"] = ts & 0xFFFFFFFF
    rec["ts_hi"] = (ts >> 32) & 0xFFFF
    if "fine" in dt.names:
        rec["fine"] = H["fine"][idx]
    if "flags_high" in dt.names:
        rec["flags_high"] = 0x40                         # fine timestamp valid
        rec["flags_low"] = 0x40                          # self trigger
    if fmt in ("all", "onetrace"):
        rec["traceLen"] = L
        amp = H["adc"][idx].astype(float) * opt.trace_gain
        t_trig = np.full(n, opt.trace_pre)
        ap0 = pulse(L, amp, t_trig, H["rise"][idx], H["decay"][idx], opt.trace_baseline)
        ap0 += rng.normal(0, opt.trace_noise, ap0.shape)
        rec["ap0"] = np.round(ap0).astype(np.int32)
        if fmt == "all":
            rec["ap_type"] = (0, 1)
            rec["dp_type"] = (0, 1, 2, 3)
            rec["ap1"] = np.round(pulse(L, amp, t_trig, np.full(n, 1.0), H["decay"][idx], 0.0)).astype(np.int32)
            dp = np.zeros((n, 4, L), np.uint8)
            if 0 <= opt.trace_pre < L:
                dp[:, 0, int(opt.trace_pre)] = 1                # trigger
            rec["dp"] = dp
            rec["threshold"] = opt.threshold
            rec["aggCounter"] = np.arange(n, dtype=np.uint32)
        else:
            rec["ap_type0"] = 0
    per_file = max(1, int(opt.max_file_mb * 1024 * 1024) // dt.itemsize)
    out = []
    for i, s in enumerate(range(0, max(n, 1), per_file)):
        p = Path(f"{base}_{i:03d}.sol")
        rec[s:s + per_file].tofile(p)
        out.append(p)
    return out


# =============================================================================================== main
def in_expdata(path):
    """path is under an ExpData folder: by name as given or absolute, or after resolving symlinks under the
    real target of ~/ExpData (a link to a data disk, so the name is gone once resolved)."""
    p = Path(path).expanduser()
    if "ExpData" in p.parts or "ExpData" in p.absolute().parts:
        return True
    real = p.resolve()
    root = Path.home() / "ExpData"
    if root.exists():
        t = root.resolve()
        if real == t or t in real.parents:
            return True
    return "ExpData" in real.parts


def write_expinfo(out_dir, exp, run):
    """expInfo.jsonc next to the runs, as the DAQ keeps it in its raw-data folder: expName, and runID =
    the highest run made here (field-level update; elogID kept). Returns notes."""
    import expinfo
    path = Path(out_dir) / expinfo.FILE_NAME
    try:
        cur = expinfo.load(path) if path.exists() else None
    except (OSError, ValueError) as e:
        return [f"{path.name} not updated: {e}"]
    if cur is not None and cur["expName"] != exp:
        return [f"{path.name} names experiment {cur['expName']!r}, not {exp!r}: not updated"]
    run_id = max(run, cur["runID"]) if cur else run
    expinfo.update(path, expName=exp, runID=run_id)
    return []


def generate(opt, log=print):
    """Make one synthetic run; returns (files written, truth). truth: hit_* (every hit written: bd, ch, detID,
    ts, fine, adc, event, kind, energy_mev, t, rise, decay), ev_* (every event), counts, config_used, seed."""
    global HITS
    if opt.format not in FORMATS:
        raise GenError(f"--format must be one of {list(FORMATS)}")
    if opt.format in ("all", "onetrace") and opt.trace_len <= 0:
        raise GenError("--format all|onetrace needs --trace-len > 0")
    if opt.rate <= 0:
        raise GenError("--rate must be > 0")
    if opt.tick_ns <= 0:
        raise GenError("--tick-ns must be > 0")
    mapping = Mapping(opt.mapping)
    for t in ("e", "xf", "xn", "rdt"):
        mapping.type_index(t)
    rng = np.random.default_rng(opt.seed if opt.seed > 0 else None)
    seed = opt.seed
    if seed <= 0:                                        # record the seed actually used
        seed = int(np.random.SeedSequence().entropy % (2**31 - 1)) + 1
        rng = np.random.default_rng(seed)
    notes = []

    out_dir = Path(opt.out_dir)
    if in_expdata(out_dir):
        raise GenError(f"{out_dir} is inside ExpData/ (raw experimental data): synthetic runs never go there")
    out_dir.mkdir(parents=True, exist_ok=True)
    existing = sorted(out_dir.glob(f"{opt.exp}_{opt.run:03d}_*.sol"))
    if existing and not opt.force:
        raise GenError(f"{len(existing)} file(s) of run {opt.run} already in {out_dir} "
                       f"(e.g. {existing[0].name}); --force to replace, or another --run")

    HITS = Hits()
    cfg = None
    if opt.toy:
        truth, t_end = toy_events(opt.toy, mapping, rng, opt)
        source = f"toy {opt.toy}"
    else:
        if not Path(opt.source).is_file():
            raise GenError(f"{opt.source} not found: run `Solaris sim` first, or use --toy N")
        cfg, cfg_from = sim_config(opt, notes)
        notes += array_layout(mapping, cfg)
        truth, t_end = physics_events(opt.source, cfg, mapping, rng, opt, notes)
        source = str(opt.source)
    add_defects(HITS, mapping, rng, opt, t_end)
    H = HITS.merged()
    HITS = None

    # ---- digitize: ADC (rounded), threshold, tick and fine timestamp
    adc = np.round(H["energy"])
    over = adc > 65535
    keep = (adc >= max(opt.threshold, 0)) & ~over & np.isfinite(H["t"]) & (H["t"] >= 0)
    nOver = int(over.sum())
    nThr = int((~keep).sum()) - nOver
    H = {k: v[keep] for k, v in H.items()}
    H["adc"] = adc[keep].astype(np.uint16)
    tick = opt.tick_ns
    ticks = np.floor(H["t"] / tick)
    H["ts"] = (ticks * tick).astype(np.uint64)
    H["fine"] = (np.minimum(np.floor((H["t"] / tick - ticks) * 1024), 1023) * tick).astype(np.uint16)
    nh = len(H["ts"])
    H["rise"] = rng.uniform(opt.rise[0], opt.rise[1], nh)       # trace shape per hit (truth)
    H["decay"] = rng.uniform(opt.decay[0], opt.decay[1], nh)

    # ---- per board: sort by time (then channel), write
    for p in out_dir.glob(f"{opt.exp}_{opt.run:03d}_*.sol"):     # --force: old parts of this run (may be read-only)
        os.chmod(p, 0o644)
        p.unlink()
    files = []
    sn = list(opt.sn) if opt.sn else list(range(len(mapping.map)))
    if len(sn) < len(mapping.map):
        raise GenError(f"--sn needs {len(mapping.map)} serial numbers, one per board")
    order = np.lexsort((H["ch"], H["fine"], H["ts"], H["bd"]))
    H = {k: v[order] for k, v in H.items()}
    for bd in range(len(mapping.map)):
        idx = np.where(H["bd"] == bd)[0]
        if len(idx) == 0:
            notes.append(f"board {bd} has no hit: no file (an empty .sol would stall the builder)")
            continue
        files += write_board(run_files(out_dir, opt.exp, opt.run, bd, sn[bd]), H, idx, opt.format, opt.psd, opt, rng)

    # ---- truth, in memory only (for the tests)
    counts = {KIND_NAMES[k]: int((H["kind"] == k).sum()) for k in range(len(KIND_NAMES))}
    T = {f"hit_{k}": H[k] for k in ("bd", "ch", "detID", "ts", "fine", "adc", "event", "kind",
                                     "energy_mev", "t", "rise", "decay")}
    T.update({f"ev_{k}": np.asarray(v) for k, v in truth.items()})
    T.update(counts=counts, config_used=None if cfg is None else cfg_from, seed=seed, source=source,
             below_threshold=nThr, overflow=nOver)
    notes += write_expinfo(out_dir, opt.exp, opt.run)

    for n in notes:
        log(f"  note: {n}")
    dur = (t_end - opt.t_start_ns) * 1e-9
    log(f"  {nh} hits in {len(files)} file(s), {dur:.3f} s of beam; "
        + ", ".join(f"{k} {v}" for k, v in counts.items() if v) + f"; {nThr} below threshold" + (f", {nOver} above 65535 (not written)" if nOver else "")
        + f"; seed {seed}")
    return files, T


def add_arguments(p, default_file):
    p.add_argument("file", nargs="?", help="SimTransfer output (default ./transfer.root, then working/transfer.root)")
    p.add_argument("--toy", type=int, default=0, metavar="N", help="N random events instead of a simulation")
    p.add_argument("--config", help="config.jsonc (array firstDetID / positions, recoil detector)")
    p.add_argument("--use-config", action="store_true",
                   help="place hits with --config, not with the config stored in transfer.root (the default)")
    p.add_argument("--mapping", help="Mapping.h (default: next to config.jsonc)")
    p.add_argument("--out-dir", default="solgen", help="output folder (default ./solgen)")
    p.add_argument("--exp", default="solgen", help="experiment name in the file names")
    p.add_argument("--run", type=int, default=1)
    p.add_argument("--sn", type=int, nargs="+", help="board serial numbers (default 0, 1, 2, ...)")
    p.add_argument("--events", type=int, default=0, help="use the first N simulated events (default all)")
    p.add_argument("--rate", type=float, default=1000.0, help="simulated-event rate [Hz] (default 1000)")
    p.add_argument("--seed", type=int, default=0, help="> 0: reproducible, byte-identical files")
    p.add_argument("--format", default="notrace", choices=list(FORMATS),
                   help="data format of the DAQ (default notrace); all / onetrace need --trace-len")
    p.add_argument("--psd", action="store_true", help="PSD identifiers (adds energy_short)")
    p.add_argument("--tick-ns", type=float, default=8.0, help="board clock tick [ns] (8 = VX2745)")
    p.add_argument("--t-start-ns", type=float, default=1e6)
    p.add_argument("--jitter-ns", type=float, default=1.0, help="time spread of each hit [ns, sigma]")
    p.add_argument("--dE-fraction", type=float, default=0.3, help="recoil dE / TB when pycatima is missing")
    p.add_argument("--threshold", type=int, default=10, help="hits below this ADC value are not written")
    p.add_argument("--noise-rate", type=float, default=0.0, help="random singles per mapped channel [Hz]")
    p.add_argument("--unmapped-rate", type=float, default=0.0, help="hits per -1 channel of Mapping.h [Hz]")
    p.add_argument("--dup-frac", type=float, default=0.0, help="fraction of hits repeated 16-80 ns later")
    p.add_argument("--single-side-frac", type=float, default=0.0, help="fraction of array hits missing xf or xn")
    p.add_argument("--max-file-mb", type=float, default=2048.0, help="split size (DAQ: 2048)")
    p.add_argument("--trace-len", type=int, default=0, help="samples per trace (format all / onetrace)")
    p.add_argument("--trace-pre", type=float, default=100.0, help="trigger sample")
    p.add_argument("--trace-gain", type=float, default=1.0, help="pulse amplitude / energy")
    p.add_argument("--trace-baseline", type=float, default=1000.0)
    p.add_argument("--trace-noise", type=float, default=2.0)
    p.add_argument("--rise", type=float, nargs=2, default=[2.0, 6.0], metavar=("MIN", "MAX"), help="samples")
    p.add_argument("--decay", type=float, nargs=2, default=[300.0, 600.0], metavar=("MIN", "MAX"), help="samples")
    p.add_argument("--force", action="store_true", help="replace an existing run in --out-dir")
    p.set_defaults(_default_file=default_file)


def resolve(opt):
    """fill the file defaults: config.jsonc as `Solaris` finds it, Mapping.h next to it."""
    repo_working = Path(__file__).resolve().parent.parent / "working"

    def df(name):                       # Solaris's rule (./name, then $SOLARISANADIR/working), then this repo's working/
        p = opt._default_file(None, name)
        return p if p.is_file() or not (repo_working / name).is_file() else repo_working / name

    opt.config = Path(opt.config) if opt.config else df("config.jsonc")
    here = opt.config.parent
    opt.mapping = Path(opt.mapping) if opt.mapping else here / "Mapping.h"
    if not opt.toy:
        opt.source = Path(opt.file) if opt.file else df("transfer.root")
    return opt


def default_file(arg, name):
    """the given file, else ./<name>, else $SOLARISANADIR/working/<name> (as Solaris finds files)"""
    if arg:
        return Path(arg)
    if Path(name).is_file():
        return Path(name)
    ana = os.environ.get("SOLARISANADIR")
    if ana and (Path(ana) / "working" / name).is_file():
        return Path(ana) / "working" / name
    return Path(name)


def main(argv=None):
    import argparse
    import jsonc
    p = argparse.ArgumentParser(prog="solGen.py", description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    add_arguments(p, default_file)
    opt = p.parse_args(argv)
    try:
        opt = resolve(opt)
        print(f"solGen: {'toy ' + str(opt.toy) if opt.toy else opt.source} -> {opt.out_dir}/  "
              f"(mapping {opt.mapping}, format {opt.format})")
        files, _ = generate(opt)
    except (GenError, jsonc.Error) as e:
        print(f"ERR {e}")
        return 1
    for f in files:
        print(f"  {f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
