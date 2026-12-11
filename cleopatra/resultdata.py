"""Exact, bounded-memory Sim Result reduction, independent of Qt and Matplotlib.

``aggregate_file(path, reaction, checker, *, config=None, levels=None,
reactions=None, step_size="4 MB", cancelled=None)`` opens/closes its own ROOT
file and returns a Result containing context, histograms, fits and hit counts.
``reaction`` is a channel index (rID) or ALL: every channel in one set of pads
(simChecker.jsonc "allChannels"), where pExCal becomes pQCal, Q = Q0 - ExCal.
It makes a preliminary range/count pass, then accumulates fixed-bin histograms.
No event arrays escape the reducer. ``aggregate_arrays`` is its in-memory peer.
``ResultCache`` is an LRU bounded by both entry count and histogram bytes;
``result_key`` includes file identity and all configuration/metadata inputs.
"""
import ast
import re
from collections import OrderedDict
from dataclasses import dataclass, field
import hashlib
import math
from pathlib import Path
import pickle

import numpy as np
import kinematics


class Cancelled(Exception):
    """Cooperative cancellation between bounded chunks and histogram operations."""


def check_cancel(cancelled):
    if cancelled is not None and cancelled():
        raise Cancelled()


@dataclass
class Histogram:
    counts: np.ndarray
    edges: tuple
    fits: list = field(default_factory=list)
    samples: int = 0
    mean: float = 0.0
    m2: float = 0.0

    @property
    def sigma(self):
        return math.sqrt(max(0., self.m2 / self.samples)) if self.samples else 0.

    def moments(self, values):
        n = len(values)
        if not n:
            return
        mean = float(np.mean(values))
        m2 = float(np.sum((values - mean) ** 2))
        total = self.samples + n
        delta = mean - self.mean
        self.m2 += m2 + delta ** 2 * self.samples * n / total
        self.mean += delta * n / total
        self.samples = total


@dataclass
class Result:
    context: dict
    histograms: dict
    missing: dict
    errors: dict
    reaction_count: int
    selected_count: int
    hit_codes: np.ndarray
    hit_counts: np.ndarray
    channel_counts: dict = field(default_factory=dict)   # rID: [events, gated]

    @property
    def nbytes(self):
        return self.hit_codes.nbytes + self.hit_counts.nbytes + sum(
            h.counts.nbytes + sum(e.nbytes for e in h.edges)
            for series in self.histograms.values() for h in series.values())


def file_identity(path):
    p = Path(path).resolve()
    s = p.stat()
    return (str(p), s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns)


def result_key(path, reaction, checker, *, config=None, levels=None, reactions=None):
    settings = pickle.dumps((reaction, vars(checker), config, levels, reactions), protocol=5)
    return (*file_identity(path), hashlib.sha256(settings).digest())


class ResultCache:
    def __init__(self, max_entries=4, max_bytes=64 * 1024 * 1024):
        self.max_entries, self.max_bytes = max_entries, max_bytes
        self._items = OrderedDict()
        self.nbytes = 0

    def clear(self):
        self._items.clear()
        self.nbytes = 0

    def get(self, key):
        if key not in self._items:
            return None
        self._items.move_to_end(key)
        return self._items[key]

    def put(self, key, result):
        old = self._items.pop(key, None)
        if old is not None:
            self.nbytes -= old.nbytes
        if result.nbytes > self.max_bytes or self.max_entries < 1:
            return
        self._items[key] = result
        self.nbytes += result.nbytes
        while len(self._items) > self.max_entries or self.nbytes > self.max_bytes:
            self.nbytes -= self._items.popitem(last=False)[1].nbytes


ALL = -1    # the "reaction" that means every channel at once


def pad_names(checker):
    """The canvas as drawn: with "allChannels", pExCal is pQCal (Ex alone is not comparable across channels)."""
    every = getattr(checker, "allChannels", False)
    return [["pQCal" if every and p == "pExCal" else p for p in row] for row in checker.canvas]


def required_branches(checker):
    needed = {"hit", "rID", "ExID", "z"} | gate_branches(checker.gate)
    if not checker.thetaCMMax_deg:
        needed.add("thetaCM")
    for row in pad_names(checker):
        for pad in row:
            needed.update(PAD_BRANCHES.get(pad, []))
            if pad in ("pExCal", "pQCal"):
                needed.update("ExCal_" + opt for opt in getattr(checker, "pExCal_option", [])
                              if opt in ("E", "XY", "EXY"))
    return needed


def read_union(tree, checker):
    names = sorted(required_branches(checker) & set(tree.keys()))
    try:
        return tree.arrays(names, library="np", how=dict)
    except Exception as e:
        raise ResultReadError(f"Cannot read branches {', '.join(names)}: {e}") from e


def selected(arrays, reaction, gate):
    # Gates and derived arithmetic operate only on this reaction (or all), then gated rows.
    if reaction == ALL:
        values = arrays
    else:
        in_reaction = arrays["rID"] == reaction
        values = {k: v[in_reaction] for k, v in arrays.items()}
    mask = eval_gate(gate, values)
    return values, {k: v[mask] for k, v in values.items()}


def extrema(values):
    values = values[np.isfinite(values)]
    return (float(values.min()), float(values.max())) if len(values) else None


def _spans(A):
    zs = [v for p in kinematics.detector_spans(A) for v in p]
    return min(zs), max(zs)


def channel_info(config, ci, levels, reactions):
    """One channel (rID = ci) for drawing: its config reaction, reached arrays, levels, e max and
    ground-state Q value Q0 = mA + ma - mb - mB (beam Ex included, so Q = Q0 - Ex for every channel)."""
    R = config.channels[ci] if config and 0 <= ci < len(config.channels) else None
    arrays = kinematics.reaching_arrays(config, R) if R else []
    lv = list((levels or {}).get(ci, [row[0] for row in R.levels] if R else [0.]))
    emax, q0 = -1, None
    if R:
        K = kinematics.Kinematics(config, R)
        q0 = K.mA + K.ma - K.mb - K.mB0
        for A in arrays:
            lo, hi = _spans(A)
            for ex in lv:
                zz, ee = K.ez_curve(ex, A.perp, n=100)
                m = (zz >= lo - 50) & (zz <= hi + 50) & np.isfinite(ee)
                if m.any():
                    emax = max(emax, float(ee[m].max()))
    return {"index": ci, "name": (reactions or {}).get(ci, f"rID {ci}"), "R": R, "arrays": arrays,
            "levels": lv, "eMax": emax, "Q0": q0}


def context(config, checker, reaction, levels, reactions, ranges):
    if reaction == ALL:
        ids = sorted(reactions) if reactions else list(range(len(config.channels) if config else 0))
    else:
        ids = [reaction]
    chans = [channel_info(config, ci, levels, reactions) for ci in ids]
    arrays = list({id(A): A for ch in chans for A in ch["arrays"]}.values())
    zlo, zhi = 1e9, -1e9
    for A in arrays:
        lo, hi = _spans(A)
        zlo, zhi = min(zlo, lo - 50), max(zhi, hi + 50)
    if zlo >= zhi:
        zlo, zhi = ranges.get("z", (-500., 500.))
    emax = max([ch["eMax"] for ch in chans] + [-1])
    thmax = checker.thetaCMMax_deg
    if not thmax:
        thmax = min(180., 10 * math.ceil(ranges["thetaCM"][1] / 10 + 1e-9)) if "thetaCM" in ranges else 50.
    one = chans[0] if reaction != ALL else None
    R = one["R"] if one else None
    q0 = {ch["index"]: ch["Q0"] for ch in chans if ch["Q0"] is not None}
    return {"name": one["name"] if one else "all channels", "all": reaction == ALL, "channels": chans,
            "R": R, "arrays": arrays,
            "levels": one["levels"] if one else sorted({ex for ch in chans for ex in ch["levels"]}),
            "Q0": q0, "qLevels": sorted({round(q0[ch["index"]] - ex, 9) for ch in chans if ch["index"] in q0
                                         for ex in ch["levels"]}),
            "z": (zlo, zhi), "eMax": math.ceil((emax if emax > 0 else 10) * 1.1), "thMax": thmax,
            "heavy": (R.heavyA, R.heavyZ) if R else None,
            "maxPerp": max([A.perp for A in arrays] + [1.]),
            "recIn": config.recoil_innerR if config else 0.,
            "recOut": config.recoil_outerR if config else 50.,
            "recPos": config.recoil_pos if config else 0.,
            "recPosExtra": list(getattr(config, "extra_recoil_pos", [])) if config else [],
            "B": config.B_T if config else 0.}


def ex_range(checker, ctx):
    lv = ctx["levels"] or [0.]
    lo, hi = min(lv), max(lv)
    pad = 1 if hi - lo < 1 else (hi - lo) * .3
    return getattr(checker, "exRange_MeV", None) or (lo - pad, hi + pad)


def q_range(checker, ctx):
    """pQCal axis: "qRange_MeV", else the levels' Q values (Q0 - Ex over the channels drawn), padded."""
    q = ctx["qLevels"] or [0.]
    lo, hi = min(q), max(q)
    pad = 1 if hi - lo < 1 else (hi - lo) * .15
    return getattr(checker, "qRange_MeV", None) or (lo - pad, hi + pad)


def q_values(sel, branch, q0):
    """Q = Q0(rID) - ExCal per event (NaN for a channel without Q0)."""
    q = np.full(len(sel[branch]), np.nan)
    rid = sel["rID"]
    for ci, v in q0.items():
        m = rid == ci
        q[m] = v - sel[branch][m]
    return q


def _specs(pad, checker, ctx, ranges, branches, dtypes):
    def edges(branch, bins, limits):
        return np.histogram_bin_edges(np.empty(0, dtype=dtypes.get(branch, float)), bins=bins, range=limits)

    z, ro, th = ctx["z"], ctx["recOut"], ctx["thMax"]
    perp = ctx["maxPerp"] * 1.5
    two = {"pEZ": ("z", "e", z, (0, ctx["eMax"])),
           "pArrayXY": ("xArray", "yArray", (-perp, perp), (-perp, perp)),
           "pTDiffZ": ("z", "dt", z, ranges.get("dt", (0., 1.))),
           "pRecoilRThetaCM": ("thetaCM", "rhoRecoil", (0, 60), (0, ro)),
           "pRecoilRZ": ("z", "rhoRecoil", z, (0, ro)),
           "pRecoilRTR": ("TB", "rhoRecoil", ranges.get("TB", (0., 1.)), (0, ro)),
           "pThetaCM_Z": ("z", "thetaCM", z, (0, th)),
           "pBeamXY": ("beamX", "beamY", (-10, 10), (-10, 10))}
    for suffix in ("", "1", "2"):
        two["pRecoilXY" + suffix] = ("xRecoil" + suffix, "yRecoil" + suffix, (-ro, ro), (-ro, ro))
    if pad in two:
        x, y, xr, yr = two[pad]
        xr = (xr[0] - 1, xr[0] + 1) if xr[0] >= xr[1] else xr
        yr = (yr[0] - 1, yr[0] + 1) if yr[0] >= yr[1] else yr
        return {"main": ((x, y), (np.linspace(*xr, 201), np.linspace(*yr, 201)))}
    if pad == "pThetaCM":
        keys = ([("ch", ch["index"]) for ch in ctx["channels"]] if ctx.get("all")
                else range(len(ctx["levels"])))
        return {h: (("thetaCM",), (edges("thetaCM", 200, (0, th)),)) for h in keys}
    if pad in ("pExCal", "pQCal"):
        names = ["ExCal"] + ["ExCal_" + o for o in ("E", "XY", "EXY")
                               if o in getattr(checker, "pExCal_option", []) and "ExCal_" + o in branches]
        if pad == "pQCal":
            if not ctx["Q0"]:
                raise ValueError("Q0 needs the config saved in the file")
            return {b: ((b,), (np.linspace(*q_range(checker, ctx), 401),)) for b in names}
        return {b: ((b,), (edges(b, 400, ex_range(checker, ctx)),)) for b in names}
    if pad == "pExCalBudget":
        return {b: ((b,), (np.histogram_bin_edges(
                    np.empty(0, dtype=np.result_type(dtypes.get(b, float), dtypes.get("Ex", float))),
                    bins=200, range=(-.5, .5)),))
                for b in ("ExCal", "ExCal_E", "ExCal_XY", "ExCal_EXY") if b in branches}
    return {}


def aggregate_chunks(chunks, branches, reaction, checker, *, config=None, levels=None,
                     reactions=None, cancelled=None, context_builder=None):
    """Reduce a repeatable zero-argument chunk iterator; chunks are dicts of arrays."""
    check_cancel(cancelled)
    missing_required = {"hit", "rID", "ExID"} - set(branches)
    if missing_required:
        raise ResultReadError("Missing required branches: " + ", ".join(sorted(missing_required)))
    eval_gate(checker.gate, {b: np.empty(0) for b in branches})
    pads = list(dict.fromkeys(p for row in pad_names(checker) for p in row))
    ranges, hits, dtypes, per = {}, {}, {}, {}
    nr = ng = 0
    missing = {}
    for pad in pads:
        missing[pad] = [b for b in PAD_BRANCHES.get(pad, [])
                        if b not in branches and b not in ("ExCal_E", "ExCal_XY", "ExCal_EXY")]
    for chunk in chunks():
        check_cancel(cancelled)
        dtypes.update({b: v.dtype for b, v in chunk.items()})
        all_r, sel = selected(chunk, reaction, checker.gate)
        nr += len(all_r["hit"])
        ng += len(sel["hit"])
        h = all_r["hit"]
        codes, counts = np.unique(h[np.isfinite(h)].astype(int), return_counts=True)
        for code, count in zip(codes, counts):
            hits[int(code)] = hits.get(int(code), 0) + int(count)
        for k, part in ((0, all_r), (1, sel)):
            ids, counts = np.unique(part["rID"].astype(int), return_counts=True)
            for ci, count in zip(ids, counts):
                per.setdefault(int(ci), [0, 0])[k] += int(count)
        auto = {b: sel[b] for b in ("z", "thetaCM", "TB") if b in sel}
        if "pTDiffZ" in pads and not missing["pTDiffZ"]:
            auto["dt"] = sel["t"] - sel["tB"]
        for b, v in auto.items():
            bounds = extrema(v)
            if bounds is not None:
                old = ranges.get(b, bounds)
                ranges[b] = (min(old[0], bounds[0]), max(old[1], bounds[1]))
    check_cancel(cancelled)
    ctx = (context_builder(ranges) if context_builder else
           context(config, checker, reaction, levels, reactions, ranges))
    histograms, specs, errors = {}, {}, {}
    for pad in pads:
        if missing[pad]:
            continue
        try:
            spec = _specs(pad, checker, ctx, ranges, branches, dtypes)
            for _, edges in spec.values():
                if any(np.any(np.diff(e) < 0) or not np.all(np.isfinite(e)) for e in edges):
                    raise ValueError("invalid histogram range")
            specs[pad] = spec
            histograms[pad] = {key: Histogram(np.zeros(tuple(len(e) - 1 for e in edges), dtype=np.int64), edges)
                               for key, (_, edges) in spec.items()}
        except Exception as e:
            errors[pad] = str(e)
    for chunk in chunks():
        check_cancel(cancelled)
        _, sel = selected(chunk, reaction, checker.gate)
        for pad, spec in specs.items():
            check_cancel(cancelled)
            if pad in errors:
                continue
            try:
                for key, (names, edges) in spec.items():
                    h = histograms[pad][key]
                    if len(names) == 2:
                        x = sel[names[0]]
                        y = sel["t"] - sel["tB"] if names[1] == "dt" else sel[names[1]]
                        finite = np.isfinite(x) & np.isfinite(y)
                        h.counts += np.histogram2d(x[finite], y[finite], bins=edges)[0].astype(np.int64)
                    else:
                        v = sel[names[0]]
                        if pad == "pThetaCM":
                            v = v[sel["rID"] == key[1]] if isinstance(key, tuple) else v[sel["ExID"] == key]
                        elif pad == "pQCal":
                            v = q_values(sel, names[0], ctx["Q0"])
                        elif pad == "pExCalBudget":
                            v = v - sel["Ex"]
                            v = v[np.isfinite(v) & (np.abs(v) <= .5)]
                            h.moments(v)
                        v = v[np.isfinite(v)]
                        # Uniform-bin numpy's fast path has subtly different boundary rounding
                        # from arbitrary edges; retain the original bins/range API exactly.
                        limits = ((0, ctx["thMax"]) if pad == "pThetaCM" else
                                  ex_range(checker, ctx) if pad == "pExCal" else
                                  q_range(checker, ctx) if pad == "pQCal" else (-.5, .5))
                        h.counts += np.histogram(v, bins=len(edges[0]) - 1, range=limits)[0]
            except Exception as e:
                errors[pad] = str(e)
    for pad, peaks in (("pExCal", ctx["levels"]), ("pQCal", ctx["qLevels"])):
        for h in histograms.get(pad, {}).values():
            check_cancel(cancelled)
            if "fit" in getattr(checker, "pExCal_option", []) and pad not in errors:
                try:
                    h.fits = fit_histogram(h.counts, h.edges[0], peaks or [])
                except Exception as e:
                    errors[pad] = str(e)
    codes = np.array(sorted(hits), dtype=np.int64)
    return Result(ctx, histograms, missing, errors, nr, ng, codes,
                  np.array([hits[k] for k in codes], dtype=np.int64), per)


def aggregate_arrays(arrays, reaction, checker, **kwargs):
    """In-memory reference reduction, with the same exact bins/fits as aggregate_file."""
    return aggregate_chunks(lambda: iter((arrays,)), set(arrays), reaction, checker, **kwargs)


def aggregate_file(path, reaction, checker, *, config=None, levels=None, reactions=None,
                   step_size="4 MB", cancelled=None):
    import uproot
    check_cancel(cancelled)
    # Use bounded local reads rather than asynchronous fsspec range buffering.
    with uproot.open(path, object_cache=None, array_cache=None,
                     handler=uproot.source.file.MultithreadedFileSource, num_workers=1,
                     decompression_executor=uproot.source.futures.TrivialExecutor(),
                     interpretation_executor=uproot.source.futures.TrivialExecutor()) as f:
        tree = f["tree"]
        branches = set(tree.keys())
        names = sorted(required_branches(checker) & branches)

        def chunks():
            try:
                if tree.num_entries == 0:
                    yield tree.arrays(names, entry_stop=0, library="np", how=dict)
                    return
                for chunk in tree.iterate(names, step_size=step_size, library="np", how=dict):
                    check_cancel(cancelled)
                    yield chunk
            except Cancelled:
                raise
            except Exception as e:
                raise ResultReadError(f"Cannot read branches {', '.join(names)}: {e}") from e

        return aggregate_chunks(chunks, branches, reaction, checker, config=config,
                                levels=levels, reactions=reactions, cancelled=cancelled)


class GateError(ValueError):
    pass


class ResultReadError(RuntimeError):
    pass


def gate_branches(expr):
    """Names a TTree-style cut uses."""
    return set(re.findall(r"[A-Za-z_]\w*", expr)) - {"abs", "sqrt", "TMath", "Abs", "Sqrt", "and", "or", "not"}


def eval_gate(expr, arrays):
    """Evaluate a TTree-style cut ("hit == 1 && loop <= 1 && thetaCM > 10") on numpy arrays.
    Only comparisons, && || !, + - * /, numbers, branch names, abs() and sqrt(); nothing is exec'd."""
    if not expr.strip():
        n = len(next(iter(arrays.values())))
        return np.ones(n, dtype=bool)
    py = re.sub(r"!(?!=)", " not ", expr.replace("&&", " and ").replace("||", " or "))
    py = py.replace("TMath::Abs", "abs").replace("TMath::Sqrt", "sqrt").strip()
    try:
        tree = ast.parse(py, mode="eval")
    except SyntaxError as e:
        raise GateError(f"cannot read the gate: {e.msg}") from None
    cmp = {ast.Eq: np.equal, ast.NotEq: np.not_equal, ast.Lt: np.less, ast.LtE: np.less_equal,
           ast.Gt: np.greater, ast.GtE: np.greater_equal}
    binop = {ast.Add: np.add, ast.Sub: np.subtract, ast.Mult: np.multiply, ast.Div: np.divide}

    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.BoolOp):
            f = np.logical_and if isinstance(n.op, ast.And) else np.logical_or
            out = ev(n.values[0])
            for v in n.values[1:]:
                out = f(out, ev(v))
            return out
        if isinstance(n, ast.UnaryOp):
            if isinstance(n.op, ast.Not):
                return np.logical_not(ev(n.operand))
            if isinstance(n.op, ast.USub):
                return -ev(n.operand)
        if isinstance(n, ast.Compare):
            left, out = ev(n.left), None
            for op, right in zip(n.ops, n.comparators):
                r = ev(right)
                if type(op) not in cmp:
                    raise GateError("unsupported comparison")
                c = cmp[type(op)](left, r)
                out = c if out is None else np.logical_and(out, c)
                left = r
            return out
        if isinstance(n, ast.BinOp) and type(n.op) in binop:
            return binop[type(n.op)](ev(n.left), ev(n.right))
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            return n.value
        if isinstance(n, ast.Name):
            if n.id not in arrays:
                raise GateError(f'no branch "{n.id}" in the tree')
            return arrays[n.id]
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in ("abs", "sqrt") and len(n.args) == 1:
            return (np.abs if n.func.id == "abs" else np.sqrt)(ev(n.args[0]))
        raise GateError("the gate may use only branches, numbers, comparisons, && || !, + - * /, abs(), sqrt()")

    try:
        out = np.asarray(ev(tree))
    finally:
        # Break the recursive closure's cycle so it cannot retain a chunk's
        # branch arrays until a later cyclic-GC pass.
        del ev
    if out.shape == ():
        out = np.full(len(next(iter(arrays.values()))), bool(out))
    return out.astype(bool)


PAD_BRANCHES = {   # branches each pad reads (besides rID, ExID and the gate)
    "pEZ": ["e", "z"], "pRecoilXY": ["xRecoil", "yRecoil"], "pRecoilXY1": ["xRecoil1", "yRecoil1"],
    "pRecoilXY2": ["xRecoil2", "yRecoil2"], "pThetaCM": ["thetaCM"], "pExCal": ["ExCal"], "pQCal": ["ExCal"],
    "pArrayXY": ["xArray", "yArray"], "pTDiffZ": ["t", "tB", "z"],
    "pRecoilRThetaCM": ["rhoRecoil", "thetaCM"], "pRecoilRZ": ["rhoRecoil", "z"],
    "pRecoilRTR": ["rhoRecoil", "TB"], "pThetaCM_Z": ["thetaCM", "z"],
    "pBeamXY": ["beamX", "beamY"], "pExCalBudget": ["Ex", "ExCal", "ExCal_E", "ExCal_XY", "ExCal_EXY"],
    "pHitID": ["hit"], "pInfo": [], "pEmpty": [],
}
# "pExCal_option": the ExCal variants pExCal overlays (colours as pExCalBudget), and what a config needs for each
EXCAL_VARIANTS = {"E": ("true beam E", "beam E_sigma_MeVu > 0 or target scattering"),
                  "XY": ("true vertex", "a beam offset or spot"),
                  "EXY": ("true E + vertex", "both")}
HIT_NO_ENERGY = -404                       # SimTransfer: neither particle has kinetic energy (not in hitMeaning)

def fit_gauss(centers, counts, lo, hi):
    """Fit A exp(-(x - mu)^2 / 2 sigma^2) to the histogram bins in [lo, hi], as ROOT's default chi2 fit does
    (empty bins skipped, weights 1/count). Damped Gauss-Newton in numpy (no scipy). Returns (A, mu, sigma) or None."""
    m = (centers >= lo) & (centers <= hi) & (counts > 0)
    x, y = centers[m], counts[m].astype(float)
    if y.sum() < 10 or len(x) < 3:
        return None
    w = 1.0 / y
    mu = float((x * y).sum() / y.sum())
    sg = float(np.sqrt(max((y * (x - mu) ** 2).sum() / y.sum(), 1e-8)))
    p = np.array([y.max(), mu, sg])
    lam = 1e-3

    def chi2(q):
        return float((w * (y - q[0] * np.exp(-0.5 * ((x - q[1]) / q[2]) ** 2)) ** 2).sum())

    c = chi2(p)
    for _ in range(100):
        g = np.exp(-0.5 * ((x - p[1]) / p[2]) ** 2)
        J = np.stack([g, p[0] * g * (x - p[1]) / p[2] ** 2, p[0] * g * (x - p[1]) ** 2 / p[2] ** 3], axis=1)
        r = y - p[0] * g
        H = J.T @ (J * w[:, None])
        try:
            step = np.linalg.solve(H + lam * np.diag(np.diag(H)), J.T @ (w * r))
        except np.linalg.LinAlgError:
            return None
        q = p + step
        if q[2] > 0 and (cq := chi2(q)) <= c:
            done = c - cq < 1e-9 * max(c, 1.0)
            p, c, lam = q, cq, lam / 10
            if done:
                break
        else:
            lam *= 10
            if lam > 1e8:
                break
    return (float(p[0]), float(p[1]), abs(float(p[2])))


def fit_levels(values, levels, lo, hi, bins=400):
    """pExCal / pQCal "fit": one Gaussian per level, window +- min(0.5 MeV, half the gap to the nearest level).
    Returns [(mu, sigma, A) or None per level], with the histogram binning of pExCal."""
    counts, edges = np.histogram(values, bins=bins, range=(lo, hi))
    return fit_histogram(counts, edges, levels)


def fit_histogram(counts, edges, levels):
    """Fit the already accumulated pExCal bins; no re-histogramming."""
    centers = 0.5 * (edges[1:] + edges[:-1])
    out = []
    for k, ex in enumerate(levels):
        half = min([0.5] + [abs(e - ex) / 2 for j, e in enumerate(levels) if j != k and e != ex])
        f = fit_gauss(centers, counts, ex - half, ex + half)
        out.append((f[1], f[2], f[0]) if f and f[2] < half else None)
    return out


def fwhm_text(fits):
    """", FWHM 95, 102, - keV" (keV, one per level; - = no fit)"""
    return ", FWHM " + ", ".join("-" if f is None else f"{2.3548 * f[1] * 1000:.0f}" for f in fits) + " keV"
