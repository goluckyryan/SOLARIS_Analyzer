"""Validate working/config.jsonc: the Python mirror of cleopatra/ClassConfig.h.

    import configcheck
    cfg = configcheck.load_file("config.jsonc")   # raises jsonc.Error with file and key path
    cfg.reactions[0].name                          # "32Si(d,p)33Si"

Same rules and the same messages as ClassConfig.h, so the C++ programs and the Python tools accept and
reject the same files; tests/config/run_tests.py runs every case through both. Change them together.
Standard library only.
"""
import os
from pathlib import Path

import jsonc
import nucdata

__all__ = ["load_file", "load_text", "Config"]


def _edit_distance(a, b):
    prev = list(range(len(b) + 1))
    for i in range(1, len(a) + 1):
        cur = [i] + [0] * len(b)
        for j in range(1, len(b) + 1):
            sub = prev[j - 1] + (0 if a[i - 1].lower() == b[j - 1].lower() else 1)
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, sub)
        prev = cur
    return prev[len(b)]


def _is_number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _is_int(v):
    return isinstance(v, int) and not isinstance(v, bool)


class Obj:
    """One JSON object being read; typed getters record the keys used, done() rejects the rest.
    Mirrors configcheck::Obj in ClassConfig.h (including nlohmann's sorted key order)."""

    def __init__(self, j, path, source):
        self.j, self.path, self.src, self.used = j, path, source, set()
        if not isinstance(j, dict):
            self.fail("the file must contain one { } object" if not path else "must be an object { }")

    def fail(self, msg):
        raise jsonc.Error(self.src, 0, 0, (self.path + ": " if self.path else "") + msg)

    def fail_key(self, key, msg):
        raise jsonc.Error(self.src, 0, 0, self.key(key) + ": " + msg)

    def key(self, key):
        return key if not self.path else self.path + "." + key

    def has(self, key):
        return key in self.j

    def known(self, key):
        self.used.add(key)

    def raw(self, key):
        self.used.add(key)
        if key not in self.j:
            self.fail_key(key, "missing (required)")
        return self.j[key]

    _MISSING = object()

    def num(self, key, default=_MISSING):
        if default is not Obj._MISSING and not self.has(key):
            self.used.add(key)
            return default
        v = self.raw(key)
        if not _is_number(v):
            self.fail_key(key, "must be a number")
        return float(v)

    def int(self, key, default=_MISSING):
        if default is not Obj._MISSING and not self.has(key):
            self.used.add(key)
            return default
        v = self.raw(key)
        if not _is_int(v):
            self.fail_key(key, "must be a whole number")
        return v

    def bool(self, key, default=_MISSING):
        if default is not Obj._MISSING and not self.has(key):
            self.used.add(key)
            return default
        v = self.raw(key)
        if not isinstance(v, bool):
            self.fail_key(key, "must be true or false")
        return v

    def str(self, key, default=_MISSING):
        if default is not Obj._MISSING and not self.has(key):
            self.used.add(key)
            return default
        v = self.raw(key)
        if not isinstance(v, str):
            self.fail_key(key, 'must be a string "..."')
        return v

    def one_of(self, key, allowed, default=""):
        v = self.str(key) if not default else self.str(key, default)
        if v in allowed:
            return v
        self.fail_key(key, f'is "{v}", must be one of ' + ", ".join(f'"{a}"' for a in allowed))

    def sub(self, key):
        return Obj(self.raw(key), self.key(key), self.src)

    def array(self, key):
        v = self.raw(key)
        if not isinstance(v, list):
            self.fail_key(key, "must be a list [ ]")
        return v

    def num_list(self, key):
        out = []
        for i, v in enumerate(self.array(key)):
            if not _is_number(v):
                self.fail_key(key, f"entry {i} must be a number")
            out.append(float(v))
        return out

    def done(self):
        for k in sorted(self.j):                       # nlohmann keeps object keys sorted
            if k in self.used:
                continue
            best, best_d = "", 1000
            for u in sorted(self.used):
                d = _edit_distance(k, u)
                if d < best_d:
                    best, best_d = u, d
            hint = f' (did you mean "{best}"?)' if best_d <= 3 and best else ""
            self.fail_key(k, "unknown key" + hint)


def _require(ok, o, key, msg):
    if not ok:
        o.fail_key(key, msg)


class Array_:
    pass


class Reaction:
    pass


class Config:
    """What ClassConfig.h fills, in plain attributes."""
    pass


def _lookup(mt, name, where, key):
    az = mt.lookup(name)
    if az is None or not mt.has(*az):
        where.fail_key(key, f'"{name}" is not in the mass table')
    return az


def _lookup_az(mt, A, Z, where, what):
    if not (A > 0 and 0 <= Z <= A and mt.has(A, Z)):
        where.fail(f"{what} (A = {A}, Z = {Z}) is not in the mass table")


def load_text(text, source, allow_empty_levels=False, mass_table=None):
    """Parse and validate config.jsonc text. allow_empty_levels lets an enabled reaction have no levels
    yet (used by `solaris config fetch-iaea`, which is about to add them)."""
    try:
        mt = mass_table or nucdata.MassTable()
    except FileNotFoundError as e:
        raise jsonc.Error(source, 0, 0, str(e) + "\n  (source SOLARIS.sh to set SOLARISANADIR)") from None
    root = jsonc.loads(text, source)
    c = Config()
    c.source, c.text = source, text

    top = Obj(root, "", source)
    if top.str("type") != "config":
        top.fail_key("type", f'is "{top.str("type")}", this program needs a "config" file')

    # ---- field
    f = top.sub("field")
    c.B_T = f.num("B_T")
    _require(c.B_T != 0, f, "B_T", "must not be 0")
    c.bore_mm = f.num("bore_mm")
    _require(c.bore_mm > 0, f, "bore_mm", "must be > 0")
    f.done()

    # ---- beam
    b = top.sub("beam")
    c.beam_isotope = b.str("isotope")
    c.beamA, c.beamZ = _lookup(mt, c.beam_isotope, b, "isotope")
    beamEx = b.num("Ex_MeV", 0)
    c.beam_E_MeVu = b.num("E_MeVu")
    for k in ("E_sigma_MeVu", "theta_mrad", "theta_sigma_mrad", "x_mm", "x_sigma_mm", "y_mm", "y_sigma_mm"):
        setattr(c, "beam_" + k, b.num(k, 0))
    _require(c.beam_E_MeVu > 0, b, "E_MeVu", "must be > 0")
    _require(beamEx >= 0, b, "Ex_MeV", "must be >= 0")
    for k in ("E_sigma_MeVu", "theta_sigma_mrad", "x_sigma_mm", "y_sigma_mm"):
        _require(b.num(k, 0) >= 0, b, k, "must be >= 0")
    b.done()

    # ---- target
    t = top.sub("target")
    c.targetA, c.targetZ = _lookup(mt, t.str("isotope"), t, "isotope")
    density = t.num("density_gcm3")
    thickness = t.num("thickness_cm")
    t.bool("scattering", False)
    t.str("beamStopping", "")
    _require(density > 0, t, "density_gcm3", "must be > 0")
    _require(thickness >= 0, t, "thickness_cm", "must be >= 0")
    t.done()

    # ---- detectors
    d = top.sub("detectors")
    r = d.sub("recoil")
    r.num("pos_mm")
    inner = r.num("innerR_mm")
    outer = r.num("outerR_mm")
    r.bool("requireCoincidence", False)
    _require(inner >= 0, r, "innerR_mm", "must be >= 0")
    _require(outer > inner, r, "outerR_mm", "must be larger than innerR_mm")
    r.done()

    if d.has("extraRecoil"):
        x = d.sub("extraRecoil")
        on = x.bool("enabled")
        z = x.num_list("pos_mm")
        _require(len(z) <= 2, x, "pos_mm", "at most 2 planes are supported")
        for v in z:
            _require(v != 0, x, "pos_mm", "a plane at 0 mm is not allowed")
        if on:
            _require(len(z) > 0, x, "pos_mm", 'is empty, but "enabled" is true')
        x.done()
    else:
        d.known("extraRecoil")

    if d.has("elum"):
        e = d.sub("elum")
        on = e.bool("enabled")
        e.one_of("type", ["stub", "S1"])
        if on:
            e.fail_key("enabled", 'elum is not implemented yet in the simulation (geometry per type still to be added); set "enabled": false')
        e.done()
    else:
        d.known("elum")

    arr = d.array("arrays")
    if not arr:
        d.fail_key("arrays", "needs at least one array")
    c.arrays, names = [], set()
    for i, aj in enumerate(arr):
        label = f"arrays[{i}]"
        if isinstance(aj, dict) and isinstance(aj.get("name"), str):
            label += f" ({aj['name']})"
        a = Obj(aj, d.key(label), source)
        A = Array_()
        A.name = a.str("name")
        _require(A.name != "", a, "name", "must not be empty")
        _require(A.name not in names, a, "name", f'"{A.name}" is used by another array')
        names.add(A.name)
        A.enabled = a.bool("enabled", True)
        A.firstDetID = a.int("firstDetID")
        _require(A.firstDetID >= 0, a, "firstDetID", "must be >= 0")
        A.firstPos = a.num("firstPos_mm")
        _require(A.firstPos != 0, a, "firstPos_mm", "must not be 0 (its sign says upstream < 0 or downstream > 0)")
        A.pos = a.num_list("relPos_mm")
        _require(len(A.pos) > 0, a, "relPos_mm", "needs at least one position")
        for k in range(1, len(A.pos)):
            _require(A.pos[k] > A.pos[k - 1], a, "relPos_mm", "must be increasing")
        A.rowDet = a.int("rowDet")
        _require(A.rowDet >= 1, a, "rowDet", "must be >= 1")
        perp = a.num("distanceFromAxis_mm")
        width = a.num("width_mm")
        length = a.num("length_mm")
        blocker = a.num("blockerLength_mm", 0)
        a.one_of("facing", ["out", "in"])
        esig = a.num("eSigma_MeV", 0)
        zsig = a.num("zSigma_mm", 0)
        _require(perp > 0, a, "distanceFromAxis_mm", "must be > 0")
        _require(width > 0, a, "width_mm", "must be > 0")
        _require(length > 0, a, "length_mm", "must be > 0")
        _require(blocker >= 0, a, "blockerLength_mm", "must be >= 0")
        _require(esig >= 0, a, "eSigma_MeV", "must be >= 0")
        _require(zsig >= 0, a, "zSigma_mm", "must be >= 0")
        a.done()
        A.numDet = A.rowDet * len(A.pos)
        c.arrays.append(A)
    d.done()

    for i in range(len(c.arrays)):
        for k in range(i + 1, len(c.arrays)):
            a, bb = c.arrays[i], c.arrays[k]
            a0, a1, b0, b1 = a.firstDetID, a.firstDetID + a.numDet, bb.firstDetID, bb.firstDetID + bb.numDet
            if a0 < b1 and b0 < a1:
                d.fail(f'detector IDs of "{a.name}" [{a0}..{a1 - 1}] and "{bb.name}" [{b0}..{b1 - 1}] overlap '
                       f"(check firstDetID, rowDet, relPos_mm)")

    # ---- reactions
    lst = top.array("reactions")
    if not lst:
        top.fail_key("reactions", "needs at least one reaction")
    n_num = n_dwba = 0
    seen = set()
    c.reactions = []
    beam_name, target_name = mt.name(c.beamA, c.beamZ), mt.name(c.targetA, c.targetZ)
    for i, rj in enumerate(lst):
        r = Obj(rj, f"reactions[{i}]", source)
        R = Reaction()
        R.index = i
        R.lightA, R.lightZ = _lookup(mt, r.str("light"), r, "light")
        R.heavyA = c.beamA + c.targetA - R.lightA
        R.heavyZ = c.beamZ + c.targetZ - R.lightZ
        _lookup_az(mt, R.heavyA, R.heavyZ, r, "the heavy recoil, beam + target - light,")
        R.name = f"{beam_name}({target_name},{mt.name(R.lightA, R.lightZ)}){mt.name(R.heavyA, R.heavyZ)}"
        R.enabled = r.bool("enabled", True)
        R.side = r.one_of("side", ["both", "upstream", "downstream"], "both")

        if r.has("weight") and isinstance(r.raw("weight"), str):
            if r.str("weight") != "DWBA":
                r.fail_key("weight", 'must be a number or "DWBA"')
            R.weight = "DWBA"
        else:
            R.weight = r.num("weight", 1.0)
            _require(R.weight > 0, r, "weight", 'must be > 0 (use "enabled": false to switch a reaction off)')

        if r.has("stopping"):
            s = r.sub("stopping")
            s.str("light", "")
            s.str("heavy", "")
            s.done()
        else:
            r.known("stopping")

        R.isDecay = False
        if r.has("decay"):
            dc = r.sub("decay")
            R.isDecay = dc.bool("enabled", False)
            dA, dZ = dc.int("A"), dc.int("Z")
            _require(dA > 0 and 0 <= dZ <= dA, dc, "A", "A/Z of the decay nucleus are not valid")
            R.decayA, R.decayZ = dA, dZ
            if R.isDecay:
                _lookup_az(mt, dA, dZ, dc, "the decay nucleus")
            dc.done()
        else:
            r.known("decay")

        R.levels = []
        lv = r.array("levels") if r.has("levels") else (r.known("levels") or [])
        for k, row in enumerate(lv):
            where = f"levels[{k}]"
            if not isinstance(row, list) or len(row) != 4:
                r.fail_key(where, "must be a row [Ex, xsec, SF, sigma]")
            vals = []
            for v in row:
                if not _is_number(v):
                    r.fail_key(where, "all four entries [Ex, xsec, SF, sigma] must be numbers")
                if v < 0:
                    r.fail_key(where, "entries must be >= 0")
                vals.append(float(v))
            R.levels.append(vals)

        R.iaea = None
        if r.has("iaea"):
            ia = r.sub("iaea")
            flt = ia.one_of("filter", ["+", "-", "known", "+all", "-all", "all"])
            maxEx = ia.num("maxEx")
            _require(maxEx > 0, ia, "maxEx", "must be > 0")
            sigma = ia.num("sigma", 0)
            _require(sigma >= 0, ia, "sigma", "must be >= 0")
            ia.done()
            R.iaea = {"filter": flt, "maxEx": maxEx, "sigma": sigma}
        else:
            r.known("iaea")

        if R.enabled and not R.levels and not allow_empty_levels:
            r.fail(f'{R.name} has no levels (add rows to "levels", or fill them from IAEA with `solaris config fetch-iaea`)')
        r.done()

        if R.enabled:
            key = R.name + (f" decay {R.decayA},{R.decayZ}" if R.isDecay else "")
            if key in seen:
                r.fail(f'{R.name} is listed twice (switch one off with "enabled": false)')
            seen.add(key)
            found = any(A.enabled and (R.side == "both" or (R.side == "upstream" and A.firstPos < 0)
                                       or (R.side == "downstream" and A.firstPos > 0)) for A in c.arrays)
            if not found:
                r.fail_key("side", f'"{R.side}": no enabled array on that side for {R.name}')
            if R.weight == "DWBA":
                n_dwba += 1
            else:
                n_num += 1
        c.reactions.append(R)

    if n_dwba > 0 and n_num > 0:
        top.fail_key("reactions", '"weight": either all enabled reactions use "DWBA" or none '
                                  "(a number and a cross-section are not comparable)")

    # ---- simulation
    s = top.sub("simulation")
    n = s.int("events")
    _require(0 < n <= 2000000000, s, "events", "must be between 1 and 2e9")
    s.bool("redoUntilHit", False)
    seed = s.int("seed", 0)
    _require(seed >= 0, s, "seed", "must be >= 0 (0 = a new seed every run)")
    s.done()

    top.done()
    return c


def load_file(path, allow_empty_levels=False):
    try:
        text = Path(path).read_text(encoding="utf-8")
    except OSError:
        raise jsonc.Error(str(path), 0, 0, "cannot open file") from None
    return load_text(text, str(path), allow_empty_levels)


def summary(c):
    """A few lines like Config::Print() in ClassConfig.h."""
    lines = [f" field   : B = {c.B_T:.3f} T, bore = {c.bore_mm:.1f} mm"]
    for A in c.arrays:
        lines.append(f" array   : {A.name:12s} {'enabled' if A.enabled else 'off':8s} "
                     f"{'upstream  ' if A.firstPos < 0 else 'downstream'}, detID {A.firstDetID:3d}-{A.firstDetID + A.numDet - 1:3d}")
    for R in c.reactions:
        w = "DWBA" if R.weight == "DWBA" else f"{R.weight:g}"
        lines.append(f" reaction: {R.name:18s} {'enabled' if R.enabled else 'off':8s} side {R.side:10s} weight {w}, "
                     f"{len(R.levels)} level(s)" + (f", iaea {R.iaea['filter']} <= {R.iaea['maxEx']:g} MeV" if R.iaea else ""))
    return "\n".join(lines)
