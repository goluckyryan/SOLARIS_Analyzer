"""Validate working/config.jsonc: the Python mirror of cleopatra/ClassConfig.h.

    import configcheck
    cfg = configcheck.load_file("config.jsonc")   # raises jsonc.Error with file and key path
    cfg.reactions[0].name                          # "32Si(d,p)33Si"  (one per config reaction, first beam)
    cfg.channels                                   # every (reaction, beam), = the C++ reaction.recoil

Same rules and the same messages as ClassConfig.h, so the C++ programs and the Python tools accept and
reject the same files; tests/config/run_tests.py runs every case through both. Change them together.
Standard library only.
"""
import copy
import math
import os
from pathlib import Path

import jsonc
import nucdata

__all__ = ["load_file", "load_text", "Config", "load_simchecker_text", "PLOT_NAMES"]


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


ELUM_TYPE_KEYS = {"disk": ("radius_mm", "blockerR_mm", "blockerGap_mm"),
                  "S1": ("innerR_mm", "outerR_mm", "rings", "sectors", "blockerInnerR_mm", "blockerOuterR_mm",
                         "blockerGap_mm"),
                  "stub": ("perpDist_mm", "phi_deg", "length_mm", "width_mm")}
ELUM_THICKNESS = {"disk": 500.0, "S1": 530.0, "stub": 80.0}     # um of Si (Ryan, 2026-12-07)


class ElumGeo:
    """config.jsonc "detectors.elum" (= ClassDetGeo.h ElumGeo); lengths in mm, thickness in um, phi in deg."""
    def __init__(self):
        self.enabled = False
        self.type = "disk"
        self.pos = 0.0
        self.thickness = 0.0
        self.radius = 0.0
        self.innerR = self.outerR = 0.0
        self.rings = self.sectors = 16
        self.blockerGap = self.blockerInnerR = self.blockerOuterR = 0.0
        self.perpDist = self.phi = self.length = self.width = 0.0
        self.maxLoops = 3

    def blocker_pos(self):
        return self.pos - self.blockerGap


class Reaction:
    """One channel = (config reaction, beam): index (channel index; in cfg.reactions: the config index),
    ri / bi (config reaction / beam index), beam*, light*, heavy*, tables, decay, levels."""
    pass


class Beam:
    """One entry of "beam.isotopes": index, name, label (with [Ex] for a repeated isotope), A, Z, Ex_MeV,
    fraction, table."""
    pass


class Config:
    """What ClassConfig.h fills, in plain attributes."""

    def stopping_table(self, ion):
        return f"stopping/{ion}_in_{self.material_name}.txt"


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
    yet (a design in SolSim's Kinematics tab, about to get levels)."""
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

    # ---- beam: "isotopes" (a list), with "Ex_MeV" and "fractions" lists of the same length; the rest is shared
    b = top.sub("beam")
    isos = b.array("isotopes")
    if not isos:
        b.fail_key("isotopes", "needs at least one isotope")
    nb = len(isos)
    exs, fracs = [0.0] * nb, [1.0] * nb
    if b.has("Ex_MeV"):
        exs = b.num_list("Ex_MeV")
        _require(len(exs) == nb, b, "Ex_MeV", f"needs one value per isotope ({nb})")
    else:
        b.known("Ex_MeV")
    if b.has("fractions"):
        fracs = b.num_list("fractions")
        _require(len(fracs) == nb, b, "fractions", f"needs one value per isotope ({nb})")
    else:
        b.known("fractions")
    c.beams = []
    for i, iso in enumerate(isos):
        where = f"isotopes[{i}]"
        if not isinstance(iso, str):
            b.fail_key(where, 'must be a string "..."')
        bs = Beam()
        bs.index = i
        bs.A, bs.Z = _lookup(mt, iso, b, where)
        bs.name = mt.name(bs.A, bs.Z)
        bs.Ex_MeV = exs[i]
        bs.fraction = fracs[i]
        _require(bs.Ex_MeV >= 0, b, "Ex_MeV", f"entry {i} must be >= 0")
        _require(bs.fraction > 0, b, "fractions", f"entry {i} must be > 0")
        for o in c.beams:
            if (o.A, o.Z, o.Ex_MeV) == (bs.A, bs.Z, bs.Ex_MeV):
                b.fail_key(where, f'"{bs.name}" with Ex_MeV {bs.Ex_MeV:g} is listed twice')
        c.beams.append(bs)
    # a repeated isotope (an isomeric beam) carries its Ex in the channel names: "26Al[0.228](d,p)27Al"
    for bs in c.beams:
        n = sum((o.A, o.Z) == (bs.A, bs.Z) for o in c.beams)
        bs.label = bs.name + (f"[{bs.Ex_MeV:g}]" if n > 1 and bs.Ex_MeV > 0 else "")
    c.beam_E_MeVu = b.num("E_MeVu")
    for k in ("E_sigma_MeVu", "theta_mrad", "theta_sigma_mrad", "phi_mrad", "x_mm", "x_sigma_mm", "y_mm", "y_sigma_mm"):
        setattr(c, "beam_" + k, b.num(k, 0))
    _require(c.beam_E_MeVu > 0, b, "E_MeVu", "must be > 0")
    for k in ("E_sigma_MeVu", "theta_sigma_mrad", "x_sigma_mm", "y_sigma_mm"):
        _require(b.num(k, 0) >= 0, b, k, "must be >= 0")
    b.done()

    # ---- target
    t = top.sub("target")
    c.targetA, c.targetZ = _lookup(mt, t.str("isotope"), t, "isotope")
    c.target_name = mt.name(c.targetA, c.targetZ)
    c.density_gcm3 = t.num("density_gcm3")
    c.thickness_cm = t.num("thickness_cm")
    c.scattering = t.bool("scattering", False)
    _require(c.density_gcm3 > 0, t, "density_gcm3", "must be > 0")
    _require(c.thickness_cm >= 0, t, "thickness_cm", "must be >= 0")

    # the target material: [[name, count], ...] (default: the pure target isotope); names the stopping tables
    c.material = []                           # (name, A, Z, count)
    if t.has("compound"):
        cj = t.array("compound")
        if not cj:
            t.fail_key("compound", "needs at least one [name, count]")
        has_target = False
        for i, e in enumerate(cj):
            where = f"compound[{i}]"
            if not (isinstance(e, list) and len(e) == 2 and isinstance(e[0], str) and _is_number(e[1])):
                t.fail_key(where, 'must be ["name", count], e.g. ["d", 2]')
            A, Z = _lookup(mt, e[0], t, where)
            n = float(e[1])
            _require(n > 0, t, where, "count must be > 0")
            has_target |= (A, Z) == (c.targetA, c.targetZ)
            c.material.append((mt.name(A, Z), A, Z, n))
        _require(has_target, t, "compound", f'does not contain the target isotope "{c.target_name}"')
    else:
        t.known("compound")
        c.material.append((c.target_name, c.targetA, c.targetZ, 1.0))
    c.material_name = "_".join(name + ("" if n == 1 else f"{n:g}") for name, A, Z, n in c.material)
    c.stopping_source = t.one_of("stopping", ["pycatima", "tables"], "pycatima")
    if c.stopping_source == "tables":
        bt = t.sub("beamTables")                      # one table per beam isotope: {"32Si": "path", ...}
        for bs in c.beams:
            bs.table = bt.str(bs.name)
            _require(bs.table != "", bt, bs.name, "must not be empty")
        bt.done()
    else:
        if t.has("beamTables"):
            t.fail_key("beamTables", 'is only used with "stopping": "tables"')
        t.known("beamTables")
        for bs in c.beams:
            bs.table = c.stopping_table(bs.name)
    t.done()

    # ---- detectors
    d = top.sub("detectors")
    r = d.sub("recoil")
    c.recoil_pos = r.num("pos_mm")
    inner = r.num("innerR_mm")
    outer = r.num("outerR_mm")
    c.recoil_innerR, c.recoil_outerR = inner, outer
    r.bool("requireCoincidence", False)
    _require(inner >= 0, r, "innerR_mm", "must be >= 0")
    _require(outer > inner, r, "outerR_mm", "must be larger than innerR_mm")
    c.recoil_dE_um = r.num("dE_um", 70)                 # Si dE-E telescope (SolSim's Recoil tab, S9); = ClassConfig.h
    c.recoil_E_um = r.num("E_um", 1000)
    _require(c.recoil_dE_um > 0, r, "dE_um", "must be > 0")
    _require(c.recoil_E_um > 0, r, "E_um", "must be > 0")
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
        c.extra_recoil_pos = [float(v) for v in z] if on else []
        x.done()
    else:
        d.known("extraRecoil")

    # elum (luminosity detector, greatPlan.md S8): one per experiment, downstream; per-type defaults are the
    # real detectors; keys of another type are refused; checked even when disabled. = ClassConfig.h
    c.elum = ElumGeo()
    if d.has("elum"):
        e = d.sub("elum")
        g = c.elum
        g.enabled = e.bool("enabled")
        g.type = e.one_of("type", ["disk", "S1", "stub"])
        own = ELUM_TYPE_KEYS[g.type]
        for t, keys in ELUM_TYPE_KEYS.items():
            if t == g.type:
                continue
            for k in keys:
                if k in own:
                    continue
                if e.has(k):
                    e.fail_key(k, f'is not used by type "{g.type}"')
                e.known(k)
        if g.type == "stub":
            g.pos = e.num("pos_mm", 10)                # stub: z of its upstream end
            _require(g.pos > 0, e, "pos_mm", "must be > 0 (the elum is downstream of the target)")
        elif g.enabled or e.has("pos_mm"):
            g.pos = e.num("pos_mm")
            _require(g.pos > 0, e, "pos_mm", "must be > 0 (the elum is downstream of the target)")
        else:
            e.known("pos_mm")
        g.thickness = e.num("thickness_um", ELUM_THICKNESS[g.type])
        _require(g.thickness > 0, e, "thickness_um", "must be > 0")
        if g.type == "disk":
            g.radius = e.num("radius_mm", math.sqrt(400 / math.pi))
            g.blockerInnerR = 0.0
            g.blockerOuterR = e.num("blockerR_mm", 15)
            g.blockerGap = e.num("blockerGap_mm", 10)
            _require(g.radius > 0, e, "radius_mm", "must be > 0")
            _require(g.blockerOuterR >= 0, e, "blockerR_mm", "must be >= 0")
        elif g.type == "S1":
            g.innerR = e.num("innerR_mm", 24)
            g.outerR = e.num("outerR_mm", 48)
            nr, ns = e.int("rings", 16), e.int("sectors", 16)
            g.blockerInnerR = e.num("blockerInnerR_mm", 15)
            g.blockerOuterR = e.num("blockerOuterR_mm", 60)
            g.blockerGap = e.num("blockerGap_mm", 10)
            _require(g.innerR >= 0, e, "innerR_mm", "must be >= 0")
            _require(g.outerR > g.innerR, e, "outerR_mm", "must be larger than innerR_mm")
            _require(1 <= nr <= 1000, e, "rings", "must be between 1 and 1000")
            _require(1 <= ns <= 1000, e, "sectors", "must be between 1 and 1000")
            g.rings, g.sectors = nr, ns
            _require(g.blockerInnerR >= 0, e, "blockerInnerR_mm", "must be >= 0")
            _require(g.blockerOuterR > g.blockerInnerR, e, "blockerOuterR_mm", "must be larger than blockerInnerR_mm")
        else:
            g.perpDist = e.num("perpDist_mm", 100)
            g.phi = e.num("phi_deg", 0)
            g.length = e.num("length_mm", 50)
            g.width = e.num("width_mm", 10)
            _require(g.perpDist > 0, e, "perpDist_mm", "must be > 0")
            _require(g.perpDist < c.bore_mm, e, "perpDist_mm", "must be inside the bore (< bore_mm)")
            _require(g.length > 0, e, "length_mm", "must be > 0")
            _require(g.width > 0, e, "width_mm", "must be > 0")
        if g.type != "stub":
            _require(g.blockerGap >= 0, e, "blockerGap_mm", "must be >= 0")
            if g.pos > 0:
                _require(g.blockerGap < g.pos, e, "blockerGap_mm",
                         "must be smaller than pos_mm (the blocker is between the target and the detector)")
        g.maxLoops = e.int("maxLoops", 3)
        _require(1 <= g.maxLoops <= 1000, e, "maxLoops", "must be between 1 and 1000")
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
        A.facing = a.one_of("facing", ["out", "in"])
        esig = a.num("eSigma_MeV", 0)
        zsig = a.num("zSigma_mm", 0)
        _require(perp > 0, a, "distanceFromAxis_mm", "must be > 0")
        _require(width > 0, a, "width_mm", "must be > 0")
        _require(length > 0, a, "length_mm", "must be > 0")
        _require(blocker >= 0, a, "blockerLength_mm", "must be >= 0")
        _require(esig >= 0, a, "eSigma_MeV", "must be >= 0")
        _require(zsig >= 0, a, "zSigma_mm", "must be >= 0")
        a.done()
        A.perp, A.width, A.length, A.blocker = perp, width, length, blocker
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

    # ---- reactions. Every reaction runs with every beam: c.channels has one entry per (reaction, beam),
    # reaction-major (= the C++ reaction.recoil and the tree's rID). c.reactions has one entry per config
    # reaction (index = config index), with the physics of its first beam, for the editors.
    lst = top.array("reactions")
    if not lst:
        top.fail_key("reactions", "needs at least one reaction")
    seen = set()
    c.reactions, c.channels = [], []
    target_name = mt.name(c.targetA, c.targetZ)
    for i, rj in enumerate(lst):
        r = Obj(rj, f"reactions[{i}]", source)
        lightA, lightZ = _lookup(mt, r.str("light"), r, "light")
        light_name = mt.name(lightA, lightZ)
        heavy, names = [], []
        for bs in c.beams:
            hA, hZ = bs.A + c.targetA - lightA, bs.Z + c.targetZ - lightZ
            _lookup_az(mt, hA, hZ, r, f"the heavy recoil of beam {bs.label}, beam + target - light,")
            heavy.append((hA, hZ, mt.name(hA, hZ)))
            names.append(f"{bs.label}({target_name},{light_name}){mt.name(hA, hZ)}")
        heavy_names = []                             # the distinct heavy recoils, in beam order
        for h in heavy:
            if h[2] not in heavy_names:
                heavy_names.append(h[2])

        enabled = r.bool("enabled", True)
        side = r.one_of("side", ["both", "upstream", "downstream"], "both")

        # relative yield between reactions, used only without DWBA (with DWBA: the cross-sections)
        if r.has("weight") and isinstance(r.raw("weight"), str):
            r.fail_key("weight", 'must be a number ("DWBA" was removed: with a DWBA file the reactions\' '
                                 'yields follow their DWBA cross-sections)')
        weight = r.num("weight", 1.0)
        _require(weight > 0, r, "weight", 'must be > 0 (use "enabled": false to switch a reaction off)')

        if c.stopping_source == "tables" and (r.has("tables") or enabled):
            tb = r.sub("tables")                 # required for enabled reactions with "stopping": "tables"
            light_table = tb.str("light")
            _require(light_table != "", tb, "light", "must not be empty")
            # "heavy": a path, or {"<heavy>": path, ...} with one table per heavy recoil (several beams)
            if tb.has("heavy") and isinstance(tb.raw("heavy"), dict):
                th = tb.sub("heavy")
                heavy_tables = []
                for h in heavy:
                    heavy_tables.append(th.str(h[2]))
                    _require(heavy_tables[-1] != "", th, h[2], "must not be empty")
                th.done()
            else:
                hp = tb.str("heavy")
                _require(hp != "", tb, "heavy", "must not be empty")
                if len(heavy_names) > 1:
                    tb.fail_key("heavy", "must be {" + ", ".join(f'"{n}": path' for n in heavy_names)
                                + "}: one table per heavy recoil (one per beam)")
                heavy_tables = [hp] * len(heavy)
            tb.done()
        else:
            if r.has("tables"):
                r.fail_key("tables", 'is only used with "stopping": "tables" in target')
            r.known("tables")
            light_table = c.stopping_table(light_name)
            heavy_tables = [c.stopping_table(h[2]) for h in heavy]

        # decay of the heavy recoil: "light" names the light daughter; the heavy daughter = heavy - light
        isDecay, dlA, dlZ = False, 0, 0
        if r.has("decay"):
            dc = r.sub("decay")
            isDecay = dc.bool("enabled", False)
            dlA, dlZ = _lookup(mt, dc.str("light"), dc, "light")
            if isDecay:
                for h, n in zip(heavy, names):
                    _lookup_az(mt, h[0] - dlA, h[1] - dlZ, dc, f"the heavy daughter of {n}, heavy - decay light,")
            dc.done()
        else:
            r.known("decay")

        levels = []                              # the same rows for every beam (Ex of each channel's heavy)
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
            levels.append(vals)

        if r.has("iaea"):
            r.fail_key("iaea", "was removed: pick IAEA levels in SolSim's Kinematics tab (`Solaris solsim`) "
                               "or list them with `Solaris levels <nuclide>`; delete this block")

        if enabled and not levels and not allow_empty_levels:
            r.fail(f'{names[0]} has no levels (add rows to "levels", e.g. from IAEA in SolSim\'s Kinematics tab)')
        r.done()

        if enabled:
            found = any(A.enabled and (side == "both" or (side == "upstream" and A.firstPos < 0)
                                       or (side == "downstream" and A.firstPos > 0)) for A in c.arrays)
            if not found:
                r.fail_key("side", f'"{side}": no enabled array on that side for {names[0]}')

        for k, bs in enumerate(c.beams):
            R = Reaction()
            R.index = len(c.channels)            # channel index
            R.ri, R.bi = i, k                    # config reaction index, beam index
            R.name = names[k]
            R.enabled, R.side, R.weight = enabled, side, weight
            R.beamA, R.beamZ, R.beam_Ex_MeV, R.beam_fraction = bs.A, bs.Z, bs.Ex_MeV, bs.fraction
            R.beam_name, R.beam_label, R.beam_table = bs.name, bs.label, bs.table
            R.lightA, R.lightZ = lightA, lightZ
            R.heavyA, R.heavyZ = heavy[k][0], heavy[k][1]
            R.light_table, R.heavy_table = light_table, heavy_tables[k]
            R.isDecay = isDecay
            R.decay_lightA, R.decay_lightZ = dlA, dlZ
            R.decayA, R.decayZ = (R.heavyA - dlA, R.heavyZ - dlZ) if isDecay else (0, 0)
            R.levels = [list(v) for v in levels]
            if enabled:
                key = R.name + (f" decay {R.decayA},{R.decayZ}" if R.isDecay else "")
                if key in seen:
                    r.fail(f'{R.name} is listed twice (switch one off with "enabled": false)')
                seen.add(key)
            c.channels.append(R)
            if k == 0:
                Q = copy.copy(R)
                Q.index = i
                Q.levels = R.levels                 # shared list: an edit of the reaction's levels is one edit
                c.reactions.append(Q)
        for R in c.channels[-len(c.beams):]:
            R.levels = c.reactions[i].levels        # every beam's channel shares the reaction's rows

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


def elastic_channels(c):
    """The elum's elastic channels of a config, for SolSim's Elastic tab: every beam on every nucleus of the
    target material (not simulated by SimTransfer)."""
    out = []
    for bs in c.beams:
        for name, A, Z, cnt in c.material:
            R = Reaction()
            R.index = len(c.channels) + len(out)
            R.ri, R.bi = None, bs.index
            R.isElastic = True
            R.enabled = True
            R.side = "both"
            R.beamA, R.beamZ, R.beam_Ex_MeV, R.beam_fraction = bs.A, bs.Z, bs.Ex_MeV, bs.fraction
            R.beam_name, R.beam_label, R.beam_table = bs.name, bs.label, bs.table
            R.targetA, R.targetZ = A, Z
            R.lightA, R.lightZ = A, Z
            R.heavyA, R.heavyZ = bs.A, bs.Z
            R.name = f"{bs.label}({name},{name}){bs.label}"
            R.light_name = name
            R.light_table = c.stopping_table(name)
            R.heavy_table = bs.table
            R.isDecay = False
            R.levels = [[0.0, 1.0, 1.0, 0.0]]
            R.weight = 1.0
            R.per_molecule = cnt
            out.append(R)
    return out


def channel(c, ri, bi=0):
    """The channel of config reaction ri with beam bi (c.channels is reaction-major)."""
    return c.channels[ri * len(c.beams) + bi]


def channels_of(c, ri):
    """Every beam's channel of config reaction ri, in beam order."""
    nb = len(c.beams)
    return c.channels[ri * nb:(ri + 1) * nb]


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
    for bs in c.beams:
        lines.append(f" beam    : {bs.label}, Ex = {bs.Ex_MeV:.3f} MeV, fraction {bs.fraction:g}")
    for R in c.channels:
        lines.append(f" reaction: {R.name:18s} {'enabled' if R.enabled else 'off':8s} side {R.side:10s} weight {R.weight:g}, "
                     f"{len(R.levels)} level(s)")
    return "\n".join(lines)


# ------------------------------------------------------------------ simChecker.jsonc
PLOT_NAMES = ["pEZ", "pRecoilXY", "pThetaCM", "pExCal", "pArrayXY", "pInfo", "pRecoilXY1",
              "pRecoilXY2", "pTDiffZ", "pRecoilRThetaCM", "pRecoilRZ", "pRecoilRTR",
              "pThetaCM_Z", "pBeamXY", "pExCalBudget", "pHitID", "pQCal", "pEmpty"]   # the Sim Result pads
EXCAL_OPTIONS = ("E", "XY", "EXY", "fit")  # "pExCal_option": ExCal_E, _XY, _EXY overlaid on pExCal; "fit" = FWHM per level


class SimCheckerConfig:
    """canvas (rows padded with "pEmpty" to equal length), gate, thetaCMMax_deg (None = "auto"),
    pExCal_option (list of "E" / "XY" / "EXY" / "fit"), kinematicLines (bool), exRange_MeV ((min, max) or None = "auto"),
    allChannels (bool: every channel in one set of pads, pExCal drawn as pQCal), qRange_MeV ((min, max) or None = "auto")."""
    pass


def load_simchecker_text(text, source):
    """Validate simChecker.jsonc text (the Sim Result tab's pads, gate and ranges)."""
    top = Obj(jsonc.loads(text, source), "", source)
    t = top.str("type")
    if t != "simChecker":
        top.fail_key("type", f'is "{t}", Sim Result needs a "simChecker" file')
    canvas = top.array("canvas")
    if not canvas:
        top.fail_key("canvas", "needs at least one row")
    for r, row in enumerate(canvas):
        if not isinstance(row, list) or not row:
            top.fail_key(f"canvas[{r}]", 'must be a non-empty row [ "pEZ", ... ]')
    ncol = max(len(row) for row in canvas)
    c = SimCheckerConfig()
    c.canvas = []
    for r, row in enumerate(canvas):
        out = []
        for k in range(ncol):
            if k >= len(row):
                out.append("pEmpty")
                continue
            name, where = row[k], f"canvas[{r}][{k}]"
            if not isinstance(name, str):
                top.fail_key(where, "must be a plot name string")
            if name not in PLOT_NAMES:
                top.fail_key(where, f'"{name}" is not a plot name (see the list at the top of the file)')
            out.append(name)
        c.canvas.append(out)
    c.gate = top.str("gate", "hit == 1")
    c.thetaCMMax_deg = None
    if top.has("thetaCMMax_deg") and isinstance(top.j["thetaCMMax_deg"], str):
        if top.str("thetaCMMax_deg") != "auto":
            top.fail_key("thetaCMMax_deg", 'must be a number or "auto"')
    else:
        v = top.num("thetaCMMax_deg", -1)
        c.thetaCMMax_deg = v if v > 0 else None
    c.pExCal_option = []
    if top.has("pExCal_option"):
        for i, v in enumerate(top.array("pExCal_option")):
            if not isinstance(v, str) or v not in EXCAL_OPTIONS:
                top.fail_key("pExCal_option", f'entry {i}: use "E", "XY", "EXY" or "fit"')
            if v in c.pExCal_option:
                top.fail_key("pExCal_option", f'"{v}" is listed twice')
            c.pExCal_option.append(v)
    c.kinematicLines = top.bool("kinematicLines", False)
    c.exRange_MeV = None
    if top.has("exRange_MeV") and isinstance(top.j["exRange_MeV"], str):
        if top.str("exRange_MeV") != "auto":
            top.fail_key("exRange_MeV", 'must be "auto" or [min, max]')
    elif top.has("exRange_MeV"):
        r = top.num_list("exRange_MeV")
        if len(r) != 2 or not r[0] < r[1]:
            top.fail_key("exRange_MeV", 'must be "auto" or [min, max] with min < max')
        c.exRange_MeV = (r[0], r[1])
    c.allChannels = top.bool("allChannels", False)
    c.qRange_MeV = None
    if top.has("qRange_MeV") and isinstance(top.j["qRange_MeV"], str):
        if top.str("qRange_MeV") != "auto":
            top.fail_key("qRange_MeV", 'must be "auto" or [min, max]')
    elif top.has("qRange_MeV"):
        r = top.num_list("qRange_MeV")
        if len(r) != 2 or not r[0] < r[1]:
            top.fail_key("qRange_MeV", 'must be "auto" or [min, max] with min < max')
        c.qRange_MeV = (r[0], r[1])
    top.done()
    return c
