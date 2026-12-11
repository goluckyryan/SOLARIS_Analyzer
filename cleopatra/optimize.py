"""Setup optimization (greatPlan.md S11), for SolSim's Optimize tab: the field, beam energy, array positions and
recoil-detector position that maximize the thetaCM coverage of the picked levels, light and heavy both detected;
the recoil dE / E thicknesses from the available ones; the elum positions that block nothing of interest.

    import configcheck, optimize
    cfg = configcheck.load_file("working/config.jsonc")
    P = optimize.Problem(cfg, picks={0: [0.0], 1: [0.0, 1.0]})
    res = P.search(B=(1, 4, 0.25), E=(8.8, 8.8, 1), step=25)          # coarse global search
    s = res.front[0].setup; s = P.refine(s)                           # one point of the front, refined
    ev = P.evaluate(s)                                                 # scores and covered thetaCM per level

No Monte Carlo: the nominal beam on the axis, thetaCM on a grid. A level's thetaCM counts when
  - the light particle's first-loop hit lies on a detector of an array on the reaction's side (ClassDetGeo.h
    spans; facing out: the orbit inside the bore). The detectors are flat: coming back to the axis the orbit
    crosses a detector's plane at a distance between a (its centre line) and sqrt(a^2 + (w/2)^2) (its edge), so
    the hit z is in [z(edge), z(a)], z(r) = z0 (1 - asin(r / 2 rho) / pi) (kinematics.z_hit is z(a)); the
    thetaCM counts when that interval meets a detector (it hits at some phi),
  - it is not stopped by the recoil detector before (HELIOS code -12: its distance from the axis at the recoil z
    in [innerR, outerR) and its hit further than the recoil z),
  - the heavy recoil hits the recoil detector (innerR <= r <= outerR at its z, = recoil.band),
  - with the recoil detector after the downstream array, the heavy passes inside that array (its distance from
    the axis stays below distanceFromAxis_mm along the array). SimTransfer does not check this one (tube=False
    here reproduces SimTransfer).
Score of a level: sum of w(thetaCM) dthetaCM over those thetaCM [weighted degrees], w = exp(-thetaCM / 30 deg)
("exp": 1 at 0, 1/e at 30, 0.05 at 90 deg), (1 + cos thetaCM) / 2 ("forward") or 1 ("flat"). Score of an array: mean over the reactions reaching it of the mean over their picked
levels. One array: maximize its score; two (one upstream, one downstream): the trade-off of the two scores.
Layout: target at z = 0; upstream array - target - recoil detector and downstream array (the recoil before or
after the array) within the usable length; each array's near edge (firstPos_mm) and the recoil detector at least
`gap` from the target.
"""
import copy
import math

import numpy as np

import elum
import kinematics
import nucdata
import recoil

WEIGHTS = ("exp", "forward", "flat")
EXP_DEG = 30.0           # 1/e angle of the "exp" weight


def weight(th_deg, kind):
    th = np.asarray(th_deg, float)
    if kind == "exp":
        return np.exp(-th / EXP_DEG)
    return (1 + np.cos(np.radians(th))) / 2 if kind == "forward" else np.ones_like(th)


class Setup:
    """B [T, magnitude; the config's sign is kept], E [MeV/u], up / down: firstPos_mm of the upstream / downstream
    array (None without one), zr: recoil pos_mm."""
    def __init__(self, B, E, up, down, zr):
        self.B, self.E, self.up, self.down, self.zr = float(B), float(E), up, down, float(zr)

    def key(self):
        return (self.B, self.E, self.up, self.down, self.zr)

    def __repr__(self):
        return f"Setup(B={self.B:g}, E={self.E:g}, up={self.up}, down={self.down}, zr={self.zr:g})"


class Point:
    """One candidate of the search: setup, scores (upstream, downstream; None for an absent array)."""
    def __init__(self, setup, s_up, s_down):
        self.setup, self.s_up, self.s_down = setup, s_up, s_down


class Result:
    def __init__(self):
        self.points = []        # every per-(B, E) non-dominated candidate (the cloud)
        self.front = []         # the overall non-dominated ones, best first (by the sum of the scores)
        self.n_eval = 0


def _rz(rho, z0, z):
    """Distance from the axis at z of helices from the axis (rho, z0 arrays; z scalar or broadcastable)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        r = 2 * rho * np.abs(np.sin(np.pi * z / z0))
    return np.where(z * z0 > 0, r, np.nan)


def pareto(a, b):
    """Indices of the non-dominated points of (a, b) (both maximized), sorted by a descending."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    order = np.lexsort((-b, -a))
    keep, best = [], -np.inf
    for i in order:
        if b[i] > best + 1e-12:
            keep.append(i)
            best = b[i]
    return np.array(keep, int)


class Problem:
    def __init__(self, cfg, picks, weight_kind="forward", length=2300.0, gap=50.0, tube=True, only=None):
        """picks: {channel index (cfg.channels: reaction x beam; = the reaction index with one beam): [Ex of the picked
        levels]} (enabled reactions only count). only = "up" /
        "down": optimize that array alone, as if the other one were disabled (not in the layout, not scored, not
        written)."""
        self.cfg, self.weight_kind, self.length, self.gap, self.tube = cfg, weight_kind, float(length), float(gap), tube
        self.sign = 1 if cfg.B_T >= 0 else -1
        self.mt = nucdata.MassTable()
        ups = [A for A in cfg.arrays if A.enabled and A.firstPos < 0]
        downs = [A for A in cfg.arrays if A.enabled and A.firstPos > 0]
        if len(ups) > 1 or len(downs) > 1:
            raise ValueError("the optimizer handles one upstream and one downstream array (enabled)")
        self.A_up = ups[0] if ups and only != "down" else None
        self.A_down = downs[0] if downs and only != "up" else None
        self.picks = {i: list(v) for i, v in picks.items() if v and cfg.channels[i].enabled}
        self.groups = {}          # "up" / "down" -> [(reaction index, R, [Ex])]
        for side, A in (("up", self.A_up), ("down", self.A_down)):
            if A is None:
                continue
            g = [(i, cfg.channels[i], ex) for i, ex in sorted(self.picks.items())
                 if A in kinematics.reaching_arrays(cfg, cfg.channels[i])]
            if g:
                self.groups[side] = g
        if only in ("up", "down") and only not in self.groups:
            raise ValueError(f"no picked level reaches the {'upstream' if only == 'up' else 'downstream'} array")
        if not self.groups:
            raise ValueError("no picked level reaches an enabled array")

    # ---------------------------------------------------------------- geometry helpers
    @staticmethod
    def extent(A):
        return A.pos[-1] + A.length                 # near edge (firstPos) to far end

    def sides(self):
        return [s for s in ("up", "down") if s in self.groups]

    def array(self, side):
        return self.A_up if side == "up" else self.A_down

    def config_for(self, s):
        """A copy of the config with the setup in it (B, E, array positions, recoil z)."""
        c = copy.copy(self.cfg)
        c.B_T, c.beam_E_MeVu, c.recoil_pos = self.sign * s.B, s.E, s.zr
        c.arrays = []
        for A in self.cfg.arrays:
            A2 = copy.copy(A)
            if A is self.A_up and s.up is not None:
                A2.firstPos = s.up
            if A is self.A_down and s.down is not None:
                A2.firstPos = s.down
            if A.enabled and A is not self.A_up and A is not self.A_down:      # left out (only = up / down)
                A2.enabled = False
            c.arrays.append(A2)
        return c

    def feasible(self, s):
        """(ok, reason) for the layout of a setup."""
        g, L = self.gap, self.length
        lo, hi = 0.0, s.zr
        if s.zr < g:
            return False, f"recoil detector closer than {g:g} mm to the target"
        if self.A_up is not None and s.up is not None:
            if s.up > -g:
                return False, f"upstream array closer than {g:g} mm"
            lo = s.up - self.extent(self.A_up)
        if self.A_down is not None and s.down is not None:
            if s.down < g:
                return False, f"downstream array closer than {g:g} mm"
            far = s.down + self.extent(self.A_down)
            if s.down < s.zr < far:
                return False, "recoil detector inside the downstream array"
            hi = max(hi, far)
        if hi - lo > L + 1e-9:
            return False, f"layout {hi - lo:.0f} mm longer than {L:g} mm"
        return True, ""

    def span(self, s):
        """(z_lo, z_hi) of the layout: the upstream array's far end (or the target) to the furthest of the
        downstream array's far end and the recoil detector."""
        lo, hi = 0.0, s.zr
        if self.A_up is not None and s.up is not None:
            lo = s.up - self.extent(self.A_up)
        if self.A_down is not None and s.down is not None:
            hi = max(hi, s.down + self.extent(self.A_down))
        return lo, hi

    def magnet(self, s):
        """(z1, z2) of the usable length, centred on the layout (its mid-point = the layout's mid-point)."""
        lo, hi = self.span(s)
        mid = (lo + hi) / 2
        return mid - self.length / 2, mid + self.length / 2

    def tracks(self, s, ev=None, n=200):
        """For the trajectory lines of the layout plot: per picked reaction, its first state (the first level in
        the config if picked, else its first picked level) at the smallest covered thetaCM: dict rid, ex, th,
        light (z, r) from the target to its hit on the array, heavy (z, r) from the target to the recoil
        detector. Reactions with nothing covered are left out."""
        ev = ev or self.evaluate(s)
        c = self.config_for(s)
        out = []
        for i in sorted({k[0] for k in ev["per"]}):
            R = self.cfg.channels[i]
            mine = sorted(ex for (j, ex) in ev["per"] if j == i)
            ex = float(R.levels[0][0]) if float(R.levels[0][0]) in mine else mine[0]
            d = ev["per"][(i, ex)]
            if not d["covered"].any():
                continue
            th = float(d["th"][np.flatnonzero(d["covered"])[0]])
            K = kinematics.Kinematics(c, R, self.mt)
            L, H = K.light(ex, th), K.heavy(ex, th)
            side = "up" if float(L["z0"]) < 0 else "down"
            A = self.array(side)
            zh = float(K.z_hit(ex, th, A.perp))
            zl = np.linspace(0, zh, n)
            zH = np.linspace(0, s.zr, n)
            out.append({"rid": i, "ex": ex, "th": th, "side": side,
                        "light": (zl, _rz(float(L["rho"]), float(L["z0"]), zl)),
                        "heavy": (zH, _rz(float(H["rho"]), float(H["z0"]), zH))})
        return out

    # ---------------------------------------------------------------- the particles of one side, on a thetaCM grid
    def particles(self, side, B, E, th):
        """Flattened over (reaction, level, thetaCM) of the reactions reaching `side`: dict of arrays
        w (weight x dtheta / (reactions x levels)), zh (light first-loop hit on that array, nan if none),
        rL, z0L (light helix), rH, z0H (heavy helix), and the bookkeeping rid, ex, th."""
        c = copy.copy(self.cfg)
        c.B_T, c.beam_E_MeVu = self.sign * B, E
        A = self.array(side)
        g = self.groups[side]
        dth = th[1] - th[0]
        wt = weight(th, self.weight_kind) * dth
        out = {k: [] for k in ("w", "zh", "zh2", "rL", "z0L", "rH", "z0H", "rid", "ex", "th")}
        r_edge = math.hypot(A.perp, A.width / 2)
        for i, R, exs in g:
            K = kinematics.Kinematics(c, R, self.mt)
            for ex in exs:
                n = len(th)
                if ex > K.max_Ex():
                    nan = np.full(n, np.nan)
                    vals = dict(zh=nan, zh2=nan, rL=nan, z0L=nan, rH=nan, z0H=nan)
                else:
                    Lt, H = K.light(ex, th), K.heavy(ex, th)
                    rho, z0 = np.asarray(Lt["rho"], float), np.asarray(Lt["z0"], float)
                    with np.errstate(invalid="ignore", divide="ignore"):
                        u = A.perp / (2 * rho)
                        zh = z0 * (1 - np.arcsin(np.where(u <= 1, u, np.nan)) / math.pi)
                        zh2 = z0 * (1 - np.arcsin(np.minimum(r_edge / (2 * rho), 1)) / math.pi)   # at the edge
                    zh2 = np.where(np.isfinite(zh), zh2, np.nan)
                    if A.facing == "out":
                        zh = np.where(2 * rho <= self.cfg.bore_mm, zh, np.nan)
                        zh2 = np.where(np.isfinite(zh), zh2, np.nan)
                    vals = dict(zh=zh, zh2=zh2, rL=rho, z0L=z0, rH=np.asarray(H["rho"], float), z0H=np.asarray(H["z0"], float))
                for k, v in vals.items():
                    out[k].append(v)
                out["w"].append(wt / (len(g) * len(exs)))
                out["rid"].append(np.full(n, i))
                out["ex"].append(np.full(n, ex))
                out["th"].append(th)
        return {k: np.concatenate(v) for k, v in out.items()}

    def det_mask(self, side, P, F):
        """(len(F) x n) light hit on a detector of the side's array at firstPos F: its hit interval
        [zh2, zh] (flat detectors) meets a detector span."""
        A = self.array(side)
        F = np.asarray(F, float)[:, None]
        z1 = np.fmin(P["zh"], P["zh2"])[None, :] - F
        z2 = np.fmax(P["zh"], P["zh2"])[None, :] - F
        m = np.zeros(z1.shape, bool)
        with np.errstate(invalid="ignore"):
            for p in A.pos:
                lo, hi = (p, p + A.length) if side == "down" else (-p - A.length, -p)
                m |= (z2 >= lo) & (z1 <= hi)
        return m

    def heavy_mask(self, P, Z):
        """(n x len(Z)) the heavy hits the recoil detector at Z and the light is not stopped by it before."""
        c = self.cfg
        Z = np.asarray(Z, float)[None, :]
        rH = _rz(P["rH"][:, None], P["z0H"][:, None], Z)
        rL = _rz(P["rL"][:, None], P["z0L"][:, None], Z)
        with np.errstate(invalid="ignore"):
            hh = (rH >= c.recoil_innerR) & (rH <= c.recoil_outerR)
            blk = (rL >= c.recoil_innerR) & (rL < c.recoil_outerR) & (P["zh"][:, None] > Z)
        return hh & ~blk

    def tube_mask(self, P, Fd, dz=10.0):
        """(n x len(Fd)) the heavy stays inside the downstream array (r < distanceFromAxis) along it."""
        A = self.A_down
        if not self.tube or A is None:
            return np.ones((len(P["rH"]), len(Fd)), bool)
        ext = self.extent(A)
        zs = np.arange(0, ext + dz / 2, dz)
        out = np.zeros((len(P["rH"]), len(Fd)), bool)
        for j, f in enumerate(Fd):
            r = _rz(P["rH"][:, None], P["z0H"][:, None], (f + zs)[None, :])
            out[:, j] = np.nanmax(np.where(np.isfinite(r), r, np.inf), axis=1) < A.perp
        return out

    # ---------------------------------------------------------------- one setup
    def evaluate(self, s, step=0.05):
        """Scores of a setup: dict up / down (score or None), per = {(reaction index, Ex): {"th", "covered"
        (array mask, light on an array and heavy on the recoil detector), "score", "degrees", "side"}}, feasible."""
        th = np.arange(step, 180, step)
        ok, why = self.feasible(s)
        out = {"up": None, "down": None, "per": {}, "feasible": ok, "why": why, "th": th}
        for side in self.sides():
            P = self.particles(side, s.B, s.E, th)
            f = s.up if side == "up" else s.down
            m = self.det_mask(side, P, [f])[0] & self.heavy_mask(P, [s.zr])[:, 0]
            if self.A_down is not None and s.down is not None and s.zr >= s.down + self.extent(self.A_down):
                m &= self.tube_mask(P, [s.down])[:, 0]
            out[side] = float(np.sum(P["w"] * m))
            n = len(th)
            for k in range(0, len(m), n):
                key = (int(P["rid"][k]), float(P["ex"][k]))
                mk = m[k:k + n]
                d = out["per"].setdefault(key, {"th": th, "covered": np.zeros(n, bool), "sides": []})
                d["covered"] |= mk
                d["sides"].append(side)
        for d in out["per"].values():
            cov = d["covered"]
            d["degrees"] = float(cov.sum() * step)
            d["score"] = float(np.sum(weight(th, self.weight_kind)[cov]) * step)
        return out

    # ---------------------------------------------------------------- the global search
    def grids(self, step):
        """Position grids from the minimum gap outwards (so the closest allowed position is on them)."""
        g, L = self.gap, self.length
        ext_u = self.extent(self.A_up) if self.A_up else 0.0
        ext_d = self.extent(self.A_down) if self.A_down else 0.0
        Fu = (-g - np.arange(0, L - ext_u - g + 1e-9, step))[::-1] if self.A_up else np.array([np.nan])
        Fd = g + np.arange(0, L - ext_d - g + 1e-9, step) if self.A_down else np.array([np.nan])
        Z = g + np.arange(0, L - g + 1e-9, step)
        return Fu, Fd, Z

    def search(self, B, E, step=25.0, th_step=0.5, progress=None, cancel=None, keep_all=False):
        """Coarse global search over B = (min, max, step) [T] and E = (min, max, step) [MeV/u] (min = max: fixed),
        positions in `step` mm, thetaCM in th_step deg. progress(i, n), cancel() -> True to stop. keep_all: every
        candidate in res.points (tests), not only the per-(B, E) non-dominated ones."""
        self._keep_all = keep_all
        Bs = np.arange(B[0], B[1] + 1e-9, B[2]) if B[1] > B[0] else np.array([B[0]])
        Es = np.arange(E[0], E[1] + 1e-9, E[2]) if E[1] > E[0] else np.array([E[0]])
        th = np.arange(th_step, 180, th_step)        # = evaluate(step=th_step)
        Fu, Fd, Z = self.grids(step)
        has_up, has_down = "up" in self.groups, "down" in self.groups
        ext_u = self.extent(self.A_up) if self.A_up else 0.0
        ext_d = self.extent(self.A_down) if self.A_down else 0.0
        res = Result()
        n_all, k = len(Bs) * len(Es), 0
        L = self.length
        lo_u = (Fu - ext_u) if self.A_up else np.zeros(1)              # the layout's upstream end per Fu
        for b in Bs:
            for e in Es:
                if cancel and cancel():
                    return self._finish(res)
                k += 1
                if progress:
                    progress(k, n_all)
                pts = self._search_be(b, e, th, Fu, Fd, Z, has_up, has_down, ext_d, lo_u, L)
                res.points.extend(pts)
                res.n_eval += 1
        return self._finish(res)

    def _search_be(self, b, e, th, Fu, Fd, Z, has_up, has_down, ext_d, lo_u, L):
        """Per-(B, E) candidates: for each (downstream position, recoil z, before / after) the best feasible
        upstream position, then the non-dominated ones."""
        cand = []     # (s_up, s_down, fu, fd, z)
        Mu = Md = None
        if has_up:
            Pu = self.particles("up", b, e, th)
            Du = (self.det_mask("up", Pu, Fu) * Pu["w"][None, :]).astype(np.float32)
            Hu = self.heavy_mask(Pu, Z).astype(np.float32)
            Mu = Du @ Hu                                              # (Fu x Z), recoil before / no downstream array
        if has_down:
            Pd = self.particles("down", b, e, th)
            Dd = self.det_mask("down", Pd, Fd) * Pd["w"][None, :]
            Hd = self.heavy_mask(Pd, Z).astype(np.float32)
            MdA = Dd.astype(np.float32) @ Hd                          # (Fd x Z) recoil before the array
            Td = self.tube_mask(Pd, Fd)
            MdB = (Dd * Td.T).astype(np.float32) @ Hd                 # recoil after: the heavy through the array
        if self.A_down is not None and has_up:
            Tu = self.tube_mask(Pu, Fd)

        def best_up(M, thr):
            """max over Fu with lo_u >= thr (array per z) of M[:, z]; (value, index)."""
            ok = lo_u[:, None] >= thr[None, :] - 1e-9
            V = np.where(ok, M, -1.0)
            i = np.argmax(V, axis=0)
            return V[i, np.arange(V.shape[1])], i

        if self.A_down is None:                                       # upstream array only (recoil anywhere)
            if has_up:
                v, i = best_up(Mu, Z - L)
                for j in np.flatnonzero(v >= 0):
                    cand.append((float(v[j]), None, Fu[i[j]], None, Z[j]))
            return self._points(cand, b, e)
        for jd, fd in enumerate(Fd):
            far = fd + ext_d
            top = np.maximum(far, Z)                                  # layout's downstream end per z
            before = Z <= fd
            after = Z >= far
            for mode, zm in (("A", before), ("B", after)):
                if not zm.any():
                    continue
                zi = np.flatnonzero(zm)
                thr = top[zi] - L
                if has_up:
                    if mode == "A":
                        M = Mu[:, zi]
                    else:
                        M = (Du @ (Hu[:, zi] * Tu[:, jd:jd + 1].astype(np.float32)))
                    vu, iu = best_up(M, thr)
                else:                                                 # no picked upstream level: nearest position
                    vu = np.where(lo_u.max() >= thr - 1e-9, 0.0, -1.0)
                    iu = np.full(len(zi), int(np.argmax(lo_u)))
                vd = (MdA if mode == "A" else MdB)[jd, zi] if has_down else np.zeros(len(zi))
                for t in np.flatnonzero(vu >= 0):
                    cand.append((float(vu[t]) if has_up else None, float(vd[t]) if has_down else None,
                                 Fu[iu[t]] if self.A_up is not None else None, fd, Z[zi[t]]))
        return self._points(cand, b, e)

    def _points(self, cand, b, e):
        if not cand:
            return []
        a = np.array([c[0] if c[0] is not None else 0.0 for c in cand])
        d = np.array([c[1] if c[1] is not None else 0.0 for c in cand])
        keep = range(len(cand)) if getattr(self, "_keep_all", False) else pareto(a, d)
        out = []
        for i in keep:
            su, sd, fu, fd, z = cand[i]
            out.append(Point(Setup(b, e, None if fu is None or (isinstance(fu, float) and math.isnan(fu)) else float(fu),
                                   None if fd is None or (isinstance(fd, float) and math.isnan(fd)) else float(fd), z), su, sd))
        return out

    def _finish(self, res):
        if res.points:
            a = np.array([p.s_up or 0.0 for p in res.points])
            d = np.array([p.s_down or 0.0 for p in res.points])
            keep = pareto(a, d)
            res.front = sorted((res.points[i] for i in keep), key=lambda p: -((p.s_up or 0) + (p.s_down or 0)))
        return res

    # ---------------------------------------------------------------- local refinement
    def refine(self, s, fix_E=False, steps=(0.1, 0.25, 20.0), fine=(0.005, 0.02, 1.0), step=0.1, bounds=None,
               objective="both"):
        """Coordinate search from s with shrinking steps (B [T], E [MeV/u], positions [mm]) down to `fine`:
        a move is taken when the layout stays feasible, B and E stay within bounds ({"B": (lo, hi), "E": ...};
        default 0-4 T, 0-15 MeV/u) and the objective improves: "both": neither score drops and their sum grows;
        "up" / "down": that array's score grows, or stays and the other one grows."""
        bounds = {"B": (0.0, 4.0), "E": (0.0, 15.0), **(bounds or {})}
        def score(x):
            ev = self.evaluate(x, step=step)
            if not ev["feasible"]:
                return None
            return (ev["up"] or 0.0, ev["down"] or 0.0)
        def better(v, sc, e=1e-9):
            if objective == "both":
                return v[0] >= sc[0] - e and v[1] >= sc[1] - e and sum(v) > sum(sc) + e
            a, b = (0, 1) if objective == "up" else (1, 0)
            return v[a] > sc[a] + e or (abs(v[a] - sc[a]) <= e and v[b] > sc[b] + e)
        cur = Setup(*s.key())
        sc = score(cur)
        if sc is None:
            return cur
        names = ["B"] + ([] if fix_E else ["E"]) \
            + (["up"] if self.A_up is not None and cur.up is not None else []) \
            + (["down"] if self.A_down is not None and cur.down is not None else []) + ["zr"]
        st = {"B": steps[0], "E": steps[1], "up": steps[2], "down": steps[2], "zr": steps[2]}
        fn = {"B": fine[0], "E": fine[1], "up": fine[2], "down": fine[2], "zr": fine[2]}
        while any(st[n] >= fn[n] for n in names):
            moved = False
            for n in names:
                if st[n] < fn[n]:
                    continue
                for sgn in (1, -1):
                    x = Setup(*cur.key())
                    setattr(x, n, getattr(x, n) + sgn * st[n])
                    if n in ("B", "E") and not (0 < getattr(x, n) and bounds[n][0] - 1e-9 <= getattr(x, n) <= bounds[n][1] + 1e-9):
                        continue
                    v = score(x)
                    if v is not None and better(v, sc):
                        cur, sc, moved = x, v, True
                        break
            if not moved:
                for n in names:
                    st[n] /= 2
        return cur

    # ---------------------------------------------------------------- recoil dE - E thicknesses
    def telescope_choice(self, s, dE_list, E_list, tables, ev=None):
        """For a setup: every (dE, E) pair -> dict dE, E, punch (all covered heavies punch through dE), stop (and
        stop in E), metric (mean |dE - E| / (dE + E) over them), fails ([(reaction, Ex, why)]). Returns (rows,
        index of the chosen row or None): the pairs with punch and stop, smallest metric; else the pairs with
        punch, smallest metric; else None."""
        ev = ev or self.evaluate(s)
        c = self.config_for(s)
        rows = []
        for dE in dE_list:
            for E in E_list:
                vals, fails, punch, stop = [], [], True, True
                for (i, ex), d in ev["per"].items():
                    if not d["covered"].any():
                        continue
                    R = self.cfg.channels[i]
                    b = recoil.band(c, R, ex, tables, dE, E, True, step=d["th"][1] - d["th"][0])
                    m = d["covered"] & b["hit"]
                    codes = b["code"][m]
                    if (codes == recoil.STOP_DE).any() or (codes == recoil.STOP_TARGET).any():
                        punch = False
                        fails.append((R.name, ex, "stops in ΔE"))
                    if (codes == recoil.PUNCH).any():
                        stop = False
                        fails.append((R.name, ex, "punches through E"))
                    good = m & (b["code"] == recoil.STOP_E)
                    if good.any():
                        vals.append(np.abs(b["dE"][good] - b["E"][good]) / (b["dE"][good] + b["E"][good]))
                metric = float(np.mean(np.concatenate(vals))) if vals else float("nan")
                rows.append({"dE": dE, "E": E, "punch": punch, "stop": stop, "metric": metric, "fails": fails})
        best = None
        for need_stop in (True, False):
            ok = [k for k, r in enumerate(rows) if r["punch"] and (r["stop"] or not need_stop) and r["metric"] == r["metric"]]
            if ok:
                best = min(ok, key=lambda k: rows[k]["metric"])
                break
        return rows, best

    # ---------------------------------------------------------------- the elum
    def elum_scan(self, s, geo, zs, ev=None, nphi=90, progress=None):
        """For a setup and an elum geometry (configcheck.ElumGeo; its pos is varied over zs): per z a dict
        z, blocked (weighted fraction of the covered light particles and heavy recoils it stops before their
        detector), collide (reason or ""), allowed. progress(k, n) after each z."""
        ev = ev or self.evaluate(s)
        c = self.config_for(s)
        th = ev["th"]
        sign = self.sign
        parts = []           # (theta from +z [rad], rho, z0, stop z, weight)
        for (i, ex), d in ev["per"].items():
            cov = d["covered"]
            if not cov.any():
                continue
            K = kinematics.Kinematics(c, self.cfg.channels[i], self.mt)
            L, H = K.light(ex, th[cov]), K.heavy(ex, th[cov])
            w = weight(th[cov], self.weight_kind)
            P = {"rL": np.asarray(L["rho"], float), "z0L": np.asarray(L["z0"], float)}
            A = self.A_down
            zh = None
            if A is not None and s.down is not None:
                with np.errstate(invalid="ignore", divide="ignore"):
                    u = A.perp / (2 * P["rL"])
                    zh = P["z0L"] * (1 - np.arcsin(np.where(u <= 1, u, np.nan)) / math.pi)
            fwd = P["z0L"] > 0                                         # light going downstream: on the downstream array
            if fwd.any() and zh is not None:
                parts.append((np.radians(180 - np.asarray(L["thetaLab"], float))[fwd], P["rL"][fwd], P["z0L"][fwd],
                              zh[fwd], w[fwd]))
            parts.append((np.radians(np.asarray(H["thetaLab"], float)), np.asarray(H["rho"], float),
                          np.asarray(H["z0"], float), np.full(cov.sum(), s.zr), w))
        if not parts:
            return []
        tl, rho, z0, zstop, w = (np.concatenate([p[k] for p in parts]) for k in range(5))
        m1, m2 = self.magnet(s)
        out = []
        for k, z in enumerate(zs):
            if progress:
                progress(k, len(zs))
            g = copy.copy(geo)
            g.pos = float(z)
            g.maxLoops = 1000
            collide = ""
            start = z - (0 if g.type == "stub" else g.blockerGap)
            end = z + (g.length if g.type == "stub" else 0)
            if start < m1 - 1e-9 or end > m2 + 1e-9:
                collide = "outside the usable length"
            planes = [z] if g.type == "stub" else [z - g.blockerGap, z]
            if self.A_down is not None and s.down is not None and g.type != "stub":
                rmax = max(g.blockerOuterR, g.outerR if g.type == "S1" else g.radius)
                if rmax > self.A_down.perp and any(s.down - 1 <= p <= s.down + self.extent(self.A_down) + 1 for p in planes):
                    collide = "collides with the downstream array"
            if g.type != "stub" and any(abs(p - s.zr) < 10 for p in planes):
                collide = "too close to the recoil detector"
            if g.type != "stub" and z - g.blockerGap <= 0:
                collide = "blocker behind the target"
            if g.type == "stub":
                E = elum.Elum(g, self.cfg.bore_mm)
                phis = 2 * np.pi * np.arange(nphi) / nphi
                hit, turns = E.stub_hits(tl[:, None], phis[None, :], rho[:, None], sign)
                with np.errstate(invalid="ignore"):
                    zhit = turns * z0[:, None]
                    blk = (hit & (zhit < zstop[:, None])).mean(axis=1)
            else:
                rb = _rz(rho, z0, z - g.blockerGap)
                rd = _rz(rho, z0, z)
                with np.errstate(invalid="ignore"):
                    on_b = (rb >= g.blockerInnerR) & (rb <= g.blockerOuterR) & (z - g.blockerGap < zstop)
                    area = (rd <= g.radius) if g.type == "disk" else ((rd >= g.innerR) & (rd <= g.outerR))
                    on_d = area & (z < zstop)
                blk = (on_b | on_d).astype(float)
            frac = float(np.sum(w * blk) / np.sum(w))
            out.append({"z": float(z), "blocked": frac, "collide": collide, "allowed": frac == 0 and not collide})
        return out


def best_point(front, objective="both"):
    """The front's point for an objective: "both": the largest sum of the scores; "up" / "down": the largest
    score of that array, ties broken by the other one."""
    if not front:
        return None
    if objective == "both":
        return max(front, key=lambda p: (p.s_up or 0) + (p.s_down or 0))
    a, b = ("s_up", "s_down") if objective == "up" else ("s_down", "s_up")
    return max(front, key=lambda p: (getattr(p, a) or 0, getattr(p, b) or 0))


def intervals(rows):
    """Contiguous allowed z ranges [(z1, z2)] of elum_scan rows."""
    out, cur = [], None
    for r in rows:
        if r["allowed"]:
            cur = [r["z"], r["z"]] if cur is None else [cur[0], r["z"]]
        elif cur is not None:
            out.append(tuple(cur))
            cur = None
    if cur is not None:
        out.append(tuple(cur))
    return out
