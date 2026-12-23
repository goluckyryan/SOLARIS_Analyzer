"""The luminosity detector (elum), greatPlan.md S8, for SolSim's Elastic tab (SimTransfer does not simulate
it). The helix is ClassHelix.h's (HELIOS); cal_hit follows one particle and is the reference that the
vectorized scans (round_hits, stub_hits) are checked against in tests/elum.

    import configcheck, elum
    cfg = configcheck.load_file("working/config.jsonc")
    E = elum.Elum(cfg.elum, cfg.bore_mm)
    h = E.cal_hit(theta, phi, rho, sign)          # dict: code, x, y, rho, z, ring, sector, cosInc

Standard library only (numpy not needed); one particle per call.
"""
import math

HIT, UPSTREAM, STOPPED, BLOCKED, MISSED, TOO_MANY_LOOPS = 1, -1, -2, -3, -4, -5
CODE_MSG = {HIT: "hit the elum", UPSTREAM: "goes upstream (never reaches the elum)",
            STOPPED: "stopped before the elum (array, recoil detector or bore)",
            BLOCKED: "stopped by the elum blocker", MISSED: "passes the elum without hitting it",
            TOO_MANY_LOOPS: "reaches the elum after more than maxLoops turns (slow, near the axis)"}
SI_DENSITY = 2.329          # g/cm3
E2 = 1.439964547            # MeV fm
NAN = float("nan")


# ---------------------------------------------------------------- helix (= ClassHelix.h)
def phase(z, theta, phi, rho, sign):
    return math.tan(theta) * z / rho - sign * phi


def hx(z, theta, phi, rho, sign, x0=0.0):
    return rho * (math.sin(phase(z, theta, phi, rho, sign)) + sign * math.sin(phi)) + x0


def hy(z, theta, phi, rho, sign, y0=0.0):
    return rho * sign * (math.cos(phase(z, theta, phi, rho, sign)) - math.cos(phi)) + y0


def dxdz(z, theta, phi, rho, sign):
    return math.tan(theta) * math.cos(phase(z, theta, phi, rho, sign))


def dydz(z, theta, phi, rho, sign):
    return -sign * math.tan(theta) * math.sin(phase(z, theta, phi, rho, sign))


# ---------------------------------------------------------------- Rutherford (CM)
def rutherford_a(Z1, Z2, Ecm):
    """(dsigma/dOmega) sin^4(theta/2) [mb/sr] at CM kinetic energy Ecm [MeV]."""
    a = Z1 * Z2 * E2 / (4 * Ecm)
    return a * a * 10


def rutherford(A, thetaCM):
    s = math.sin(thetaCM / 2)
    return A / s ** 4


def rutherford_sigma(A, t1, t2):
    """Integral of Rutherford dOmega over thetaCM in [t1, t2] (rad), mb."""
    return A * 4 * math.pi * (1 / math.sin(t1 / 2) ** 2 - 1 / math.sin(t2 / 2) ** 2)


def rutherford_sample(t1, t2, rnd):
    a, b = 1 / math.sin(t1 / 2) ** 2, 1 / math.sin(t2 / 2) ** 2
    u = 1 / (a - rnd * (a - b))
    return 2 * math.asin(math.sqrt(u))


# ---------------------------------------------------------------- stopping table (= ClassTargetScattering)
class RangeTable:
    """Range [mg/cm2] / energy [MeV] of an ion in a material, log-log interpolated: from a `Solaris stopping`
    table file (E, dE/dx, range, ...) or from rows of stopping.table_rows."""
    def __init__(self, path=None, rows=None):
        self.lnE, self.lnR = [], []
        if rows is None:
            rows = [line.split() for line in open(path, encoding="utf-8")
                    if line.strip() and not line.lstrip().startswith("#")]
        for v in rows:
            self.lnE.append(math.log(float(v[0])))
            self.lnR.append(math.log(float(v[2])))

    @classmethod
    def catima(cls, A, Z, compound, density, e_max):
        """Ion (A, Z) in a material from pycatima, up to e_max [MeV] total: compound [(A, Z, atoms)] (A = 0:
        natural), density [g/cm3] or None (the tables are per g/cm2: the density does not change them).
        ImportError without pycatima."""
        import pycatima as c
        import stopping
        m = c.Material([[a, z, n] for a, z, n in compound])
        if density:
            m.density(density)
        return cls(rows=stopping.table_rows(c, A, Z, m, e_max))

    @classmethod
    def silicon(cls, A, Z, e_max):
        """Ion (A, Z) in Si (the elum, the recoil telescope) from pycatima; ImportError without pycatima."""
        return cls.catima(A, Z, [(0, 14, 1)], SI_DENSITY, e_max)

    @staticmethod
    def _interp_v(xs, ys, v):
        """_interp for arrays: linear, extended past the last point along the last segment (as _interp)."""
        import numpy as np
        y = np.interp(v, xs, ys)
        hi = v > xs[-1]
        slope = (ys[-1] - ys[-2]) / (xs[-1] - xs[-2])
        return np.where(hi, ys[-1] + slope * (v - xs[-1]), y)

    def ranges(self, E):
        """range() for a numpy array (nan stays nan, E <= 0 gives 0)."""
        import numpy as np
        E = np.asarray(E, float)
        with np.errstate(invalid="ignore", divide="ignore"):
            v = np.log(np.where(E > 0, E, np.nan))
            r = np.exp(self._interp_v(self.lnE, self.lnR, v))
            low = v < self.lnE[0]
            r = np.where(low, math.exp(self.lnR[0]) * E / math.exp(self.lnE[0]), r)
        return np.where(E <= 0, 0.0, r)

    def energies(self, R):
        """energy() for a numpy array."""
        import numpy as np
        R = np.asarray(R, float)
        with np.errstate(invalid="ignore", divide="ignore"):
            v = np.log(np.where(R > 0, R, np.nan))
            e = np.exp(self._interp_v(self.lnR, self.lnE, v))
            low = v < self.lnR[0]
            e = np.where(low, math.exp(self.lnE[0]) * R / math.exp(self.lnR[0]), e)
        return np.where(R <= 0, 0.0, e)

    def after(self, E, thickness):
        """Energy left after crossing `thickness` [mg/cm2] (arrays; 0 if it stops)."""
        import numpy as np
        return self.energies(np.maximum(self.ranges(E) - thickness, 0.0))

    @staticmethod
    def _interp(xs, ys, v):
        if v <= xs[0]:
            lo = 0
        elif v >= xs[-1]:
            lo = len(xs) - 2
        else:
            a, b = 0, len(xs) - 1
            while b - a > 1:
                m = (a + b) // 2
                if xs[m] <= v:
                    a = m
                else:
                    b = m
            lo = a
        f = (v - xs[lo]) / (xs[lo + 1] - xs[lo])
        return ys[lo] + f * (ys[lo + 1] - ys[lo])

    def range(self, E):
        if E <= 0:
            return 0.0
        v = math.log(E)
        if v < self.lnE[0]:
            return math.exp(self.lnR[0]) * E / math.exp(self.lnE[0])
        return math.exp(self._interp(self.lnE, self.lnR, v))

    def energy(self, R):
        if R <= 0:
            return 0.0
        v = math.log(R)
        if v < self.lnR[0]:
            return math.exp(self.lnE[0]) * R / math.exp(self.lnR[0])
        return math.exp(self._interp(self.lnR, self.lnE, v))


# ---------------------------------------------------------------- the detector (= ClassElum.h)
class Elum:
    def __init__(self, geo, bore):
        self.g = geo           # configcheck.ElumGeo
        self.bore = bore       # config "bore_mm", compared with the orbit's distance from the axis (as HELIOS)

    def thickness_mgcm2(self):
        return self.g.thickness * 1e-4 * SI_DENSITY * 1000

    def _wall_z(self, theta, rho):
        if 2 * rho < self.bore:
            return NAN
        k = math.tan(theta) / rho
        return 2 / k * math.asin(self.bore / (2 * rho))

    def cal_hit(self, theta, phi, rho, sign, x0=0.0, y0=0.0, z_stop=NAN):
        out = {"code": UPSTREAM, "x": NAN, "y": NAN, "rho": NAN, "z": NAN, "ring": -1, "sector": -1, "cosInc": 1.0,
               "turns": NAN}
        g = self.g
        if not (theta < math.pi / 2) or not (rho > 0):
            return out
        z_end = z_stop
        zw = self._wall_z(theta, rho)
        if not math.isnan(zw) and (math.isnan(z_end) or zw < z_end):
            z_end = zw

        def X(z):
            return hx(z, theta, phi, rho, sign, x0)

        def Y(z):
            return hy(z, theta, phi, rho, sign, y0)

        if g.type != "stub":
            zb, zd = g.blocker_pos(), g.pos
            if not math.isnan(z_end) and z_end < zb:
                out["code"] = STOPPED
                return out
            rb = math.hypot(X(zb), Y(zb))
            if g.blockerInnerR <= rb <= g.blockerOuterR:
                out["code"] = BLOCKED
                return out
            if not math.isnan(z_end) and z_end < zd:
                out["code"] = STOPPED
                return out
            x, y = X(zd), Y(zd)
            r = math.hypot(x, y)
            out.update(x=x, y=y, rho=r, z=zd, cosInc=math.cos(theta), turns=math.tan(theta) * zd / rho / (2 * math.pi))
            inside = r <= g.radius if g.type == "disk" else g.innerR <= r <= g.outerR
            if not inside:
                out["code"] = MISSED
                return out
            if g.type == "S1":
                out["ring"] = min(g.rings - 1, int(math.floor((r - g.innerR) / (g.outerR - g.innerR) * g.rings)))
                ph = math.atan2(y, x)
                if ph < 0:
                    ph += 2 * math.pi
                out["sector"] = min(g.sectors - 1, int(math.floor(ph / (2 * math.pi) * g.sectors)))
            out["code"] = TOO_MANY_LOOPS if out["turns"] > g.maxLoops else HIT
            return out

        # stub: the plane x cos(phi0) + y sin(phi0) = perpDist, reached from inside
        c0, s0 = math.cos(math.radians(g.phi)), math.sin(math.radians(g.phi))
        d = g.perpDist
        if 2 * rho + math.hypot(x0, y0) < d:
            out["code"] = MISSED
            return out
        z_max, cut = g.pos + g.length, False
        if not math.isnan(z_end) and z_end < z_max:
            z_max, cut = z_end, True

        def S(z):
            return X(z) * c0 + Y(z) * s0 - d

        k = math.tan(theta) / rho
        dz = min(2.0, 0.05 / k)
        za, fa = 0.0, S(0.0)
        while za < z_max:
            zb = min(za + dz, z_max)
            fb = S(zb)
            if fa < 0 <= fb:
                lo, hi = za, zb
                for _ in range(50):
                    m = (lo + hi) / 2
                    if S(m) < 0:
                        lo = m
                    else:
                        hi = m
                zc = (lo + hi) / 2
                xc, yc = X(zc), Y(zc)
                u = -xc * s0 + yc * c0
                if zc >= g.pos and abs(u) <= g.width / 2:
                    vx, vy = dxdz(zc, theta, phi, rho, sign), dydz(zc, theta, phi, rho, sign)
                    turns = math.tan(theta) * zc / rho / (2 * math.pi)
                    out.update(code=TOO_MANY_LOOPS if turns > g.maxLoops else HIT, x=xc, y=yc, z=zc, rho=math.hypot(xc, yc),
                               cosInc=abs(vx * c0 + vy * s0) / math.sqrt(vx * vx + vy * vy + 1), turns=turns)
                    return out
            za, fa = zb, fb
        out["code"] = STOPPED if cut else MISSED
        return out

    def stub_hits(self, theta, phis, rho, sign, cos_inc=False):
        """cal_hit for the stub with the vertex on the axis, for arrays at once (numpy broadcasting of theta,
        phi, rho): (hit mask, turns). Closed form instead of steps: along the stub's normal the orbit is
        S(z) = rho [sin(b) + sin(k z - b)], b = sign (phi - phi_stub), k = tan(theta) / rho, so it crosses the
        plane S = perpDist outward at k z = b + asin(perpDist / rho - sin(b)) + 2 pi n. With cos_inc, also
        the cosine of the incidence angle on the stub (nan where no hit). For the scans; cal_hit is the
        reference (tests/elum)."""
        import numpy as np
        g = self.g
        theta, phis, rho = np.broadcast_arrays(np.asarray(theta, float), np.asarray(phis, float), np.asarray(rho, float))
        c0, s0 = math.cos(math.radians(g.phi)), math.sin(math.radians(g.phi))
        d = g.perpDist
        hit, turns = np.zeros(theta.shape, bool), np.full(theta.shape, NAN)
        with np.errstate(invalid="ignore", divide="ignore"):
            ok = (theta < math.pi / 2) & (rho > 0) & (2 * rho >= d)
            b = sign * (phis - math.radians(g.phi))
            q = d / rho - np.sin(b)
            ok &= np.abs(q) <= 1
            idx = np.flatnonzero(ok)                      # work on the candidates only, 1-D
            th, ph0, rh, bb = theta.ravel()[idx], phis.ravel()[idx], rho.ravel()[idx], b.ravel()[idx]
            k = np.tan(th) / rh
            z_max = np.full(len(idx), g.pos + g.length)
            wall = 2 * rh >= self.bore
            zw = 2 / k * np.arcsin(np.where(wall, self.bore / (2 * rh), 0))
            z_max = np.where(wall & (zw < z_max), zw, z_max)
            u0 = bb + np.arcsin(np.clip(q.ravel()[idx], -1, 1))
            u = u0 + 2 * np.pi * (np.floor(-u0 / (2 * np.pi)) + 1)     # first crossing at k z > 0
            sph, cph = np.sin(ph0), np.cos(ph0)
            hit_f, turns_f = hit.ravel(), turns.ravel()
            cos_f = np.full(hit_f.shape, NAN)
            tt = np.tan(th)
            for _ in range(int(g.maxLoops) + 2):
                z = u / k
                live = z <= z_max                         # later crossings are further: drop the rest
                if not live.any():
                    break
                idx, u, z, k, z_max, ph0, sph, cph, rh, tt = (v[live] for v in (idx, u, z, k, z_max, ph0, sph, cph, rh, tt))
                ph = u - sign * ph0
                x = rh * (np.sin(ph) + sign * sph)
                y = rh * sign * (np.cos(ph) - cph)
                good = (z >= g.pos) & (np.abs(-x * s0 + y * c0) <= g.width / 2)
                hit_f[idx[good]] = True
                turns_f[idx[good]] = u[good] / (2 * np.pi)
                vx, vy = tt[good] * np.cos(ph[good]), -sign * tt[good] * np.sin(ph[good])
                cos_f[idx[good]] = np.abs(vx * c0 + vy * s0) / np.sqrt(vx * vx + vy * vy + 1)
                keep = ~good
                idx, u, k, z_max, ph0, sph, cph, rh, tt = (v[keep] for v in (idx, u, k, z_max, ph0, sph, cph, rh, tt))
                u = u + 2 * np.pi
        hit &= ~(turns > g.maxLoops)
        if cos_inc:
            return hit, turns, np.where(hit, cos_f.reshape(hit.shape), NAN)
        return hit, turns

    def round_hits(self, theta, rho):
        """cal_hit for the disk / S1 with the vertex on the axis, for arrays of (theta, rho) at once (numpy):
        (hit mask, turns). On axis the distance from the axis is 2 rho |sin(k z / 2)|, whatever phi. For the
        scans; cal_hit is the reference (tests/elum)."""
        import numpy as np
        g = self.g
        theta, rho = np.broadcast_arrays(np.asarray(theta, float), np.asarray(rho, float))
        zb, zd = g.blocker_pos(), g.pos
        with np.errstate(invalid="ignore", divide="ignore"):
            k = np.tan(theta) / rho
            ok = (theta < math.pi / 2) & (rho > 0)
            wall = 2 * rho >= self.bore
            zw = np.where(wall, 2 / k * np.arcsin(np.where(wall, self.bore / (2 * rho), 0)), np.inf)
            rb = 2 * rho * np.abs(np.sin(k * zb / 2))
            r = 2 * rho * np.abs(np.sin(k * zd / 2))
            inside = (r <= g.radius) if g.type == "disk" else ((g.innerR <= r) & (r <= g.outerR))
            turns = k * zd / (2 * math.pi)
            hit = ok & ~(zw < zb) & ~((g.blockerInnerR <= rb) & (rb <= g.blockerOuterR)) & ~(zw < zd) & inside \
                & ~(turns > g.maxLoops)
        return hit, np.where(hit, turns, NAN)

    def deposit(self, table, E, cos_inc):
        """(energy deposited [MeV], punch-through) for kinetic energy E crossing the Si at cos_inc."""
        if not (E > 0) or not (cos_inc > 0):
            return 0.0, False
        path = self.thickness_mgcm2() / cos_inc
        R = table.range(E)
        if R <= path:
            return E, False
        return E - table.energy(R - path), True


# ---------------------------------------------------------------- elastic acceptance (SolSim Elastic tab)
def scan(K, geo, bore, sign, step=None, nphi=None):
    """Which thetaCM of an elastic channel reach the elum, without Monte Carlo: the nominal beam on axis,
    thetaCM in steps of `step` deg (default 0.005 for the disk and the S1, whose bands at each turn are as
    narrow as 0.05 deg; 0.05 for the stub), phiCM in nphi steps for the stub (default 360; the disk and the
    S1 are round: 1). K: kinematics.Kinematics of the channel. Arrays and the recoil detector are not
    included (SimTransfer stops the particle there). Returns a dict of numpy arrays over thetaCM:
    th [deg], frac (fraction of phi that hits), e (lab energy of the light particle [MeV]), thLab [deg, from +z],
    turns (to the elum, mean over the hits), path (mean 1 / cos(incidence) over the hits: the path in the Si
    in units of its thickness)."""
    import numpy as np
    if nphi is None:
        nphi = 360 if geo.type == "stub" else 1
    if step is None:
        step = 0.05 if geo.type == "stub" else 0.005
    th = np.arange(step, 180, step)
    L = K.light(0.0, th)
    thLab = 180 - L["thetaLab"]                    # kinematics.py reports 180 - the angle from +z
    E = Elum(geo, bore)
    frac, turns, path = np.zeros(len(th)), np.full(len(th), NAN), np.full(len(th), NAN)
    phis = 2 * np.pi * np.arange(nphi) / nphi
    if geo.type == "stub":
        rho = np.asarray(L["rho"], float)
        rows = np.flatnonzero((thLab < 90) & (2 * rho >= geo.perpDist))     # the others never reach the stub plane
        if len(rows):
            hit, tn, ci = E.stub_hits(np.radians(thLab[rows])[:, None], phis[None, :], rho[rows][:, None], sign,
                                      cos_inc=True)
            n = hit.sum(axis=1)
            frac[rows] = n / nphi
            with np.errstate(invalid="ignore", divide="ignore"):
                turns[rows] = np.where(n > 0, np.where(hit, tn, 0).sum(axis=1) / np.maximum(n, 1), NAN)
                path[rows] = np.where(n > 0, np.where(hit, 1 / ci, 0).sum(axis=1) / np.maximum(n, 1), NAN)
    else:
        hit, turns = E.round_hits(np.radians(thLab), np.asarray(L["rho"], float))
        frac = hit.astype(float)
        path = np.where(hit, 1 / np.cos(np.radians(thLab)), NAN)
    return {"th": th, "frac": frac, "e": np.asarray(L["e"], dtype=float), "thLab": thLab, "turns": turns,
            "path": path}


def deposits(table, thickness_mgcm2, e, path):
    """Energy deposited in the Si [MeV] for arrays of lab energies e and path factors (scan()["path"]); nan
    where path is nan. A particle that stops deposits all of e."""
    import numpy as np
    out = np.full(len(e), NAN)
    for i, (E, f) in enumerate(zip(e, path)):
        if f == f and E > 0:
            L = thickness_mgcm2 * f
            R = table.range(E)
            out[i] = E if R <= L else E - table.energy(R - L)
    return out


def seen(K, s, Z1, Z2):
    """The cross-section the elum sees from a scan(): sum over thetaCM of Rutherford x fraction x dOmega [mb];
    the thetaCM window [deg] that hits (nan if none), its contiguous bands [(lo, hi)], and the light particle's
    lab energy range there."""
    import numpy as np
    th, frac = s["th"], s["frac"]
    hit = frac > 0
    if not hit.any():
        return {"sigma": 0.0, "th": (NAN, NAN), "e": (NAN, NAN), "bands": []}
    # contiguous thetaCM bands that hit (the disk / S1 on axis: one per turn at which the orbit comes back)
    idx = np.flatnonzero(hit)
    dth = th[1] - th[0] if len(th) > 1 else 1.0
    cuts = np.flatnonzero(np.diff(idx) * dth > 0.5 + 1e-9)     # gaps up to 0.5 deg (phi sampling) do not split
    starts, ends = np.r_[idx[0], idx[cuts + 1]], np.r_[idx[cuts], idx[-1]]
    bands = [(float(th[a]), float(th[b])) for a, b in zip(starts, ends)]
    Ecm = K.Etot - K.mA - K.ma
    A = rutherford_a(Z1, Z2, Ecm)
    step = math.radians(th[1] - th[0]) if len(th) > 1 else 0.0
    r = np.radians(th)
    sig = float(np.sum(A / np.sin(r / 2) ** 4 * frac * 2 * math.pi * np.sin(r)) * step)
    return {"sigma": sig, "th": (float(th[hit].min()), float(th[hit].max())),
            "e": (float(s["e"][hit].min()), float(s["e"][hit].max())), "A": A, "Ecm": Ecm, "bands": bands}
