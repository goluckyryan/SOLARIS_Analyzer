"""The heavy recoil in the recoil detector's Si dE-E telescope (greatPlan.md S9), for SolSim's Recoil tab.

    import configcheck, kinematics, recoil
    cfg = configcheck.load_file("working/config.jsonc")
    T = recoil.Tables(cfg)                               # pycatima range tables, cached
    b = recoil.band(cfg, R, 0.0, T)                      # one level of one reaction: dict of numpy arrays

No Monte Carlo: the nominal beam on the axis, thetaCM in steps. The heavy recoil (fully stripped, as in
SimTransfer) hits the recoil detector when its distance from the axis at the detector, 2 rho |sin(pi z / z0)|,
is between innerR_mm and outerR_mm (= HELIOS::CalRecoilHit). In a solenoid the angle to the axis stays the
lab angle, so each layer is crossed with a path thickness / cos(thetaLab). Optionally the energy lost from
the middle of the target out (half its thickness, same path factor).
"""
import math

import numpy as np

import elum
import kinematics

SI = elum.SI_DENSITY
STOP_TARGET, MISS, STOP_DE, STOP_E, PUNCH = -2, 0, 2, 1, 3
CODE_MSG = {MISS: "misses the recoil detector", STOP_TARGET: "stops in the target", STOP_DE: "stops in the ΔE layer",
            STOP_E: "stops in the E layer (ΔE and E measured)", PUNCH: "punches through the E layer"}


def um_to_mgcm2(um, density=SI):
    return um * 1e-4 * density * 1000


class Tables:
    """pycatima range tables of the ions in Si and in the target material, built once per (A, Z) and
    rebuilt when a higher energy is needed. ImportError (from the first table) without pycatima."""
    def __init__(self, cfg):
        self.cfg = cfg
        self._si, self._tg = {}, {}

    def _get(self, cache, A, Z, e_max, compound, density):
        T = cache.get((A, Z))
        if T is None or T.lnE[-1] < math.log(e_max):
            T = elum.RangeTable.catima(A, Z, compound, density, max(1.5 * e_max, 1.0))
            cache[(A, Z)] = T
        return T

    def si(self, A, Z, e_max):
        return self._get(self._si, A, Z, e_max, [(0, 14, 1)], SI)

    def target(self, A, Z, e_max):
        c = self.cfg
        return self._get(self._tg, A, Z, e_max, [(a, z, n) for (name, a, z, n) in c.material], c.density_gcm3)


def telescope(T, e, cos_inc, dE_um, E_um):
    """(dE, E deposits [MeV], code) of ions of energy e [MeV] entering the Si telescope at cos_inc
    (numpy arrays): code STOP_DE, STOP_E or PUNCH; nan / MISS where e is nan."""
    e = np.asarray(e, float)
    f = 1 / np.asarray(cos_inc, float)
    e1 = T.after(e, um_to_mgcm2(dE_um) * f)
    e2 = T.after(e1, um_to_mgcm2(E_um) * f)
    dE, Er = e - e1, e1 - e2
    code = np.where(e1 <= 0, STOP_DE, np.where(e2 > 0, PUNCH, STOP_E))
    code = np.where(np.isfinite(e), code, MISS)
    return dE, Er, code


def band(cfg, R, Ex, tables, dE_um=None, E_um=None, target_loss=True, step=0.05):
    """The heavy recoil of reaction R at excitation Ex [MeV] over thetaCM (step deg): dict of arrays
    th [deg], thLab [deg, from +z], r (distance from the axis at the recoil detector [mm], nan if the
    helix does not reach it), hit (between innerR and outerR), e0 (at the vertex), e (entering the
    telescope), dE, E [MeV] (nan where not hit), code (per CODE_MSG)."""
    dE_um = cfg.recoil_dE_um if dE_um is None else dE_um
    E_um = cfg.recoil_E_um if E_um is None else E_um
    K = kinematics.Kinematics(cfg, R)
    th = np.arange(step, 180, step)
    H = K.heavy(Ex, th)
    z = cfg.recoil_pos
    rho, z0, thLab = (np.asarray(H[k], float) for k in ("rho", "z0", "thetaLab"))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.where(z * z0 > 0, 2 * rho * np.abs(np.sin(math.pi * z / z0)), np.nan)
    hit = np.isfinite(r) & (r >= cfg.recoil_innerR) & (r <= cfg.recoil_outerR)
    e0 = np.asarray(H["e"], float)
    cos_inc = np.abs(np.cos(np.radians(thLab)))
    e = np.where(hit, e0, np.nan)
    code = np.full(len(th), MISS)
    A, Z = R.heavyA, R.heavyZ
    if hit.any():
        if target_loss and cfg.thickness_cm > 0:
            Tt = tables.target(A, Z, float(np.nanmax(e)))
            half = cfg.density_gcm3 * cfg.thickness_cm * 1000 / 2           # mg/cm2
            e = np.where(hit, Tt.after(e, half / np.where(hit, cos_inc, 1)), np.nan)
            stop_t = hit & (e <= 0)
            e = np.where(stop_t, np.nan, e)
        else:
            stop_t = np.zeros(len(th), bool)
        Ts = tables.si(A, Z, float(np.nanmax(np.where(hit, e0, np.nan))))
        dE, Er, c2 = telescope(Ts, e, np.where(hit, cos_inc, 1), dE_um, E_um)
        code = np.where(stop_t, STOP_TARGET, c2)
    else:
        dE = Er = np.full(len(th), np.nan)
    return {"th": th, "thLab": thLab, "r": r, "hit": hit, "e0": e0, "e": e, "dE": dE, "E": Er, "code": code}
