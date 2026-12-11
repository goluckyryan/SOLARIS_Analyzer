"""HELIOS / SOLARIS kinematics without Monte Carlo: e-z, thetaCM-z and r-z curves (greatPlan.md S5).

    import configcheck, kinematics
    cfg = configcheck.load_file("working/config.jsonc")
    kin = kinematics.Kinematics(cfg, cfg.reactions[0])
    z, e = kin.ez_curve(Ex=0.0, a=11.5)          # light particle, first-loop hit at distance a from the axis
    z, e = kin.thetacm_line(20.0)                 # all states seen at thetaCM = 20 deg (on-axis limit)

The physics of HELIOSmatics (the former WebSimHelper/heliosmatics.js, removed; see git history) and of SimTransfer's EZCurve / EZ_thetaCM, in Python:
  - two-body kinematics in the CM frame of beam + target (target at rest);
  - the light particle b and the heavy recoil B move on helices in the field B along z;
  - a first-loop hit at distance a from the axis is short of a full turn by 2 asin(a / 2 rho):
        z = z0 (1 - asin(a / (2 rho)) / pi)
Masses: nucdata.MassTable (the same numbers as ClassIsotope.h). Energies in MeV, lengths in mm,
angles in degrees in the public functions. Needs numpy.
Checked against SimTransfer's EZCurve and EZ_thetaCM, and against heliosmatics.js values: tests/kinematics.
"""
import math

import numpy as np

import nucdata

__all__ = ["Kinematics", "C_MM_NS"]

C_MM_NS = 299.792458        # speed of light [mm/ns], as cleopatra/constant.h


class Kinematics:
    """Kinematics of one reaction of a config (configcheck.Config + one of its reactions)."""

    def __init__(self, cfg, reaction, mass_table=None):
        mt = mass_table or nucdata.MassTable()
        self.cfg, self.reaction = cfg, reaction
        self.B = abs(cfg.B_T)
        self.zb, self.zB = reaction.lightZ, reaction.heavyZ
        self.beamA = reaction.beamA                # each channel has its own beam (configcheck)
        self.mA = mt.mass(reaction.beamA, reaction.beamZ) + reaction.beam_Ex_MeV
        tA, tZ = getattr(reaction, "targetA", 0) or cfg.targetA, getattr(reaction, "targetZ", 0) or cfg.targetZ
        self.ma = mt.mass(tA, tZ)                  # an elum elastic channel has its own target nucleus
        self.mb = mt.mass(reaction.lightA, reaction.lightZ)
        self.mB0 = mt.mass(reaction.heavyA, reaction.heavyZ)
        self.name = reaction.name
        self.set_beam_energy(cfg.beam_E_MeVu)

    def set_beam_energy(self, E_MeVu):
        self.KEA = E_MeVu
        KE = E_MeVu * self.beamA
        pA = math.sqrt((self.mA + KE) ** 2 - self.mA ** 2)
        self.Etot = math.sqrt((self.mA + self.ma) ** 2 + 2 * self.ma * KE)     # sqrt(s)
        self.beta = pA / (self.mA + self.ma + KE)
        self.gamma = 1 / math.sqrt(1 - self.beta ** 2)
        self.slope = C_MM_NS * self.zb * self.B / (2 * math.pi) * self.beta / 1000   # e-z slope [MeV/mm]
        self.alpha = self.slope / self.beta
        self.alphaB = C_MM_NS * self.zB * self.B / (2 * math.pi) / 1000
        self.Q = self.mA + self.ma - self.mb - self.mB0

    # ---------------------------------------------------------------- CM quantities
    def k_cm(self, Ex):
        """CM momentum of b and B [MeV/c] for heavy-recoil excitation Ex; NaN above the kinematic limit."""
        s = self.Etot ** 2
        mB = self.mB0 + Ex
        x = (s - (self.mb + mB) ** 2) * (s - (mB - self.mb) ** 2)
        return math.sqrt(x) / (2 * self.Etot) if x >= 0 and s >= (self.mb + mB) ** 2 else float("nan")

    def max_Ex(self):
        return self.Etot - self.mb - self.mB0

    def light(self, Ex, thetaCM_deg):
        """Light particle for CM angle thetaCM (Cleopatra's convention). Returns a dict of arrays:
        e (lab kinetic energy), z0 (z after one full turn, signed), rho (orbit radius), thetaLab [deg],
        t0 (cyclotron period [ns])."""
        th = np.radians(np.asarray(thetaCM_deg, dtype=float))
        k = self.k_cm(Ex)
        q = math.sqrt(self.mb ** 2 + k ** 2)
        e = self.gamma * q - self.gamma * self.beta * k * np.cos(th) - self.mb
        z0 = (self.gamma * self.beta * q - self.gamma * k * np.cos(th)) / self.alpha
        rho = k * np.sin(th) / (C_MM_NS * self.zb * self.B) * 1000
        thetaLab = 180 - np.degrees(np.arctan2(k * np.sin(th), self.gamma * (self.beta * q - k * np.cos(th))))
        t0 = (self.mb + e) / self.alpha / C_MM_NS
        return {"e": e, "z0": z0, "rho": rho, "thetaLab": thetaLab, "t0": t0}

    def heavy(self, Ex, thetaCM_deg):
        """Heavy recoil for the same event: e, z0, rho, thetaLab [deg]."""
        th = np.radians(np.asarray(thetaCM_deg, dtype=float))
        k = self.k_cm(Ex)
        mB = self.mB0 + Ex
        q = math.sqrt(mB ** 2 + k ** 2)
        e = self.gamma * q + self.gamma * self.beta * k * np.cos(th) - mB
        z0 = (self.gamma * self.beta * q + self.gamma * k * np.cos(th)) / self.alphaB
        rho = k * np.sin(th) / (C_MM_NS * self.zB * self.B) * 1000
        thetaLab = np.degrees(np.arctan2(k * np.sin(th), self.gamma * (self.beta * q + k * np.cos(th))))
        return {"e": e, "z0": z0, "rho": rho, "thetaLab": thetaLab}

    # ---------------------------------------------------------------- curves
    def z_hit(self, Ex, thetaCM_deg, a):
        """First-loop hit position of the light particle on a detector at distance a; NaN if 2 rho < a."""
        L = self.light(Ex, thetaCM_deg)
        with np.errstate(invalid="ignore", divide="ignore"):
            u = a / (2 * L["rho"])
            z = L["z0"] * (1 - np.arcsin(np.where(u <= 1, u, np.nan)) / math.pi)
        return z

    def ez_curve(self, Ex, a, n=400):
        """(z, e) of the light particle for one level, thetaCM from 0 to 180 deg (log-spaced near 0
        like SimTransfer's EZCurve), detector at distance a. Points the orbit cannot reach are dropped."""
        j = np.arange(n)
        th = 180 / math.log(n) * (math.log(n) - np.log(n - j))
        th = th[th > 0]
        z = self.z_hit(Ex, th, a)
        e = self.light(Ex, th)["e"]
        ok = np.isfinite(z) & np.isfinite(e)
        return z[ok], e[ok]

    def thetacm_line(self, thetaCM_deg, z):
        """e(z) where every state is seen at the same thetaCM, in the on-axis limit (a = 0), as
        heliosmatics.js; z is an array [mm]. Points on the wrong side of the target come out NaN."""
        z = np.asarray(z, dtype=float)
        cs, ss = math.cos(math.radians(thetaCM_deg)), math.sin(math.radians(thetaCM_deg))
        g2 = (self.gamma * ss) ** 2
        a1 = self.mb ** 2 * (1 - g2)
        with np.errstate(invalid="ignore"):
            e = (cs * np.sqrt(self.alpha ** 2 * z ** 2 + a1) - g2 * self.slope * z) / (1 - g2) - self.mb
        return e

    def bore_line(self, z):
        """Largest light-particle energy at z that stays inside the bore (orbit diameter = bore)."""
        z = np.asarray(z, dtype=float)
        return np.sqrt((z ** 2 + (math.pi * self.cfg.bore_mm) ** 2) * self.alpha ** 2 + self.mb ** 2) - self.mb

    def rz_light(self, Ex, thetaCM_deg, z):
        """Distance from the axis of the light particle along z (one helix, from the target)."""
        L = self.light(Ex, thetaCM_deg)
        z = np.asarray(z, dtype=float)
        r = 2 * float(L["rho"]) * np.abs(np.sin(math.pi * z / float(L["z0"])))
        return np.where(z * float(L["z0"]) > 0, r, np.nan)

    def rz_heavy(self, Ex, thetaCM_deg, z):
        """Distance from the axis of the heavy recoil along z."""
        H = self.heavy(Ex, thetaCM_deg)
        z = np.asarray(z, dtype=float)
        r = 2 * float(H["rho"]) * np.abs(np.sin(math.pi * z / float(H["z0"])))
        return np.where(z * float(H["z0"]) > 0, r, np.nan)

    def thetacm_range(self, Ex, a, z1, z2, step=0.01, th_min=0.0):
        """(min, max) thetaCM [deg] (>= th_min) whose first-loop hit lies in [z1, z2]; (nan, nan) if none."""
        th = np.arange(max(step, th_min), 180, step)
        z = self.z_hit(Ex, th, a)
        lo, hi = min(z1, z2), max(z1, z2)
        m = np.isfinite(z) & (z >= lo) & (z <= hi)
        if not m.any():
            return float("nan"), float("nan")
        return float(th[m].min()), float(th[m].max())


def detector_spans(array):
    """[(z_start, z_end)] of each detector position of a configcheck array, as ClassDetGeo.h:
    upstream (firstPos < 0) detectors span [firstPos - pos - L, firstPos - pos], downstream
    [firstPos + pos, firstPos + pos + L]."""
    L = array.length
    if array.firstPos < 0:
        return [(array.firstPos - p - L, array.firstPos - p) for p in array.pos]
    return [(array.firstPos + p, array.firstPos + p + L) for p in array.pos]


def detector_thetacm(K, Ex, array, x_gate=95.0, th_min=10.0, step=0.01):
    """The heliosmatics thetaCM calculator: for each detector of the array, the span trimmed to the central
    x_gate % of its length, and the thetaCM range [deg] (>= th_min) that hits it. Rows of
    (z1, z2, z1 gated, z2 gated, th1, th2, th_avg, dth, sin(th_avg) dth [rad]); thetas nan when not reached."""
    out = []
    cut = array.length * (100.0 - x_gate) / 200.0
    for z1, z2 in detector_spans(array):
        g1, g2 = z1 + cut, z2 - cut
        t1, t2 = K.thetacm_range(Ex, array.perp, g1, g2, step=step, th_min=th_min)
        avg, d = (t1 + t2) / 2, abs(t2 - t1)
        out.append((z1, z2, g1, g2, t1, t2, avg, d, math.sin(math.radians(avg)) * math.radians(d)))
    return out


def reaching_arrays(cfg, reaction):
    """Enabled arrays this reaction is tracked against (its "side")."""
    out = []
    for A in cfg.arrays:
        if not A.enabled:
            continue
        if reaction.side == "both" or (reaction.side == "upstream" and A.firstPos < 0) \
                or (reaction.side == "downstream" and A.firstPos > 0):
            out.append(A)
    return out
