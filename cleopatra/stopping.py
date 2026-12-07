"""Stopping tables for the target, from pycatima (CATIMA, GSI): `Solaris stopping`.

    import stopping
    written = stopping.make_tables("working/config.jsonc")

One table per ion that crosses the target: the beam, and the light and heavy particle of every enabled
reaction (and of the elum's elastic channels). With the elum enabled, also one table per light particle in
the elum's Si: stopping/<ion>_in_Si.txt (the energy it deposits there). The file name follows from the ion and the target material ("target.compound"), the same rule
as ClassConfig.h: <config folder>/stopping/<ion>_in_<material>.txt, e.g. stopping/32Si_in_12C_d2.txt.
cleopatra/ClassTargetScattering.h reads them.

Table: '#' header lines (where it came from), then one row per kinetic energy, log-spaced:
    E[MeV]  dE/dx[MeV/(mg/cm2)]  range[mg/cm2]  ang_power[rad^2/(mg/cm2)]  E_strag[MeV^2/(mg/cm2)]
  E          total kinetic energy of the ion
  dE/dx      electronic + nuclear stopping power
  range      CSDA range (CATIMA)
  ang_power  angular scattering power: the projected (one-plane) angular variance grows by this
             much per mg/cm2 traversed (CATIMA angular_scattering_power)
  E_strag    energy-straggling variance per mg/cm2 (CATIMA sigma_E over a thin slab)

pycatima is a run-time requirement of this command only (requirements.txt); the import is inside.
"""
import datetime
import math
from pathlib import Path

import configcheck
import nucdata

E_MIN_U = 0.01          # MeV/u: CATIMA's range is measured from ~0.001 MeV/u; below 10 keV/u ions stop in nm
N_POINTS = 400
ELUM_SI_DENSITY = 2.329  # g/cm3, = ClassElum.h SiDensity


class StoppingError(RuntimeError):
    pass


def _catima():
    try:
        import pycatima
    except ImportError:
        raise StoppingError("pycatima is not installed. Run ./initialSetup (it installs requirements.txt into .venv)") from None
    return pycatima


def ions(cfg, mt):
    """[(name, A, Z, table path relative to the config folder)] for every ion that crosses the target."""
    out = [(mt.name(cfg.beamA, cfg.beamZ), cfg.beamA, cfg.beamZ, cfg.beam_table)]
    for R in list(cfg.reactions) + list(getattr(cfg, "elastic", [])):
        if not R.enabled:
            continue
        out.append((mt.name(R.lightA, R.lightZ), R.lightA, R.lightZ, R.light_table))
        out.append((mt.name(R.heavyA, R.heavyZ), R.heavyA, R.heavyZ, R.heavy_table))
    seen, unique = set(), []
    for x in out:
        if x[3] not in seen:
            seen.add(x[3])
            unique.append(x)
    return unique


def elum_ions(cfg, mt):
    """[(name, A, Z, table path)] of the light particles that can reach the elum (its Si), when it is enabled:
    the light particle of every enabled reaction and of every elastic channel."""
    if not cfg.elum.enabled:
        return []
    out, seen = [], set()
    for R in list(cfg.reactions) + list(cfg.elastic):
        if R.enabled and (R.lightA, R.lightZ) not in seen:
            seen.add((R.lightA, R.lightZ))
            name = mt.name(R.lightA, R.lightZ)
            out.append((name, R.lightA, R.lightZ, cfg.elum_table(name)))
    return out


def elum_table_status(config, cfg=None):
    """[(ion, path as written, absolute path, exists)] for the elum's Si tables (empty when it is disabled)."""
    config = Path(config).resolve()
    cfg = cfg or configcheck.load_file(config)
    return [(name, rel, config.parent / rel, (config.parent / rel).is_file()) for name, A, Z, rel in elum_ions(cfg, nucdata.MassTable())]


def table_status(config, cfg=None):
    """[(ion, path as written, absolute path, exists)] for every table the config needs."""
    config = Path(config).resolve()
    cfg = cfg or configcheck.load_file(config)
    return [(name, rel, config.parent / rel, (config.parent / rel).is_file()) for name, A, Z, rel in ions(cfg, nucdata.MassTable())]


def table_rows(c, A, Z, material, e_max_total):
    """Rows (E, dE/dx, range, ang_power, E_strag) for ion (A, Z) in a pycatima Material, E in total MeV."""
    p = c.Projectile(A, Z)
    e_max_u = max(e_max_total / A, 2 * E_MIN_U)
    rows = []
    for i in range(N_POINTS):
        Tu = E_MIN_U * (e_max_u / E_MIN_U) ** (i / (N_POINTS - 1))
        p.T(Tu)
        dedx = c.dedx(p, material)                       # MeV/(g/cm2), total energy
        rng = c.range(p, material)                       # g/cm2
        asp = c.angular_scattering_power(p, material)    # rad^2/(g/cm2)
        slab = min(1e-5, 0.01 * rng)                     # thin slab for the straggling rate, g/cm2
        material.thickness(slab)
        r = c.calculate(p, material)
        e_strag = (r.sigma_E * A) ** 2 / (slab * 1000)    # sigma_E is MeV/u
        rows.append((Tu * A, dedx / 1000, rng * 1000, asp / 1000, e_strag))
    for k in range(1, len(rows)):
        if not rows[k][2] > rows[k - 1][2]:
            raise StoppingError(f"A={A} Z={Z}: CATIMA range not increasing at {rows[k][0]:.4g} MeV")
    return rows


def make_tables(config, force=False, echo=print):
    """Write the stopping tables needed by config.jsonc; existing ones are kept unless force."""
    config = Path(config).resolve()
    cfg = configcheck.load_file(config)
    if cfg.stopping_source == "tables":
        echo('  this config uses your own tables ("stopping": "tables"); nothing to compute:')
        for name, rel, full, ok in table_status(config, cfg):
            echo(f"  {'ok     ' if ok else 'MISSING'} {name:6s} {rel}")
        return []
    c = _catima()
    mt = nucdata.MassTable()
    folder = config.parent

    material = c.Material([[A, Z, n] for (name, A, Z, n) in cfg.material])
    material.density(cfg.density_gcm3)
    beam_total = cfg.beam_E_MeVu * cfg.beamA
    e_max_total = 1.5 * beam_total + 50          # covers the beam and any reaction product with margin

    si = c.Material([[0, 14, 1]])                 # natural Si: the elum
    si.density(ELUM_SI_DENSITY)
    jobs = [(name, A, Z, rel, material, cfg.material_name,
             " + ".join(f"{n:g} x {nm} (A={a}, Z={z})" for nm, a, z, n in cfg.material), cfg.density_gcm3)
            for name, A, Z, rel in ions(cfg, mt)]
    jobs += [(name, A, Z, rel, si, "Si", "natural Si (Z=14), the elum", ELUM_SI_DENSITY)
             for name, A, Z, rel in elum_ions(cfg, mt)]

    written = []
    for name, A, Z, rel, mat, mat_name, comp, density in jobs:
        path = folder / rel
        if path.exists() and not force:
            echo(f"  kept    {rel}")
            continue
        rows = table_rows(c, A, Z, mat, e_max_total)
        path.parent.mkdir(parents=True, exist_ok=True)
        version = getattr(c, "__version__", None) or (c.catima_info() if callable(getattr(c, "catima_info", None)) else "?")
        lines = [
            f"# SOLARIS stopping table: {name} (A={A}, Z={Z}) in {mat_name}",
            f"# material: {comp}, density {density:g} g/cm3",
            f"# generated {datetime.date.today().isoformat()} by `Solaris stopping` from {config.name} with pycatima "
            f"({str(version).strip()})",
            "# columns: E[MeV]  dE/dx[MeV/(mg/cm2)]  range[mg/cm2]  ang_power[rad^2/(mg/cm2)]  E_strag[MeV^2/(mg/cm2)]",
        ]
        lines += [f"{e:.6e} {s:.6e} {r:.6e} {a:.6e} {v:.6e}" for e, s, r, a, v in rows]
        tmp = path.with_suffix(".tmp")
        tmp.write_text("\n".join(lines) + "\n", encoding="utf-8")
        tmp.replace(path)
        echo(f"  written {rel}   ({len(rows)} energies, {rows[0][0]:.3g} - {rows[-1][0]:.4g} MeV)")
        written.append(path)
    return written
