"""Run the simulation and the DWBA chain from Python (`solaris sim`, `solaris dwba`; later the GUI).

    import simrun
    simrun.run_sim("working/config.jsonc", dwba="DWBA.root", events=100000)
    simrun.run_dwba("working/DWBA", angles=(0, 180, 1))

The C++ programs do the physics (SimTransfer, SimChecker.C, InFileCreator, ptolemy, ExtractXSec); this
module checks the input first, builds what is out of date (make), and runs everything from the folder of
the input file, so relative paths in the config (e.g. "../SRIM/...") mean what they always meant.
Standard library only.
"""
import os
import platform
import shlex
import subprocess
from pathlib import Path

import configcheck
import configedit
import jsonc

_HERE = Path(__file__).resolve().parent


class RunError(RuntimeError):
    pass


def _say(msg):
    print(msg, flush=True)    # flush, so it appears before the output of the program it announces


def repo_root():
    ana = os.environ.get("SOLARISANADIR")
    return Path(ana) if ana else _HERE.parent


def _env():
    env = dict(os.environ)
    env["SOLARISANADIR"] = str(repo_root())      # the C++ programs find mass20.txt through it
    return env


def build(*targets, echo=_say):
    """make the given programs in cleopatra/ (a no-op when they are up to date)."""
    cmd = ["make", "-s", "-C", str(repo_root() / "cleopatra")] + list(targets)
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        raise RunError("build failed: " + " ".join(cmd) + "\n" + (p.stderr or p.stdout)[-2000:])


def _run(cmd, cwd, echo=_say, **kw):
    echo("$ " + " ".join(shlex.quote(str(c)) for c in cmd) + (f"   (in {cwd})" if cwd else ""))
    p = subprocess.run([str(c) for c in cmd], cwd=cwd, env=_env(), **kw)
    if p.returncode != 0:
        raise RunError(f"{Path(str(cmd[0])).name} exited with status {p.returncode}")
    return p


# ------------------------------------------------------------------ simulation
def run_sim(config, dwba=None, events=None, seed=None, out="transfer.root", plot=True, checker=None, echo=_say):
    """Check config.jsonc, run SimTransfer, then (plot=True) SimChecker in ROOT.

    dwba    : DWBA.root for the thetaCM distributions (relative to the config's folder), or None (isotropic)
    events  : override "simulation.events" for this run (the config file itself is not changed; the
              transfer.root records the value used)
    seed    : override "simulation.seed"
    checker : simChecker.jsonc (default: next to the config)
    """
    config = Path(config).resolve()
    cfg = configcheck.load_file(config)                         # clear errors before anything runs
    workdir = config.parent

    run_config, tmp = config, None
    if events is not None:
        if events < 1:
            raise RunError("--events must be >= 1")
        text = configedit.set_value(config.read_text(encoding="utf-8"), str(config), ["simulation", "events"], str(events))
        tmp = workdir / f".{config.stem}.solaris-sim.jsonc"
        tmp.write_text(text, encoding="utf-8")
        run_config = tmp

    dwba_path = ""
    if dwba:
        d = Path(dwba)
        d = d if d.is_absolute() else workdir / d
        if not d.is_file():
            raise RunError(f"DWBA file not found: {d} (make it with `solaris dwba`)")
        dwba_path = str(d)
    elif any(r.enabled and r.weight == "DWBA" for r in cfg.reactions):
        raise RunError('a reaction has "weight": "DWBA", so the simulation needs --dwba')

    out = Path(out)
    out = out if out.is_absolute() else workdir / out

    try:
        build("SimTransfer", echo=echo)
        cmd = [repo_root() / "cleopatra" / "SimTransfer", run_config.name, dwba_path, out, "0"]
        if seed is not None:
            cmd.append(str(seed))
        _run(cmd, workdir, echo)
    finally:
        if tmp is not None and tmp.exists():
            tmp.unlink()

    if plot:
        chk = Path(checker) if checker else workdir / "simChecker.jsonc"
        chk = chk if chk.is_absolute() else workdir / chk
        if not chk.is_file():
            raise RunError(f"plot settings not found: {chk}")
        macro = repo_root() / "cleopatra" / "SimChecker.C"
        _run(["root", "-l", f'{macro}+("{out}", "{chk}")'], workdir, echo)
    return out


# ------------------------------------------------------------------ DWBA
EXTRACT = {"ratio": 1, "xsec": 2, "rutherford": 3}   # ExtractXSec's flag (as SimHelper's "Xsec." / "Ratio to Ruth." / "Rutherford")


def run_dwba(dwba_file, angles=(0.0, 180.0, 1.0), extract="xsec", plot=False, echo=_say):
    """InFileCreator -> ptolemy -> ExtractXSec (-> PlotTGraphTObjArray) on a DWBA input file.

    Writes <file>.in, <file>.out, <file>.Xsec.txt and <file>.root next to the input. The angle range
    defaults to 0-180 deg, because the simulation samples thetaCM from the whole distribution.
    """
    src = Path(dwba_file).resolve()
    if not src.is_file():
        raise RunError(f"DWBA input not found: {src}")
    if extract not in EXTRACT:
        raise RunError(f"--extract must be one of {', '.join(EXTRACT)}")
    amin, amax, astep = angles
    if not (0 <= amin < amax <= 180 and astep > 0):
        raise RunError("--angles: need 0 <= min < max <= 180 and step > 0")
    workdir = src.parent
    cleo = repo_root() / "cleopatra"
    build("InFileCreator", "ExtractXSec", "PlotTGraphTObjArray", echo=echo)

    infile, outfile = src.with_name(src.name + ".in"), src.with_name(src.name + ".out")
    _run([cleo / "InFileCreator", src.name, amin, amax, astep], workdir, echo)
    if not infile.is_file():
        raise RunError(f"InFileCreator did not write {infile.name}")

    ptolemy = cleo / ("ptolemy_mac" if platform.system() == "Darwin" else "ptolemy")
    echo(f"$ {ptolemy} < {infile.name} > {outfile.name}   (in {workdir})")
    with open(infile) as fin, open(outfile, "w") as fout:
        p = subprocess.run([str(ptolemy)], stdin=fin, stdout=fout, cwd=workdir, env=_env())
    if p.returncode != 0 or "TOTAL PTOLEMY CPU TIME" not in outfile.read_text(errors="replace"):
        raise RunError(f"ptolemy failed (status {p.returncode}); see {outfile}")

    _run([cleo / "ExtractXSec", outfile.name, EXTRACT[extract]], workdir, echo)
    root_file = src.with_name(src.name + ".root")
    if not root_file.is_file():
        raise RunError(f"ExtractXSec did not write {root_file.name}")

    if plot:
        _run([cleo / "PlotTGraphTObjArray", root_file.name], workdir, echo)
    return root_file
