"""Run the simulation and the DWBA chain from Python (`Solaris sim`, `Solaris dwba`; later the GUI).

    import simrun
    simrun.run_sim("working/config.jsonc", dwba="DWBA.root", events=100000)
    simrun.run_dwba("working/DWBA", angles=(0, 180, 1))

The C++ programs do the physics (SimTransfer, InFileCreator, ptolemy, ExtractXSec); this
module checks the input first, builds what is out of date (make), and runs everything from the folder of
the input file, so relative paths in the config (e.g. "../SRIM/...") mean what they always meant.
Standard library only.
"""
import os
import platform
import shlex
import subprocess
import time
from pathlib import Path

import configcheck
import configedit
import fileio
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
def dwba_match(cfg, dwba_root):
    """dwbainput.Match of config.jsonc against a DWBA.root, or None when it cannot be read here. The
    channels come from the .root (needs uproot), else from its DWBA input next to it (DWBA.root <- DWBA)."""
    import dwbainput
    import nucdata
    mt = nucdata.MassTable()
    d = Path(dwba_root)
    try:
        chans = dwbainput.channels_from_root(d, mt)
    except ImportError:
        src = d.with_suffix("") if d.suffix == ".root" else None
        if not (src and src.is_file()):
            return None
        chans = dwbainput.channels_from_text(src.read_text(errors="replace"), mt)
    return dwbainput.match(cfg, chans)


def run_sim(config, dwba=None, events=None, seed=None, out="transfer.root", echo=_say, sync_config=False):
    """Check config.jsonc and run SimTransfer (the result is drawn in SolSim's Sim Result tab).

    dwba    : DWBA.root for the thetaCM distributions (relative to the config's folder), or None (isotropic);
              a .txt table is converted first with ExtractXSecFromText (see xsec_from_text)
    events  : override "simulation.events" for this run (the config file itself is not changed; the
              transfer.root records the value used)
    seed    : override "simulation.seed"
    sync_config: add the DWBA states that config.jsonc lacks (and reactions only in DWBA) to the config
              before the run ("Update config.jsonc" of SolSim's Simulate dialog)
    The config's levels decide what is simulated (greatPlan.md S6b): the match with the DWBA file is
    printed first; a level with several DWBA channels, or a reaction without channels while others have,
    is refused here (SimTransfer would refuse it too).
    """
    config = Path(config).resolve()
    cfg = configcheck.load_file(config)                         # clear errors before anything runs
    workdir = config.parent
    dwba_root = None
    if dwba:
        d = Path(dwba)
        d = d if d.is_absolute() else workdir / d
        if not d.is_file():
            raise RunError(f"DWBA file not found: {d} (make it with `Solaris dwba`)")
        if d.suffix.lower() == ".txt":
            d = xsec_from_text(d, echo=echo)
        dwba_root = d
        m = dwba_match(cfg, d)
        if m is not None:
            import dwbainput
            if not m.usable:
                echo(f"DWBA: {d.name} has no transfer channel for any enabled reaction: DWBA not applied "
                     '(isotropic, "weight" numbers)')
            else:
                echo(f"config.jsonc levels <-> {d.name} channels:\n" + dwbainput.format_match(m))
                if not m.applies:
                    echo(f"DWBA: no config level matches a channel of {d.name} within {dwbainput.TOL * 1000:.1f} keV: "
                         'DWBA not applied (isotropic, "weight" numbers); fix the Ex mismatches to use it')
                for line in dwbainput.yield_rule(m, cfg):
                    echo("  " + line)
                if sync_config:
                    choices = {i: dwbainput.default_choice(r) for i, r in enumerate(m.rows)}
                    text, rep = dwbainput.apply_config(config.read_text(encoding="utf-8"), str(config), m, cfg,
                                                       choices, True)
                    if rep["levels"] or rep["reactions"]:
                        fileio.replace_text(config, text)
                        echo(f"--sync-config: {rep['levels']} level(s) and {len(rep['reactions'])} reaction(s) "
                             f"added to {config.name}")
                        cfg = configcheck.load_file(config)
                        m = dwbainput.match(cfg, m.chans)
                why = m.blocked()
                if why:
                    raise RunError(f"DWBA: {why} (resolve it in SolSim's Simulate dialog or in the DWBA file)")

    if events is not None and events < 1:
        raise RunError("--events must be >= 1")

    dwba_path = str(dwba_root) if dwba_root else ""

    if cfg.scattering:
        import stopping
        missing = [rel for name, rel, full, ok in stopping.table_status(config, cfg) if not ok]
        if missing:
            hint = ("make them with `Solaris stopping`" if cfg.stopping_source == "pycatima"
                    else 'check the paths of "beamTable" / "tables" ("stopping": "tables")')
            raise RunError("target scattering needs stopping tables that are missing: " + ", ".join(missing) + f"; {hint}")

    out = Path(out)
    out = out if out.is_absolute() else workdir / out

    # Every check is done: only now may a temporary config exist, and it is removed on every exit,
    # including SIGTERM (SolSim's Stop), which _terminate_raises turns into an exception.
    run_config, tmp = config, None
    with _terminate_raises():
        try:
            if events is not None:
                text = config.read_text(encoding="utf-8")
                if jsonc.loads(text, str(config))["simulation"]["events"] != events:
                    text = configedit.set_value(text, str(config), ["simulation", "events"], str(events))
                    tmp = fileio.temp_file(workdir, f".{config.stem.lstrip('.')}.solaris-sim-", ".jsonc", text)
                    run_config = tmp
            build("SimTransfer", echo=echo)
            cmd = [repo_root() / "cleopatra" / "SimTransfer", run_config.name, dwba_path, out, "0"]
            if seed is not None:
                cmd.append(str(seed))
            _run(cmd, workdir, echo)
        finally:
            if tmp is not None:
                tmp.unlink(missing_ok=True)

    return out


class _terminate_raises:
    """While active (main thread only), SIGTERM raises KeyboardInterrupt so finally blocks run."""

    def __enter__(self):
        import signal
        import threading
        self._old = None
        if threading.current_thread() is threading.main_thread():
            def stop(signum, frame):
                raise KeyboardInterrupt("terminated")
            self._old = signal.signal(signal.SIGTERM, stop)
        return self

    def __exit__(self, *exc):
        if self._old is not None:
            import signal
            signal.signal(signal.SIGTERM, self._old)
        return False


# ------------------------------------------------------------------ DWBA
def xsec_from_text(txt, echo=_say):
    """ExtractXSecFromText on a cross-section table; returns the .root it writes (next to it, same stem).

    The table: "#" comment lines, one of them "# reaction: 32Si(d,p)33Si" (the name SimTransfer matches
    with the config), a column-name line "angle Ex=0.000 Ex=1.010 ...", then one row per angle [deg]
    with dsigma/dOmega [mb/sr] per level. One reaction per file. (DWBA.Xsec.txt from `Solaris dwba`
    is not this format when it holds several reactions: use its DWBA.root.)"""
    txt = Path(txt).resolve()
    build("ExtractXSecFromText", echo=echo)
    root = txt.with_name(txt.name[:-4] + ".root")
    _run([repo_root() / "cleopatra" / "ExtractXSecFromText", txt.name], txt.parent, echo)
    if not root.is_file():
        raise RunError(f"ExtractXSecFromText did not write {root.name}")
    return root


EXTRACT = {"ratio": 1, "xsec": 2, "rutherford": 3}   # ExtractXSec's flag: cross-section / ratio to Rutherford / Rutherford
# The flag changes only the elastic blocks; transfer blocks are always the cross-section (mb/sr), and SimTransfer
# uses transfer channels only, so a DWBA.root made with any mode simulates the same.


DWBA_STEPS = ("in", "ptolemy", "extract")


def run_dwba(dwba_file, angles=(0.0, 180.0, 1.0), extract="xsec", plot=False, echo=_say, steps=DWBA_STEPS,
             overwrite_in=False):
    """InFileCreator -> ptolemy -> ExtractXSec (-> PlotTGraphTObjArray) on a DWBA input file.

    Writes <file>.in, <file>.out, <file>.Xsec.txt and <file>.root next to the input. The angle range
    defaults to 0-180 deg, because the simulation samples thetaCM from the whole distribution.
    steps: which of "in" (InFileCreator), "ptolemy", "extract" (ExtractXSec) to run; a step left out
    uses the file the previous run wrote (e.g. only "extract": .Xsec.txt and .root again from the .out,
    for another --extract). Returns the .root (or the .out / .in when the chain stops before it).
    A hand-edited <file>.in (changed since InFileCreator wrote it, dwbainput.in_state) is not
    overwritten unless overwrite_in; the .in is checked (dwbainput.check_in) before ptolemy runs.
    """
    import dwbainput                                 # noqa: PLC0415
    src = Path(dwba_file).resolve()
    if extract not in EXTRACT:
        raise RunError(f"--extract must be one of {', '.join(EXTRACT)}")
    steps = [s for s in DWBA_STEPS if s in set(steps)]
    if not steps:
        raise RunError(f"--steps: one or more of {', '.join(DWBA_STEPS)}")
    if "in" in steps and not src.is_file():
        raise RunError(f"DWBA input not found: {src}")
    if "in" in steps and not overwrite_in and dwbainput.in_state(src) == "edited":
        raise RunError(f"{src.name}.in is hand-edited (changed since InFileCreator wrote it); InFileCreator would "
                       f"overwrite it. Run ptolemy on it: Solaris dwba {src.name}.in   or overwrite it: --overwrite-in")
    amin, amax, astep = angles
    if not (0 <= amin < amax <= 180 and astep > 0):
        raise RunError("--angles: need 0 <= min < max <= 180 and step > 0")
    workdir = src.parent
    cleo = repo_root() / "cleopatra"
    progs = [p for p, need in (("InFileCreator", "in" in steps), ("ExtractXSec", "extract" in steps),
                               ("PlotTGraphTObjArray", plot)) if need]
    if progs:
        build(*progs, echo=echo)

    infile, outfile = src.with_name(src.name + ".in"), src.with_name(src.name + ".out")
    root_file = src.with_name(src.name + ".root")
    if "in" in steps:
        _run([cleo / "InFileCreator", src.name, amin, amax, astep], workdir, echo)
        if not infile.is_file():
            raise RunError(f"InFileCreator did not write {infile.name}")
        dwbainput.record_in(src)

    if "ptolemy" in steps:
        if not infile.is_file():
            raise RunError(f"{infile.name} not found: run the \"in\" step (InFileCreator) first")
        errs, warns = dwbainput.check_in(infile.read_text(errors="replace"))
        for w in warns:
            echo(f"warning {infile.name}: {w}")
        if errs:
            raise RunError(f"{infile.name}: " + "; ".join(errs))
        ptolemy = cleo / ("ptolemy_mac" if platform.system() == "Darwin" else "ptolemy")
        echo(f"$ {ptolemy} < {infile.name} > {outfile.name}   (in {workdir})")
        with open(infile) as fin, open(outfile, "w") as fout:
            p = subprocess.run([str(ptolemy)], stdin=fin, stdout=fout, cwd=workdir, env=_env())
        out_text = outfile.read_text(errors="replace")
        if p.returncode != 0 or "TOTAL PTOLEMY CPU TIME" not in out_text:
            tail = "\n".join("   | " + ln for ln in [x for x in out_text.splitlines() if x.strip()][-12:])
            raise RunError(f"ptolemy failed (status {p.returncode}); the end of {outfile.name}:\n{tail}\n(whole file: {outfile})")

    if "extract" not in steps:
        return outfile if "ptolemy" in steps else infile
    if not outfile.is_file():
        raise RunError(f"{outfile.name} not found: run ptolemy first")
    if "ptolemy" not in steps and "TOTAL PTOLEMY CPU TIME" not in outfile.read_text(errors="replace"):
        raise RunError(f"{outfile.name} is not a finished ptolemy output (no \"TOTAL PTOLEMY CPU TIME\")")
    t0 = time.time() - 1.0
    _run([cleo / "ExtractXSec", outfile.name, EXTRACT[extract]], workdir, echo)
    if not root_file.is_file() or root_file.stat().st_mtime < t0:
        raise RunError(f"ExtractXSec did not write {root_file.name}")

    if plot:
        _run([cleo / "PlotTGraphTObjArray", root_file.name], workdir, echo)
    return root_file
