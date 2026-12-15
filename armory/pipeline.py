"""Pipeline steps for `Solaris download / info` (and `Solaris run` with SolBuilder, greatPlan.md Phase 2b).

download: rsync a run's .sol files, expInfo.jsonc and RunTimeStamp.* from the DAQ (daq.jsonc) into the
local data_raw. Nothing is copied when daq.jsonc has no daqHost, or when data_raw already is the DAQ's
folder (the clone on the DAQ machine). The DAQ is tried with ssh key login only (BatchMode, never a
password prompt) and a 3 s connect timeout; unreachable means "use the local files".
$SOLARIS_SSH replaces "ssh" (tests). Standard library only.
"""
import os
import re
import shlex
import subprocess
from pathlib import Path

import daqconf
import expinfo

CONNECT_TIMEOUT_S = 3


class PipelineError(RuntimeError):
    pass


def ssh_cmd():
    return shlex.split(os.environ.get("SOLARIS_SSH", "ssh")) + [
        "-o", "BatchMode=yes", "-o", f"ConnectTimeout={CONNECT_TIMEOUT_S}"]


def parse_runs(words, last=None):
    """["42", "40-45", "last"] -> sorted unique run numbers; "last" needs last (expInfo runID)."""
    runs = set()
    for w in words:
        for tok in w.replace(",", " ").split():
            if tok == "last":
                if last is None or last < 0:
                    raise PipelineError("'last': no run yet (expInfo.jsonc runID < 0, or no expInfo.jsonc)")
                runs.add(last)
                continue
            m = re.fullmatch(r"(\d+)(?:-(\d+))?", tok)
            if not m:
                raise PipelineError(f"not a run, range or 'last': {tok!r}")
            a, b = int(m.group(1)), int(m.group(2) or m.group(1))
            if b < a:
                raise PipelineError(f"range {tok}: the end is before the start")
            if b - a > 10000:
                raise PipelineError(f"range {tok}: more than 10000 runs")
            runs.update(range(a, b + 1))
    return sorted(runs)


def experiment(repo):
    """The experiment whose files are in data_raw: expInfo.jsonc's expName, else the branch."""
    try:
        return expinfo.load(Path(repo) / "data_raw" / expinfo.FILE_NAME)["expName"]
    except (OSError, ValueError):
        import exp
        return exp.current_branch(repo)


def local_runs(raw_dir, exp_name):
    """{run: [files]} of <exp>_<run>_*.sol in raw_dir."""
    runs = {}
    pat = re.compile(re.escape(exp_name) + r"_(\d+)_\d+_\d+_\d+\.sol$")
    if Path(raw_dir).is_dir():
        for f in Path(raw_dir).iterdir():
            m = pat.match(f.name)
            if m:
                runs.setdefault(int(m.group(1)), []).append(f)
    return runs


def source(repo, exp_name=None):
    """(host, remote dir, why-not): host None with the reason when nothing is to be downloaded."""
    try:
        conf = daqconf.load(repo)
    except (OSError, ValueError) as e:
        return None, None, f"daq.jsonc: {e}"
    if conf is None:
        return None, None, "no daq.jsonc (`Solaris exp switch` makes one)"
    if not conf["daqHost"]:
        return None, None, "daq.jsonc has no daqHost: no download (the data are local)"
    remote = daqconf.remote_dir(conf, exp_name or experiment(repo))
    local = Path(repo) / "data_raw"
    try:
        if Path(remote).is_dir() and local.resolve() == Path(remote).resolve():
            return None, remote, "data_raw is the DAQ's folder (this is the DAQ machine): nothing to download"
    except OSError:
        pass
    return conf["daqHost"], remote, None


def reachable(host):
    """(ok, message) after one ssh try (key login, 3 s connect timeout)."""
    try:
        p = subprocess.run(ssh_cmd() + [host, "true"], capture_output=True, text=True,
                           timeout=CONNECT_TIMEOUT_S + 7)
    except subprocess.TimeoutExpired:
        return False, f"{host}: no answer"
    except OSError as e:
        return False, f"ssh: {e}"
    if p.returncode == 0:
        return True, f"{host}: reachable"
    err = (p.stderr.strip().split("\n") or [""])[-1]
    return False, f"{host}: not reachable ({err or 'ssh exit ' + str(p.returncode)})"


def download(repo, runs, log=print, exp_name=None):
    """Copy the runs' .sol files, expInfo.jsonc and RunTimeStamp.* from the DAQ.
    Returns (status, {run: number of local files}); status = "copied", "skipped" or "unreachable"."""
    repo = Path(repo)
    exp_name = exp_name or experiment(repo)
    host, remote, why = source(repo, exp_name)
    raw = repo / "data_raw"
    if host is None:
        log(why)
        return "skipped", {r: len(local_runs(raw, exp_name).get(r, [])) for r in runs}
    if not raw.is_dir():
        raise PipelineError("data_raw does not exist (or its target is missing): `Solaris exp switch` first")
    ok, msg = reachable(host)
    if not ok:
        log(msg + ": the local files are used")
        return "unreachable", {r: len(local_runs(raw, exp_name).get(r, [])) for r in runs}
    filters = []
    for r in runs:
        filters += ["--include", f"{exp_name}_{r:03d}_*.sol"]
    filters += ["--include", expinfo.FILE_NAME, "--include", "RunTimeStamp.*", "--exclude", "*"]
    cmd = ["rsync", "-rtu", "-e", shlex.join(ssh_cmd()), *filters,
           f"{host}:{remote}", str(raw) + "/"]
    log(f"rsync {host}:{remote} -> data_raw/   (run(s) {', '.join(map(str, runs)) or 'none'})")
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        raise PipelineError(f"rsync failed (exit {p.returncode}): {p.stderr.strip()[-400:]}")
    have = local_runs(raw, exp_name)
    return "copied", {r: len(have.get(r, [])) for r in runs}


def builder_state(repo):
    """(state, message) of armory/SolBuilder against working/Mapping.h:
    state = "missing", "same", "differs" or "error"."""
    repo = Path(repo)
    exe = repo / "armory" / "SolBuilder"
    if not exe.is_file():
        return "missing", "not built (make -C armory)"
    try:
        p = subprocess.run([str(exe), "--print-mapping"], capture_output=True, text=True, timeout=20)
        cur = (repo / "working" / "Mapping.h").read_text()
    except (OSError, subprocess.SubprocessError) as e:
        return "error", f"cannot check: {e}"
    if p.returncode != 0:
        return "error", f"SolBuilder --print-mapping failed (exit {p.returncode})"
    if p.stdout == cur:
        return "same", "built with this working/Mapping.h"
    return "differs", "built with a different Mapping.h than working/Mapping.h: make -C armory rebuilds it"


def du(files):
    return sum(f.stat().st_size for f in files)


def human(n):
    for unit in ("B", "kB", "MB", "GB", "TB"):
        if n < 1024 or unit == "TB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024


def info(repo, check=True):
    """Lines for `Solaris info`: experiment, links, expInfo, local runs, the DAQ source."""
    import exp
    repo = Path(repo)
    lines = exp.summary(repo)
    name = experiment(repo)
    have = local_runs(repo / "data_raw", name)
    if have:
        last = max(have)
        lines.append(f"local runs  {len(have)} ({min(have)}..{last}); run {last}: {len(have[last])} file(s), "
                     f"{human(du(have[last]))}")
    else:
        lines.append(f"local runs  none ({name}_*.sol in data_raw)")
    ts = repo / "data_raw" / "RunTimeStamp.dat"
    if ts.is_file():
        tail = [ln for ln in ts.read_text(errors="replace").split("\n") if ln.strip()][-1:]
        if tail:
            lines.append(f"timestamps  {tail[0].strip()}   (data_raw/RunTimeStamp.dat, last line)")
    host, remote, why = source(repo, name)
    if host is None:
        lines.append(f"download    {why}")
    else:
        status = reachable(host)[1] if check else "not checked (--offline)"
        lines.append(f"download    {host}:{remote}   {status}")
    lines.append("SolBuilder  " + builder_state(repo)[1])
    return lines
