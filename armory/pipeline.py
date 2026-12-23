"""Pipeline steps for `Solaris download / info / run / monitor` (greatPlan.md Phase 2, 7b).

download: rsync a run's .sol files, expInfo.jsonc and RunTimeStamp.* from the DAQ (daq.jsonc) into the
local data_raw. Nothing is copied when daq.jsonc has no daqHost, or when data_raw already is the DAQ's
folder (the clone on the DAQ machine). The DAQ is tried with ssh key login only (BatchMode, never a
password prompt) and a 3 s connect timeout; unreachable means "use the local files".
daq_status: the DAQ's runs (rsync --list-only: files and bytes per run, nothing copied) and, when it answers,
its expInfo.jsonc and RunTimeStamp.* pulled into data_raw (small: start, stop, comment, latest run), so the
run table shows the runs not downloaded yet ("on DAQ") and the ones whose local copy is short ("incomplete").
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


def parse_runs(words, last=None, groups=None):
    """["42", "40-45", "last", "@alpha", "!45"] -> sorted unique run numbers (runspec.py: the syntax);
    "last" needs last (expInfo runID), @name needs groups (analysis.jsonc runGroups)."""
    import runspec
    try:
        runs = runspec.parse(",".join(words), last, groups)
    except runspec.Error as e:
        raise PipelineError(str(e)) from None
    if not runs:
        raise PipelineError(f"no runs in {' '.join(words)!r}")
    return runs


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


LIST_TIMEOUT_S = 60
_LIST_LINE = re.compile(r"^-\S*\s+([\d,.]+)\s+\S+\s+\S+\s+(.+)$")


def remote_list(host, remote, exp_name):
    """(runs, error): runs = {run: [files, bytes]} of <exp>_<run>_*.sol in the DAQ folder (rsync --list-only,
    nothing copied); error = "" or why it failed (ssh's last line, or no such folder)."""
    cmd = ["rsync", "-r", "--list-only", "-e", shlex.join(ssh_cmd()), "--include", f"{exp_name}_*.sol",
           "--exclude", "*", f"{host}:{remote}"]
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=LIST_TIMEOUT_S)
    except subprocess.TimeoutExpired:
        return {}, f"{host}: no answer in {LIST_TIMEOUT_S} s"
    except OSError as e:
        return {}, f"rsync: {e}"
    if p.returncode != 0:
        err = [l for l in p.stderr.strip().split("\n") if l.strip()]
        if p.returncode == 255:
            return {}, f"{host}: not reachable ({err[0] if err else 'ssh exit 255'})"
        return {}, f"{host}:{remote}: " + (err[0] if err else f"rsync exit {p.returncode}")
    pat = re.compile(re.escape(exp_name) + r"_(\d+)_\d+_\d+_\d+\.sol$")
    runs = {}
    for line in p.stdout.splitlines():
        m = _LIST_LINE.match(line)
        if not m:
            continue
        f = pat.match(m.group(2).split("/")[-1])
        if f:
            v = runs.setdefault(int(f.group(1)), [0, 0])
            v[0] += 1
            v[1] += int(m.group(1).replace(",", "").replace(".", ""))
    return runs, ""


def pull_metadata(host, remote, raw):
    """expInfo.jsonc and RunTimeStamp.* from the DAQ into data_raw (newer only); "" or the error"""
    cmd = ["rsync", "-rtu", "-e", shlex.join(ssh_cmd()), "--include", expinfo.FILE_NAME,
           "--include", "RunTimeStamp.*", "--exclude", "*", f"{host}:{remote}", str(raw) + "/"]
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=LIST_TIMEOUT_S)
    except (subprocess.TimeoutExpired, OSError) as e:
        return f"metadata: {e}"
    return "" if p.returncode == 0 else f"metadata: rsync exit {p.returncode}"


def daq_status(repo, exp_name=None, pull=True):
    """The DAQ as the run table sees it: {"state", "host", "remote", "why", "runs", "time"}.
    state: "ok" (listed; runs = {run: [files, bytes]}), "down" (not reachable / failed: why), "nohost"
    (no daq.jsonc or no daqHost: the data are local), "local" (this is the DAQ machine). With pull, "ok" also
    brings expInfo.jsonc and RunTimeStamp.* into data_raw."""
    import time
    repo = Path(repo)
    exp_name = exp_name or experiment(repo)
    host, remote, why = source(repo, exp_name)
    out = {"state": "", "host": host, "remote": remote, "why": why or "", "runs": {},
           "time": time.strftime("%H:%M:%S")}
    if host is None:
        out["state"] = "local" if remote else "nohost"
        return out
    runs, err = remote_list(host, remote, exp_name)
    if err:
        out.update(state="down", why=err)
        return out
    out.update(state="ok", runs=runs)
    raw = repo / "data_raw"
    if pull and raw.is_dir():
        out["why"] = pull_metadata(host, remote, raw)
    return out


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


#================================================================ Solaris run: SolBuilder per run
def make_builder(repo, mapping=None, log=print):
    """`make -C armory` (rebuilds only when a source or the Mapping.h changed); returns the SolBuilder path.
    mapping = another Mapping.h: built as armory/variants/<name>/SolBuilder, beside the main binary."""
    repo = Path(repo)
    armory = repo / "armory"
    cmd = ["make", "-C", str(armory), "--no-print-directory", "builder"]
    exe = armory / "SolBuilder"
    if mapping:
        m = Path(mapping).resolve()
        if not m.is_file():
            raise PipelineError(f"--mapping {mapping}: no such file")
        if m == (repo / "working" / "Mapping.h").resolve():
            mapping = None
        else:
            name = re.sub(r"[^A-Za-z0-9._-]", "_", m.stem)
            exe = armory / "variants" / name / "SolBuilder"
            cmd += [f"MAPPING={m}", f"OUT=variants/{name}/SolBuilder"]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        raise PipelineError("make -C armory failed:\n" + (p.stdout + p.stderr).strip()[-2000:])
    if "SolBuilder.cpp" in p.stdout:
        log(f"built {exe.relative_to(repo)}" + (f" with {mapping}" if mapping else ""))
    return exe


def make_monitor(repo, log=print):
    """`make -C armory monitor`: libSolMonitor.so, the Monitor engine (rebuilt only when one of its headers
    changed; ~30 s then). Returns its path."""
    armory = Path(repo) / "armory"
    lib = armory / "libSolMonitor.so"
    stale = subprocess.run(["make", "-C", str(armory), "-q", "monitor"], capture_output=True).returncode != 0
    if stale:
        log("building armory/libSolMonitor.so (the Monitor engine; after a change of ClassMonitor.h or a "
            "header it includes, ~30 s) ...")
    p = subprocess.run(["make", "-C", str(armory), "--no-print-directory", "monitor"], capture_output=True, text=True)
    if p.returncode != 0 or not lib.is_file():
        raise PipelineError("make -C armory monitor failed:\n" + (p.stdout + p.stderr).strip()[-2000:])
    return lib


def gen_path(repo, run):
    return Path(repo) / "root_data" / f"gen_run{run:03d}.root"


def built_info(exe, path):
    """{key: value or [values]} of a SolBuilder output (SolBuilder --info); None when it is not one."""
    p = subprocess.run([str(exe), "--info", str(path)], capture_output=True, text=True)
    if p.returncode != 0:
        return None
    d = {}
    for line in p.stdout.splitlines():
        if " = " in line:
            k, v = line.split(" = ", 1)
            d.setdefault(k, []).append(v)
    return {k: v[0] if len(v) == 1 else v for k, v in d.items()}


def _inputs(info):
    """{basename: size} of the 'input' lines ("path (N bytes)")"""
    v = info.get("input", [])
    out = {}
    for s in [v] if isinstance(v, str) else v:
        m = re.fullmatch(r"(.*) \((\d+) bytes\)", s)
        if m:
            out[Path(m.group(1)).name] = int(m.group(2))
    return out


def up_to_date(exe, out, sols, window, trace):
    """(True, "") when out was built from exactly these files (names and sizes), with this window, trace
    mode and Mapping.h; else (False, why)."""
    out = Path(out)
    if not out.is_file():
        return False, "not built"
    info = built_info(exe, out)
    if info is None:
        return False, "not a SolBuilder file"
    if info.get("windowNs") != str(window):
        return False, f"window {info.get('windowNs')} ns -> {window} ns"
    if info.get("trace") != trace:
        return False, f"trace {info.get('trace')} -> {trace}"
    if info.get("mappingSame") != "1":
        return False, "built with another Mapping.h"
    have = {f.name: f.stat().st_size for f in sols}
    if _inputs(info) != have:
        return False, "the .sol files changed"
    return True, ""


def build_run(exe, out, sols, window, trace, threads=0, quiet=True, log=print):
    """SolBuilder into a temporary name, renamed over out when done (a reader never sees a half-written
    file). Returns (status, message): status "built", "damaged" (written, some input damaged) or "failed"."""
    out = Path(out)
    tmp = out.with_name("." + out.stem + ".building.root")
    cmd = [str(exe), "-w", str(window), "-T", trace] + (["-t", str(threads)] if threads > 0 else []) \
        + (["-q"] if quiet else []) + [str(tmp)] + [str(f) for f in sorted(sols)]
    try:
        if quiet:
            p = subprocess.run(cmd, capture_output=True, text=True)
            text = p.stdout + p.stderr
        else:
            p = subprocess.run(cmd)
            text = ""
    except OSError as e:
        return "failed", str(e)
    if p.returncode not in (0, 2) or not tmp.is_file():
        tmp.unlink(missing_ok=True)
        return "failed", f"SolBuilder exit {p.returncode}" + (": " + text.strip()[-800:] if text.strip() else "")
    os.replace(tmp, out)
    if p.returncode == 2:
        dmg = [ln.strip() for ln in text.splitlines() if "damaged" in ln.lower() or "skipped" in ln.lower()]
        return "damaged", "written; some input was damaged" + (": " + dmg[0] if dmg else "")
    return "built", ""


def run_builds(repo, runs, exe, exp_name, window, trace, threads=0, jobs=1, force=False, log=print):
    """Build each run's gen_runXXX.root unless up to date. Returns {run: (status, message)} with status
    "built", "damaged", "skipped" (up to date), "nofiles" or "failed"."""
    from concurrent.futures import ThreadPoolExecutor
    repo = Path(repo)
    root = repo / "root_data"
    if not root.is_dir():
        raise PipelineError("root_data does not exist (or its target is missing): `Solaris exp switch` first")
    have = local_runs(repo / "data_raw", exp_name)
    result, todo = {}, []
    for r in runs:
        sols = have.get(r, [])
        if not sols:
            result[r] = ("nofiles", f"no {exp_name}_{r:03d}_*.sol in data_raw")
            continue
        ok, why = (False, "--force") if force else up_to_date(exe, gen_path(repo, r), sols, window, trace)
        if ok:
            result[r] = ("skipped", "up to date")
        else:
            todo.append((r, sols, why))
    per = threads if threads > 0 else 0
    if jobs > 1 and trace == "fit" and per == 0:
        per = max(1, (os.cpu_count() or 1) // jobs)       # share the cores between the runs
    quiet = jobs > 1 or len(todo) > 1 or not os.isatty(1)

    def one(item):
        r, sols, why = item
        log(f"run {r:03d}: building ({why}; {len(sols)} file(s), {human(du(sols))})")
        res = build_run(exe, gen_path(repo, r), sols, window, trace, per, quiet=quiet)
        log(f"run {r:03d}: {res[0]}" + (f" ({res[1]})" if res[1] else ""))
        return r, res

    if jobs > 1 and len(todo) > 1:
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            for r, res in pool.map(one, todo):
                result[r] = res
    else:
        for item in todo:
            r, res = one(item)
            result[r] = res
    return dict(sorted(result.items()))


def run_times(repo):
    """{run: {"start", "stop", "comment"}} from data_raw/RunTimeStamp.dat (the DAQ's "Start Run | N | date |
    comment" / " Stop Run | N | date | comment" lines); {} when there is none."""
    out = {}
    p = Path(repo) / "data_raw" / "RunTimeStamp.dat"
    if not p.is_file():
        return out
    for line in p.read_text(errors="replace").splitlines():
        parts = [x.strip() for x in line.split("|")]
        if len(parts) < 3 or not parts[1].isdigit():
            continue
        d = out.setdefault(int(parts[1]), {"start": "", "stop": "", "comment": ""})
        if parts[0].startswith("Start"):
            d["start"] = parts[2]
            d["comment"] = "|".join(parts[3:]).replace("Start Comment:", "").strip()
        elif parts[0].startswith("Stop"):
            d["stop"] = parts[2]
    return out


def _minutes(start, stop):
    import datetime
    try:
        a = datetime.datetime.strptime(start, "%Y.%m.%d %H:%M:%S")
        b = datetime.datetime.strptime(stop, "%Y.%m.%d %H:%M:%S")
        return (b - a).total_seconds() / 60
    except ValueError:
        return None


def run_table(repo, exe, exp_name, window, trace, remote=None):
    """One row per run with .sol files or a gen file: {"run", "files", "bytes", "start", "comment",
    "minutes", "state", "why"}; state = "built" (up to date), "outdated" (why), "notbuilt", "nosol" (only the
    root file). minutes from RunTimeStamp.dat, else the built file's time span.
    remote = daq_status()["runs"] ({run: [files, bytes]} on the DAQ): also "ondaq" (no local .sol: files and
    bytes are the DAQ's) and "incomplete" (fewer or smaller local files than on the DAQ: the run being
    recorded, or a copy cut short)."""
    repo = Path(repo)
    sols = local_runs(repo / "data_raw", exp_name)
    gens = {}
    root = repo / "root_data"
    if root.is_dir():
        for f in root.glob("gen_run*.root"):
            m = re.fullmatch(r"gen_run(\d+)\.root", f.name)
            if m:
                gens[int(m.group(1))] = f
    times = run_times(repo)
    rows = []
    remote = remote or {}
    for r in sorted(set(sols) | set(gens) | set(remote)):
        files = sols.get(r, [])
        t = times.get(r, {})
        row = {"run": r, "files": len(files), "bytes": du(files), "start": t.get("start", ""),
               "comment": t.get("comment", ""), "minutes": _minutes(t.get("start", ""), t.get("stop", "")),
               "state": "notbuilt", "why": ""}
        if r in gens:
            info = built_info(exe, gens[r]) or {}
            if row["minutes"] is None and info.get("firstTs", "").isdigit() and info.get("lastTs", "").isdigit():
                row["minutes"] = (int(info["lastTs"]) - int(info["firstTs"])) * 1e-9 / 60
            if not files:
                row["state"] = "nosol"
            else:
                ok, why = up_to_date(exe, gens[r], files, window, trace)
                row["state"], row["why"] = ("built", "") if ok else ("outdated", why)
        if r in remote:
            n, size = remote[r]
            if not files:
                row.update(files=n, bytes=size, state="ondaq",
                           why="on the DAQ only: Download (or Build, Process, ...) copies it")
            elif n > len(files) or size > row["bytes"]:
                row.update(state="incomplete", why=f"local {len(files)} file(s) {human(row['bytes'])}, "
                                                   f"DAQ {n} file(s) {human(size)}: Download copies the rest")
        rows.append(row)
    return rows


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
