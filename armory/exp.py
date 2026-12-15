"""Experiments = git branches of the analysis clone; switch between them and repoint the data links
(`Solaris exp list / switch / new`, greatPlan.md Phase 2).

Nothing per machine is stored. The data of an experiment are found by the **link rule**: in the target
of each link (data_raw, root_data), the path component equal to the current experiment's name is
replaced by the new name:
    /home/ryan/ExpData/solaris_test/testing/data_raw  ->  .../solaris_test/32Si_dp/data_raw
    /mnt/data0/testing/  ->  /mnt/data0/32Si_dp/        (the solaris-daq layout; root_data in /mnt/data1)
The current name is data_raw/expInfo.jsonc's expName, else the branch. Anything else: --raw / --root.

Every check runs before anything changes, so a refusal leaves the branch and the links as they were.
Standard library only.
"""
import os
import re
import subprocess
from pathlib import Path

import daqconf
import expinfo

LINKS = ("data_raw", "root_data")
NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


class ExpError(RuntimeError):
    pass


def check_name(name):
    """The DAQ's CheckExpName() rules (the name is a git branch, a folder and part of every file name)."""
    why = None
    if not name:
        why = "it is empty"
    elif len(name) > 64:
        why = "it is longer than 64 characters"
    elif not NAME_RE.match(name):
        why = "use only letters, digits, '.', '_' and '-', starting with a letter or a digit"
    elif name.endswith(".") or name.endswith(".lock") or ".." in name or name.upper() == "HEAD":
        why = "git refuses it (ends in '.' or '.lock', holds '..', or is HEAD)"
    if why:
        raise ExpError(f"experiment name {name!r} not accepted: {why}")


# ------------------------------------------------------------------ git
def git(repo, *args, check=True):
    p = subprocess.run(["git", "-C", str(repo)] + list(args), capture_output=True, text=True)
    if check and p.returncode != 0:
        raise ExpError(f"git {' '.join(args)}: {(p.stderr or p.stdout).strip()}")
    return p


def current_branch(repo):
    return git(repo, "branch", "--show-current").stdout.strip()


def local_branches(repo):
    out = git(repo, "for-each-ref", "--format=%(refname:short)", "refs/heads/").stdout
    return [b for b in out.split("\n") if b]


def remote_branches(repo):
    """{name: [remote, ...]} of remote-tracking branches (HEAD left out)."""
    out = git(repo, "for-each-ref", "--format=%(refname:short)", "refs/remotes/").stdout
    found = {}
    for ref in out.split("\n"):
        if "/" not in ref:
            continue
        remote, name = ref.split("/", 1)
        if name != "HEAD":
            found.setdefault(name, []).append(remote)
    return found


def modified_tracked(repo):
    out = git(repo, "status", "--porcelain", "--untracked-files=no").stdout
    return [ln[3:] for ln in out.split("\n") if ln.strip()]


def ignored_in_working(repo):
    """Ignored files in working/: they stay when the branch changes (old experiment's outputs)."""
    out = git(repo, "ls-files", "--others", "--ignored", "--exclude-standard", "--directory", "working/",
              check=False).stdout
    return [f for f in out.split("\n") if f]


# ------------------------------------------------------------------ links
def link_state(repo, name):
    """(kind, target): kind = "link" (target = where it points), "missing", or "real" (a real folder/file)."""
    p = Path(repo) / name
    if p.is_symlink():
        return "link", Path(os.readlink(p)) if os.path.isabs(os.readlink(p)) else (p.parent / os.readlink(p))
    if p.exists():
        return "real", p
    return "missing", None


def swap_name(target, old, new):
    """target with its one path component equal to `old` replaced by `new`; None when old is not a
    component exactly once."""
    parts = Path(target).parts
    hits = [i for i, c in enumerate(parts) if c == old]
    if len(hits) != 1:
        return None
    parts = list(parts)
    parts[hits[0]] = new
    return Path(*parts)


def current_name(repo):
    """The current experiment: data_raw/expInfo.jsonc's expName, else the branch."""
    names = []
    try:
        names.append(expinfo.load(Path(repo) / "data_raw" / expinfo.FILE_NAME)["expName"])
    except (OSError, ValueError):
        pass
    b = current_branch(repo)
    if b and b not in names:
        names.append(b)
    return names


def plan_links(repo, new, raw=None, root=None):
    """{link: target} for experiment `new`: by hand (raw/root), else the link rule. ExpError when a link
    cannot be placed."""
    given = {"data_raw": raw, "root_data": root}
    olds = current_name(repo)
    plan, problems = {}, []
    for link in LINKS:
        kind, target = link_state(repo, link)
        if kind == "real":
            problems.append(f"{link} is a real folder, not a link: move it away first (it is never replaced)")
            continue
        if given[link]:
            plan[link] = Path(given[link]).expanduser().absolute()
            continue
        if kind == "missing":
            problems.append(f"{link} does not exist yet: give --raw / --root")
            continue
        new_t = next((t for t in (swap_name(target, o, new) for o in olds) if t is not None), None)
        if new_t is None:
            problems.append(f"{link} -> {target}: none of {olds} is a single folder name in it, so the "
                            f"experiment's data cannot be found by name; give --raw / --root")
            continue
        plan[link] = new_t
    if problems:
        raise ExpError("\n".join(problems))
    return plan


def point_links(repo, plan):
    for link, target in plan.items():
        p = Path(repo) / link
        if p.is_symlink():
            p.unlink()
        elif p.exists():
            raise ExpError(f"{link} is a real folder, not a link")
        p.symlink_to(target)


def check_targets(plan, create=False):
    """Raw data must exist (or --create); root_data is made when missing. Returns notes."""
    notes = []
    raw = plan.get("data_raw")
    if raw is not None and not raw.is_dir():
        if not create:
            raise ExpError(f"raw data folder {raw} does not exist (give --raw, or --create to make it empty "
                           "for `Solaris download`)")
    for link, t in plan.items():
        if not t.is_dir() and (link == "root_data" or create):
            notes.append(f"created {t}")
    return notes


def make_targets(plan, notes):
    for n in notes:
        Path(n[len("created "):]).mkdir(parents=True, exist_ok=True)


# ------------------------------------------------------------------ the DAQ guard
def daq_uses_this_clone(repo, settings=Path.home() / "SOLARIS_DAQ" / "programSettings.txt"):
    """True when the DAQ program runs and this clone is (or may be) its analysisPath (line 5 of its
    programSettings.txt): switching would change working/Mapping.h under it."""
    p = subprocess.run(["pgrep", "-x", "SOLARIS_DAQ"], capture_output=True)
    if p.returncode != 0:
        return False
    try:
        lines = Path(settings).read_text().split("\n")
        return Path(lines[4].strip()).resolve() == Path(repo).resolve()
    except (OSError, IndexError):
        return True                      # running, settings unknown: be careful


def _guard(repo, force):
    if not force and daq_uses_this_clone(repo):
        raise ExpError("the DAQ is running with this clone as its analysis folder: switching the branch would "
                       "change working/Mapping.h under it. Close the DAQ, or use --force.")


# ------------------------------------------------------------------ commands
def summary(repo):
    lines = [f"experiment  {current_branch(repo)} (branch)"]
    for link in LINKS:
        kind, t = link_state(repo, link)
        lines.append(f"{link:<11} " + (f"-> {t}" + ("" if Path(t).exists() else "   (missing)") if kind == "link"
                                        else "(real folder)" if kind == "real" else "(no link)"))
    try:
        info = expinfo.load(Path(repo) / "data_raw" / expinfo.FILE_NAME)
        lines.append(f"latest run  {info['runID']}   (data_raw/expInfo.jsonc: {info['expName']})")
    except FileNotFoundError:
        lines.append("latest run  -   (no data_raw/expInfo.jsonc: the DAQ writes it)")
    except (OSError, ValueError) as e:
        lines.append(f"latest run  ?   ({e})")
    return lines


def list_experiments(repo):
    """[(name, current, where, data folder or None)]: where = "local", "local+remote", "remote"."""
    cur = current_branch(repo)
    local, remote = local_branches(repo), remote_branches(repo)
    olds = current_name(repo)
    kind, target = link_state(repo, "data_raw")
    rows = []
    for name in sorted(set(local) | set(remote), key=lambda n: (n != cur, n.lower())):
        where = "local+remote" if name in local and name in remote else "local" if name in local else "remote"
        data = None
        if kind == "link":
            data = next((t for t in (swap_name(target, o, name) for o in olds) if t is not None), None)
        rows.append((name, name == cur, where, data))
    return rows


def _stash_ref(repo, message):
    out = git(repo, "stash", "list", "--format=%gd %s").stdout
    for ln in out.split("\n"):
        ref, _, subject = ln.partition(" ")
        if subject.endswith(message):
            return ref
    return None


def switch(repo, name, raw=None, root=None, stash=False, create=False, force=False, log=print):
    check_name(name)
    repo = Path(repo)
    cur = current_branch(repo)
    local, remote = local_branches(repo), remote_branches(repo)
    if name != cur and name not in local and name not in remote:
        raise ExpError(f"no experiment (branch) {name!r}, here or on a remote: `Solaris exp new {name}` makes one "
                       "(or `git fetch` first)")
    _guard(repo, force)
    plan = plan_links(repo, name, raw, root)
    notes = check_targets(plan, create)
    dirty = modified_tracked(repo)
    if dirty and not stash and name != cur:
        raise ExpError("tracked files are modified (they would follow you, or block the switch):\n  "
                       + "\n  ".join(dirty) + "\ncommit them, or use --stash")
    # ---- every check passed: change things
    if name != cur:
        if dirty:
            git(repo, "stash", "push", "-m", f"exp-switch/{cur}")
            log(f"stashed the changes of {cur} as exp-switch/{cur}")
        if name in local:
            git(repo, "checkout", name)
        else:
            rem = "origin" if "origin" in remote[name] else remote[name][0]
            git(repo, "checkout", "-b", name, "--track", f"{rem}/{name}")
            log(f"new local branch {name} tracking {rem}/{name}")
        ref = _stash_ref(repo, f"exp-switch/{name}")
        if ref:
            p = git(repo, "stash", "pop", ref, check=False)
            log(f"restored the stashed changes of {name}" if p.returncode == 0 else
                f"could not restore the stash exp-switch/{name} ({p.stderr.strip()}); it is kept: git stash list")
    make_targets(plan, notes)
    point_links(repo, plan)
    for n in notes:
        log(n)
    _after(repo, log)
    return plan


def new(repo, name, from_branch=None, data=False, push=False, raw=None, root=None, log=print):
    check_name(name)
    repo = Path(repo)
    local, remote = local_branches(repo), remote_branches(repo)
    if name in local or name in remote:
        raise ExpError(f"experiment {name!r} already exists" + (" on a remote" if name not in local else "")
                       + f": `Solaris exp switch {name}`")
    base = from_branch or ("Master" if "Master" in local else current_branch(repo))
    if base not in local:
        raise ExpError(f"no local branch {base!r} to start from")
    dirty = modified_tracked(repo)
    if dirty:
        raise ExpError("tracked files are modified:\n  " + "\n  ".join(dirty) + "\ncommit them first")
    plan, notes = None, []
    try:
        plan = plan_links(repo, name, raw, root)
        notes = check_targets(plan, create=data)
    except ExpError as e:
        if data or raw or root:
            raise
        log(f"data links left as they are: {e}".replace("\n", "; "))
    git(repo, "checkout", "-b", name, base)
    log(f"new branch {name} from {base}")
    if plan is not None:
        make_targets(plan, notes)
        point_links(repo, plan)
        for n in notes:
            log(n)
    if push:
        rem = "origin" if "origin" in git(repo, "remote").stdout.split() else None
        if rem is None:
            log("--push: no remote called origin; not pushed")
        else:
            p = git(repo, "push", "--set-upstream", rem, name, check=False)
            log(f"pushed to {rem}" if p.returncode == 0 else f"push failed: {p.stderr.strip()}")
    _after(repo, log)
    return plan


def _after(repo, log):
    path, created = daqconf.ensure(repo)
    if created:
        log(f"created {path.name} (empty daqHost = no download; fill it in on a PC that copies from the DAQ)")
    import pipeline
    state, msg = pipeline.builder_state(repo)
    if state in ("differs", "error"):
        log(f"SolBuilder: {msg}")
    left = ignored_in_working(repo)
    if left:
        log("ignored files in working/ stay across branches (they may belong to the other experiment): "
            + ", ".join(left[:8]) + (" ..." if len(left) > 8 else ""))
