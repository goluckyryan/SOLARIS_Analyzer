"""daq.jsonc: where `Solaris download` copies runs from (greatPlan.md Phase 2).

One file per analysis clone, in its root, git-ignored. `Solaris exp new / switch` create it when it is
missing, with an empty daqHost, which means "no download": right for the clone on the DAQ machine,
whose data_raw is the DAQ's own folder. On a remote PC, fill in daqHost (ssh key login set up by hand).

    // Where Solaris download copies runs from. Empty daqHost = no download (the clone on the DAQ machine).
    {
      "type": "daq",
      "daqHost": "Solaris@solarisdaq",           // ssh target
      "daqRawDataPath": "/mnt/data0/{expName}/"  // the DAQ's rawDataPath; {expName} = this experiment
    }

save() sets the two values in place (the comments stay; the file is made from the template when missing),
as the `Solaris analysis` panel's DAQ "Edit" does.

Standard library only (plus cleopatra/jsonc.py and fileio.py).
"""
import json
import re
from pathlib import Path

import fileio
import jsonc

FILE_NAME = "daq.jsonc"

TEMPLATE = """\
// Where `Solaris download` copies runs from. One file per analysis clone (git-ignored).
// Empty daqHost = no download: right for the clone on the DAQ machine, whose data_raw is the DAQ's folder.
{
  "type": "daq",
  "daqHost": "",                                  // ssh target, e.g. "Solaris@solarisdaq" (ssh key login)
  "daqRawDataPath": "/mnt/data0/{expName}/"       // the DAQ's rawDataPath; {expName} = the experiment
}
"""


class Error(ValueError):
    pass


def path_in(repo):
    return Path(repo) / FILE_NAME


def ensure(repo):
    """Create daq.jsonc from the template when it is missing; returns (path, created)."""
    p = path_in(repo)
    if p.exists():
        return p, False
    fileio.replace_text(p, TEMPLATE)
    return p, True


def load(repo):
    """{"daqHost", "daqRawDataPath"}; None when there is no daq.jsonc. Error on bad content."""
    p = path_in(repo)
    if not p.exists():
        return None
    return _check(jsonc.load_file(p), p)


def _check(d, p):
    if not isinstance(d, dict) or d.get("type") != "daq":
        raise Error(f'{p}: "type" must be "daq"')
    unknown = set(d) - {"type", "daqHost", "daqRawDataPath"}
    if unknown:
        raise Error(f"{p}: unknown key(s) " + ", ".join(sorted(unknown)))
    for k in ("daqHost", "daqRawDataPath"):
        if not isinstance(d.get(k), str):
            raise Error(f'{p}: "{k}" must be a string')
    if d["daqHost"] and "{expName}" not in d["daqRawDataPath"]:
        raise Error(f'{p}: "daqRawDataPath" needs {{expName}} (the DAQ keeps one folder per experiment)')
    return {"daqHost": d["daqHost"].strip(), "daqRawDataPath": d["daqRawDataPath"]}


def save(repo, host, raw_path):
    """daqHost and daqRawDataPath into daq.jsonc, only those two values (comments and layout stay); made from
    the template when missing. Error (nothing written) when the result would not load. Returns the path."""
    p = path_in(repo)
    text = p.read_text() if p.exists() else TEMPLATE
    for key, value in (("daqHost", host.strip()), ("daqRawDataPath", raw_path.strip())):
        pat = re.compile(r'("%s"\s*:\s*)("(?:[^"\\]|\\.)*")(,?)([ \t]*)(//)?' % key)
        if not pat.search(text):
            raise Error(f'{p}: no "{key}": "..." to set (fix the file by hand)')

        def put(m, value=value):
            new = json.dumps(value)
            pad = m.group(4)
            if m.group(5):                           # the // comment after the value keeps its column
                pad = " " * max(1, len(m.group(2)) + len(m.group(4)) - len(new))
            return m.group(1) + new + m.group(3) + pad + (m.group(5) or "")
        text = pat.sub(put, text, count=1)
    _check(jsonc.loads(text, str(p)), p)
    fileio.replace_text(p, text)
    return p


def remote_dir(conf, exp_name):
    """The DAQ's raw-data folder of exp_name, ending with '/'."""
    p = conf["daqRawDataPath"].replace("{expName}", exp_name)
    return p if p.endswith("/") else p + "/"
