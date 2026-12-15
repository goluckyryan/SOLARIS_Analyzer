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

Standard library only (plus cleopatra/jsonc.py and fileio.py).
"""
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
    d = jsonc.load_file(p)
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


def remote_dir(conf, exp_name):
    """The DAQ's raw-data folder of exp_name, ending with '/'."""
    p = conf["daqRawDataPath"].replace("{expName}", exp_name)
    return p if p.endswith("/") else p + "/"
