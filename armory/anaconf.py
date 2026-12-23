"""working/analysis.jsonc: the defaults of `Solaris run` / `monitor` / `cali e`, the choices of the
`Solaris analysis` panel (greatPlan.md 7c), and the run groups (7d). Tracked in git with the
experiment branch (B16). A missing file or a missing key = the built-in default; an unknown key or a wrong
type is an error (the file is edited by hand, and written by the panel).

    {
      "type": "analysis",
      "build":   { "windowNs": 100, "trace": "none", "threads": 0, "jobs": 1 },
      "monitor": { "eTag": "none", "xfxnCorr": true, "xfxneCorr": true, "xScaleCorr": true,
                   "onlineEverySec": 30,
                   "ranges": {...}, "gates": {...}, "beamAtMidTarget": true,
                   "recoilCuts": { "17N": "rdtCuts.root:cut_17N", "all": "none" } },
      "cali":    { "source": "228Th", "threshold": 0.05 },
      "panel":   { "runs": "", "followLatest": true },
      "runGroups": [ { "name": "good alpha", "runs": "3-9,12,!5", "comment": "228Th" } ]
    }

load() gives runGroups as [{"name", "runs" (a string; an array [1, "3-9"] in the file is joined), "comment"}].

"monitor" holds EVERY setting of the Monitor (Ryan, 2026-12-18: one settings file; working/Monitor.C keeps
only code, the hooks): the corrections, the histogram ranges, the gates, the recoil cuts. The
Monitor reads this file itself (ClassMonitor MonSettings::LoadAnalysis); the two sets of defaults are the same.
Nested defaults: a dict of fixed keys (ranges, gates) is checked key by key; a list of numbers keeps its
length (an empty default list = any length of integers: skipDetID); recoilCuts (an empty default dict) maps
any cut name to a cut string, in order (not tied to a reaction: the Monitor gives every cut its own Ex or Q,
the first is the main one); ranges.q is "auto" or [bin keV, min, max].

save() changes the text as little as it can, so hand-written comments stay: a setting's value is replaced
inside its own section; in runGroups an entry whose value did not change keeps its text (and the
comment after it), a changed one is rewritten on its line, a removed one goes, a new one is added. A key or
section missing from the file is added (the file is written whole from the template when it is missing).

Standard library only (plus cleopatra/jsonc.py and runspec.py).
"""
import json
import re
from pathlib import Path

import jsonc
import runspec

FILE_NAME = "analysis.jsonc"

DEFAULTS = {
    "build": {"windowNs": 100, "trace": "none", "threads": 0, "jobs": 1},
    "monitor": {"eTag": "none", "xfxnCorr": True, "xfxneCorr": True, "xScaleCorr": True,
                "onlineEverySec": 30.0,
                "ranges": {"rawE": [400, 0, 3000], "eCal": [400, 0, 10], "rdtE": [500, 0, 8000],
                           "rdtDE": [500, 0, 8000], "thetaCM": [200, 0, 50], "coinTime": [400, -200, 200],
                           "ex": [100, -2, 10], "q": "auto"},
                "gates": {"timeGateOn": True, "time": [-50, 50], "eCal": [0.5, 20], "x": 0.9, "thetaCM": 10.0,
                          "skipDetID": [], "simpleOnly": False},
                "beamAtMidTarget": True,
                "recoilCuts": {}},
    "cali": {"source": "228Th", "threshold": 0.05},
    "panel": {"runs": "", "followLatest": True},
}
LISTS = ("runGroups",)
GROUP_KEYS = ("name", "runs", "comment")
TRACE_MODES = ("none", "save", "fit")
CALI_SOURCES = ("228Th", "148Gd244Cm")                  # ClassCali.h CaliRef::Sources()


class Error(ValueError):
    pass


def path_in(repo):
    return Path(repo) / "working" / FILE_NAME


def defaults():
    import copy
    out = copy.deepcopy(DEFAULTS)
    out["runGroups"] = []
    return out


def _check(v, want, where):
    """v against the default want (see the module doc); returns v normalized; Error on a mismatch"""
    if where == "monitor.ranges.q":                  # "auto" or [bin keV, min, max]
        if v == "auto":
            return v
        if (not isinstance(v, list) or len(v) != 3
                or any(not isinstance(x, (int, float)) or isinstance(x, bool) for x in v)):
            raise Error(f'"{where}" must be "auto" or [bin keV, min, max]')
        return list(v)
    if isinstance(want, dict):
        if not isinstance(v, dict):
            raise Error(f'"{where}" must be an object')
        if not want:                                 # free mapping: recoilCuts
            for k, x in v.items():
                if not isinstance(x, str) or not x.strip():
                    raise Error(f'"{where}" "{k}" must be a cut: "file.root:name", "file.root" or "none"')
            return dict(v)
        bad = set(v) - set(want)
        if bad:
            raise Error(f'"{where}": unknown key(s) ' + ", ".join(sorted(bad)))
        out = {}
        for k, d in want.items():
            out[k] = _check(v[k], d, f"{where}.{k}") if k in v else _copy(d)
        return out
    if isinstance(want, list):
        num = (int, float)
        if not isinstance(v, list) or any(not isinstance(x, num) or isinstance(x, bool) for x in v):
            raise Error(f'"{where}" must be a list of numbers')
        if not want:                                 # any length, integers: skipDetID
            if any(isinstance(x, float) and not x.is_integer() for x in v):
                raise Error(f'"{where}" must be a list of integers')
            return [int(x) for x in v]
        if len(v) != len(want):
            raise Error(f'"{where}" must be [{", ".join(["number"] * len(want))}]')
        return list(v)
    if isinstance(want, bool):
        ok = isinstance(v, bool)
    elif isinstance(want, (int, float)):
        ok = isinstance(v, (int, float)) and not isinstance(v, bool)
    else:
        ok = isinstance(v, str)
    if not ok or (type(want) is int and isinstance(v, float) and not v.is_integer()):
        kind = "true or false" if isinstance(want, bool) else "a number" if isinstance(want, (int, float)) else "a string"
        raise Error(f'"{where}" must be {kind}')
    return int(v) if type(want) is int else v


def _copy(d):
    import copy
    return copy.deepcopy(d)


def check_groups(groups, where="runGroups"):
    """[{"name", "runs", "comment"}] -> the same, runs as a string; Error on a bad entry"""
    if not isinstance(groups, list):
        raise Error(f'"{where}" must be a list of {{"name", "runs", "comment"}}')
    out, seen = [], {}
    for i, g in enumerate(groups):
        if not isinstance(g, dict):
            raise Error(f'"{where}"[{i}] must be an object {{"name", "runs", "comment"}}')
        bad = set(g) - set(GROUP_KEYS) - {"_was"}
        if bad:
            raise Error(f'"{where}"[{i}]: unknown key(s) ' + ", ".join(sorted(bad)))
        name, runs, comment = g.get("name"), g.get("runs", ""), g.get("comment", "")
        why = runspec.check_name(name)
        if why:
            raise Error(f'"{where}"[{i}]: {why}')
        if name.lower() in seen:
            raise Error(f'"{where}": the name "{name}" twice (case does not matter)')
        seen[name.lower()] = 1
        if isinstance(runs, list) and all(isinstance(r, (int, str)) and not isinstance(r, bool) for r in runs):
            runs = ",".join(str(r) for r in runs)
        if not isinstance(runs, str):
            raise Error(f'"{where}" "{name}": "runs" must be a string like "3-9,12,!5" (or a list [3, "5-9"])')
        try:
            runspec.parse(runs, in_group=True)
        except runspec.Error as e:
            raise Error(f'"{where}" "{name}": {e}') from None
        if not isinstance(comment, str):
            raise Error(f'"{where}" "{name}": "comment" must be a string')
        out.append({"name": name, "runs": runs, "comment": comment})
    return out


def load(repo):
    """the settings, defaults filled in: {"build", "monitor", "panel": {...}, "runGroups": [...]}"""
    out = defaults()
    p = path_in(repo)
    if not p.is_file():
        return out
    d = jsonc.load_file(p)
    if not isinstance(d, dict) or d.get("type") != "analysis":
        raise Error(f'{p}: "type" must be "analysis"')
    unknown = set(d) - {"type", *DEFAULTS, *LISTS}
    if unknown:
        raise Error(f"{p}: unknown key(s) " + ", ".join(sorted(unknown)))
    for sec, defs in DEFAULTS.items():
        given = d.get(sec, {})
        if not isinstance(given, dict):
            raise Error(f'{p}: "{sec}" must be an object')
        try:
            out[sec] = _check(given, defs, sec)
        except Error as e:
            raise Error(f"{p}: {e}") from None
    b, m = out["build"], out["monitor"]
    if b["trace"] not in TRACE_MODES:
        raise Error(f'{p}: "build.trace" must be one of {", ".join(TRACE_MODES)}')
    if b["threads"] < 0 or b["jobs"] < 1:
        raise Error(f'{p}: "build.threads" must be >= 0 (0 = all cores), "build.jobs" >= 1')
    if not m["eTag"] or any(c in m["eTag"] for c in " ,/\\\"'"):
        raise Error(f'{p}: "monitor.eTag" must be "none" or a tag (correction_e_<tag>.dat), '
                    f'without spaces, commas, quotes or /')
    if not m["onlineEverySec"] > 0:
        raise Error(f'{p}: "monitor.onlineEverySec" must be > 0')
    for k, r in m["ranges"].items():
        if r == "auto":
            continue
        n, lo, hi = r
        if k in ("ex", "q") and not n > 0:
            raise Error(f'{p}: "monitor.ranges.{k}" is [bin keV, min, max]: the bin must be > 0')
        if k not in ("ex", "q") and not (n >= 1 and float(n).is_integer()):
            raise Error(f'{p}: "monitor.ranges.{k}" is [nBin, min, max]: nBin must be a whole number >= 1')
        if not lo < hi:
            raise Error(f'{p}: "monitor.ranges.{k}" needs min < max')
    g = m["gates"]
    for k in ("time", "eCal"):
        if not g[k][0] < g[k][1]:
            raise Error(f'{p}: "monitor.gates.{k}" must be [low, high] with low < high')
    c = out["cali"]
    if c["source"] not in CALI_SOURCES:
        raise Error(f'{p}: "cali.source" must be one of {", ".join(CALI_SOURCES)}')
    if not 0 < c["threshold"] < 1:
        raise Error(f'{p}: "cali.threshold" must be between 0 and 1')
    try:
        out["runGroups"] = check_groups(d.get("runGroups", []))
    except Error as e:
        raise Error(f"{p}: {e}") from None
    return out


TEMPLATE = """\
// Defaults of `Solaris run`, `monitor` and `cali e` for this experiment (tracked with the branch).
// A command-line option wins over these. `Solaris analysis` (the panel) saves its choices here.
{
  "type": "analysis",
  "build": {
    "windowNs": 100,        // SolBuilder event window from the event's first hit [ns]
    "trace": "none",        // "none" | "save" | "fit" (fit: traces fitted, results in <group>TraceE/T/Rise/Chi2)
    "threads": 0,           // fit threads per run; 0 = all cores
    "jobs": 1               // runs built at the same time
  },
  "monitor": {
    "eTag": "none",         // e gain match correction_e_<eTag>.dat; "none" = raw e
    "xfxnCorr": true,       // xf-xn correction, correction_xf_xn.dat
    "xfxneCorr": true,      // xf+xn = e correction, correction_xfxn_e.dat
    "xScaleCorr": true,     // x-scale correction, correction_scaleX.dat
    "onlineEverySec": 30,   // --online: download + rebuild the current run every N s
    "ranges": {             // histograms: [nBin, min, max] (nBin for the 1D and 2D axes of that quantity)
      "rawE": [400, 0, 3000],       // e, xf, xn [ch]
      "eCal": [400, 0, 10],         // eCal [MeV], E-z
      "rdtE": [500, 0, 8000],       // recoil E (raw)
      "rdtDE": [500, 0, 8000],      // recoil dE
      "thetaCM": [200, 0, 50],      // deg
      "coinTime": [400, -200, 200], // t_recoil - t_e [ns]
      "ex": [100, -2, 10],          // Ex: [bin keV, min MeV, max MeV]
      "q": "auto"                   // Q = Q0 - Ex (several reactions reach an array): [bin keV, min, max], or
                                    //   "auto": the levels' Q0 - Ex, padded, with the ex bin
    },
    "gates": {
      "timeGateOn": true,
      "time": [-50, 50],        // t_recoil - t_e [ns]
      "eCal": [0.5, 20],        // MeV
      "x": 0.9,                 // keep |X - 0.5| <= x / 2 (cuts out the detector edges)
      "thetaCM": 10,            // deg; Ex filled above it
      "skipDetID": [],          // array detIDs left out
      "simpleOnly": false       // only detectors with exactly 1 e, 1 xf, 1 xn
    },
    "beamAtMidTarget": true,    // beam energy at mid-target (needs `Solaris stopping` tables)
    // recoil cuts, name : cut (`Solaris rdtcut --cut NAME`, or the panel). Not tied to a reaction: every
    // cut gets its own Ex (or Q) histogram, drawn overlaid, and is drawn on the dE-E plots; the FIRST is the
    // main one (E-Z gated and the detailed Ex plots). "file.root:name" = a TCutG (every sector) or a
    // TObjArray of TCutG (one per sector; x = E, y = dE); "file.root" = its "cutList"; "none" = no recoil
    // requirement. No cut = no Ex.
    "recoilCuts": {}
  },
  "cali": {
    "source": "228Th",      // alpha source of `Solaris cali e`: "228Th" | "148Gd244Cm"
    "threshold": 0.05       // e gain: peak search, fraction of the tallest peak
  },
  "panel": {
    "runs": "",             // the runs picked in the panel, e.g. "42-60,64"
    "followLatest": true    // online: follow the run being recorded (expInfo.jsonc runID)
  },
  // Which runs to use and why (the panel's Run groups table). runs: 42, 40-45, !45 or ^45 = leave out.
  // Use: Solaris monitor @name (a unique start of the name is enough), or click the group in the panel.
  //   { "name": "good alpha (228Th)", "runs": "3-9,12,!5", "comment": "source on the ladder" },
  "runGroups": []
}
"""


#---------------------------------------------------------------- a small JSONC scanner (for save)
def _skip(text, i):
    """past whitespace and comments from i"""
    n = len(text)
    while i < n:
        c = text[i]
        if c in " \t\r\n":
            i += 1
        elif text.startswith("//", i):
            j = text.find("\n", i)
            i = n if j < 0 else j + 1
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            i = n if j < 0 else j + 2
        else:
            break
    return i


def _string_end(text, i):
    """text[i] == '"': the index after the closing quote"""
    i += 1
    while i < len(text):
        if text[i] == "\\":
            i += 2
            continue
        if text[i] == '"':
            return i + 1
        i += 1
    raise Error("analysis.jsonc: a string is not closed")


def _value_end(text, i):
    """the end of the JSON value starting at i"""
    c = text[i]
    if c == '"':
        return _string_end(text, i)
    if c in "[{":
        depth, j = 0, i
        while j < len(text):
            j = _skip(text, j)
            if j >= len(text):
                break
            ch = text[j]
            if ch == '"':
                j = _string_end(text, j)
                continue
            if ch in "[{":
                depth += 1
            elif ch in "]}":
                depth -= 1
                if depth == 0:
                    return j + 1
            j += 1
        raise Error("analysis.jsonc: a bracket is not closed")
    m = re.compile(r"[^\s,\]}/]+").match(text, i)
    return m.end() if m else i


def _members(text, start, end, is_object):
    """the elements of the container text[start:end] (inside the brackets): [(key or None, vStart, vEnd,
    elemStart)], elemStart = where the key (or the value) begins"""
    out, i = [], start
    while True:
        i = _skip(text, i)
        if i >= end:
            return out
        if text[i] == ",":
            i += 1
            continue
        es, key = i, None
        if is_object:
            ke = _string_end(text, i)
            key = json.loads(text[i:ke])
            i = _skip(text, ke)
            if i >= end or text[i] != ":":
                raise Error(f'analysis.jsonc: ":" missing after "{key}"')
            i = _skip(text, i + 1)
        ve = _value_end(text, i)
        out.append((key, i, ve, es))
        i = ve


def _top_value(text, key):
    """(vStart, vEnd) of the top-level key's value, or None"""
    i = _skip(text, 0)
    if i >= len(text) or text[i] != "{":
        raise Error("analysis.jsonc: not an object")
    end = _value_end(text, i)
    for k, vs, ve, _ in _members(text, i + 1, end - 1, True):
        if k == key:
            return vs, ve
    return None


def _indent_of(text, i):
    ls = text.rfind("\n", 0, i) + 1
    m = re.match(r"[ \t]*", text[ls:i])
    return m.group(0)


def _literal(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float) and v.is_integer():
        return str(int(v))
    return json.dumps(v, ensure_ascii=False)


def _group_text(g):
    return "{ " + ", ".join(f'"{k}": {_literal(g.get(k, ""))}' for k in GROUP_KEYS) + " }"


def _rewrite_container(text, vs, ve, is_object, new, ident, render, same):
    """rewrite the container text[vs:ve] (brackets included) to hold the items new. ident(item): its identity
    (group: the name it had); render(item): its text; same(item, oldValueText): unchanged.
    An unchanged item keeps its text; the comments before an item and the comment after it on its line stay
    with it (the comment keeps its column); a removed item's comments go with it."""
    old = _members(text, vs + 1, ve - 1, is_object)
    pieces, prev = {}, vs + 1
    for k, s, e, es in old:
        j = e
        while j < ve - 1 and text[j] in " \t":
            j += 1
        j = j + 1 if j < ve - 1 and text[j] == "," else e     # past the comma, else right after the value
        k2 = j
        while k2 < ve - 1 and text[k2] in " \t":
            k2 += 1
        trail = ""
        if text.startswith("//", k2):
            nl = text.find("\n", k2)
            nl = ve - 1 if nl < 0 or nl > ve - 1 else nl
            trail, j = text[j:nl], nl
        if is_object:
            who = int(k) if str(k).strip().isdigit() else k
        else:
            try:
                v = jsonc.loads(text[s:e], "<entry>")
                who = v.get("name") if isinstance(v, dict) else None
            except Exception:                        # noqa: BLE001
                who = None
        pieces[who] = {"lead": text[prev:es], "elem": text[es:e], "value": text[s:e], "trail": trail}
        prev = j
    tail = text[prev:ve - 1]
    keyIndent = _indent_of(text, vs)
    elemIndent = _indent_of(text, old[0][3]) if old else keyIndent + "  "
    if new and not old and "\n" not in tail:
        tail = "\n" + keyIndent
    if not new and not tail.strip():
        tail = ""
    out = []
    for n, item in enumerate(new):
        p = pieces.get(ident(item))
        elem = p["elem"] if p is not None and same(item, p["value"]) else render(item)
        lead = p["lead"] if p is not None else "\n" + elemIndent
        trail = p["trail"] if p is not None else ""
        if trail and elem != p["elem"]:
            body = trail.lstrip(" \t")
            trail = " " * max(1, len(p["elem"]) + len(trail) - len(body) - len(elem)) + body
        out.append(lead + elem + ("," if n < len(new) - 1 else "") + trail)
    return text[:vs + 1] + "".join(out) + tail + text[ve - 1:]


def _save_lists(text, conf):
    """runGroups of conf into text (only what changed)"""
    if "runGroups" not in conf:
        return text
    span = _top_value(text, "runGroups")
    if span is None:                                 # add the section before the final }
        end = text.rstrip().rfind("}")
        head = text[:end].rstrip()
        text = head + ("," if not head.endswith("{") else "") + '\n  "runGroups": []\n' + text[end:]
        span = _top_value(text, "runGroups")
    groups = conf["runGroups"]
    check_groups(groups)
    return _rewrite_container(
        text, span[0], span[1], False, groups, ident=lambda g: g.get("_was", g["name"]), render=_group_text,
        same=lambda g, v: _same_json(v, {k: g.get(k, "") for k in GROUP_KEYS}, group=True))


def _same_json(valueText, want, group=False):
    try:
        v = jsonc.loads(valueText, "<entry>")
    except Exception:                                # noqa: BLE001  unparsable = changed
        return False
    if group and isinstance(v, dict):
        if isinstance(v.get("runs"), list):
            v["runs"] = ",".join(str(r) for r in v["runs"])
        v = {k: v.get(k, "") for k in GROUP_KEYS}
    return v == want


def save(repo, conf):
    """write conf (as load() gives; any part may be missing) into working/analysis.jsonc, changing as
    little text as it can: only the values that differ from the file are rewritten, found level by level
    (so ranges.eCal and gates.eCal are told apart). Returns the path."""
    import fileio
    p = path_in(repo)
    text = p.read_text() if p.is_file() else TEMPLATE
    for sec, defs in DEFAULTS.items():
        if sec not in conf:
            continue
        span = _top_value(text, sec)
        if span is None:                             # add the section before the final }
            end = text.rstrip().rfind("}")
            head = text[:end].rstrip()
            text = head + ("," if not head.endswith("{") else "") + f'\n  "{sec}": {{}}\n' + text[end:]
            span = _top_value(text, sec)
        text = _save_object(text, span[0], defs, conf[sec])
    text = _save_lists(text, conf)
    parsed = jsonc.loads(text, str(p))               # never write a file that does not parse
    if not isinstance(parsed, dict):
        raise Error(f"{p}: would not be an object")
    fileio.replace_text(p, text)
    return p


def _save_object(text, vs, defs, want):
    """the object whose { is at text[vs]: each key of defs that want has, set where it differs"""
    for k, d in defs.items():
        if k not in want:
            continue
        v = want[k]
        ve = _value_end(text, vs)
        old = _members(text, vs + 1, ve - 1, True)
        mem = {key: (s, e) for key, s, e, _ in old}
        if k not in mem:
            if old:                                  # add the key last, indented like the others
                ind = _indent_of(text, old[0][3])
                e = old[-1][2]
                j = e
                while j < ve - 1 and text[j] in " \t":
                    j += 1
                hasComma = j < ve - 1 and text[j] == ","
                if hasComma:
                    j += 1
                k2 = j
                while k2 < ve - 1 and text[k2] in " \t":
                    k2 += 1
                if text.startswith("//", k2):        # past the comment after the last value
                    nl = text.find("\n", k2)
                    j = ve - 1 if nl < 0 or nl > ve - 1 else nl
                if not hasComma:                     # the comma takes a space, so a comment keeps its column
                    eat = 1 if text.startswith("  ", e) else 0
                    text, j = text[:e] + "," + text[e + eat:], j + 1 - eat
                text = text[:j] + f'\n{ind}"{k}": {_render(v)}' + text[j:]
            else:                                    # {} -> { "k": v } on its own lines
                ind = _indent_of(text, vs)
                text = text[:vs + 1] + f'\n{ind}  "{k}": {_render(v)}\n{ind}' + text[ve - 1:]
            continue
        s, e = mem[k]
        try:
            old = jsonc.loads(text[s:e], "<value>")
        except Exception:                            # noqa: BLE001
            old = object()
        if _equal(old, v):
            continue
        if isinstance(d, dict) and d and isinstance(v, dict) and text[s] == "{":
            text = _save_object(text, s, d, v)          # ranges, gates: key by key
        elif isinstance(d, dict) and text[s] == "{":                    # recoilCuts: entry by entry
            items = list(v.items())
            text = _rewrite_container(
                text, s, e, True, items, ident=lambda it: it[0],
                render=lambda it: f"{json.dumps(it[0], ensure_ascii=False)}: {_render(it[1])}",
                same=lambda it, vt: _same_json(vt, it[1]))
        else:
            lit = _render(v)
            j = e
            while j < len(text) and text[j] in " \t,":
                j += 1
            pad = text[e:j]
            if text.startswith("//", j):             # the // comment after the value keeps its column
                comma = "," if "," in pad else ""
                pad = comma + " " * max(1, (e - s) + len(pad) - len(comma) - len(lit))
            text = text[:s] + lit + pad + text[j:]
    return text


def _render(v):
    """compact JSON text of a value: [0, 3000], { "binKeV": 100, ... }"""
    if isinstance(v, dict):
        return "{ " + ", ".join(f"{json.dumps(k, ensure_ascii=False)}: {_render(x)}" for k, x in v.items()) + " }" if v else "{}"
    if isinstance(v, list):
        return "[" + ", ".join(_render(x) for x in v) + "]"
    return _literal(v)


def same(a, b):
    """two settings (as load() gives) equal, the order of mappings included (recoilCuts[0] = the main cut;
    Python's == ignores dict order)"""
    return _equal(a, b)


def _equal(a, b):
    if isinstance(a, bool) or isinstance(b, bool):
        return a is b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return float(a) == float(b)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(_equal(x, y) for x, y in zip(a, b))
    if isinstance(a, dict) and isinstance(b, dict):
        return list(a) == list(b) and all(_equal(a[k], b[k]) for k in a)   # order counts: recoilCuts[0] = the main cut
    return a == b
