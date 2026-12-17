"""working/analysis.jsonc: the defaults of `Solaris run` / `monitor` / `cali e`, the choices of the
`Solaris analysis` panel (greatPlan.md 7c), and the run groups (7d). Tracked in git with the
experiment branch (B16). A missing file or a missing key = the built-in default; an unknown key or a wrong
type is an error (the file is edited by hand, and written by the panel).

    {
      "type": "analysis",
      "build":   { "windowNs": 100, "trace": "none", "threads": 0, "jobs": 1 },
      "monitor": { "eTag": "none", "xfxnCorr": true, "xfxneCorr": true, "xScaleCorr": true,
                   "rdtTag": "none", "onlineEverySec": 30 },
      "cali":    { "source": "228Th", "threshold": 0.05 },
      "panel":   { "runs": "", "followLatest": true },
      "runGroups": [ { "name": "good alpha", "runs": "3-9,12,!5", "comment": "228Th" } ]
    }

load() gives runGroups as [{"name", "runs" (a string; an array [1, "3-9"] in the file is joined), "comment"}].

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
                "rdtTag": "none", "onlineEverySec": 30.0},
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
    out = {k: dict(v) for k, v in DEFAULTS.items()}
    out["runGroups"] = []
    return out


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
        bad = set(given) - set(defs)
        if bad:
            raise Error(f'{p}: "{sec}": unknown key(s) ' + ", ".join(sorted(bad)))
        for k, v in given.items():
            want = type(defs[k])
            if want is bool:
                ok = isinstance(v, bool)
            elif want in (int, float):
                ok = isinstance(v, (int, float)) and not isinstance(v, bool)
            else:
                ok = isinstance(v, want)
            if not ok or (want is int and isinstance(v, float) and not v.is_integer()):
                kind = {bool: "true or false", int: "a number", float: "a number"}.get(want, "a string")
                raise Error(f'{p}: "{sec}.{k}" must be {kind}')
            out[sec][k] = int(v) if want is int else v
    b, m = out["build"], out["monitor"]
    if b["trace"] not in TRACE_MODES:
        raise Error(f'{p}: "build.trace" must be one of {", ".join(TRACE_MODES)}')
    if b["threads"] < 0 or b["jobs"] < 1:
        raise Error(f'{p}: "build.threads" must be >= 0 (0 = all cores), "build.jobs" >= 1')
    for k in ("eTag", "rdtTag"):
        if not m[k] or any(c in m[k] for c in " ,/\\\"'"):
            raise Error(f'{p}: "monitor.{k}" must be "none" or a tag (correction_<e|rdt>_<tag>.dat), '
                        f'without spaces, commas, quotes or /')
    if not m["onlineEverySec"] > 0:
        raise Error(f'{p}: "monitor.onlineEverySec" must be > 0')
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
    "rdtTag": "none",       // recoil gain match correction_rdt_<rdtTag>.dat; "none" = raw
    "onlineEverySec": 30    // --online: download + rebuild the current run every N s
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
    little text as it can. Returns the path."""
    import fileio
    p = path_in(repo)
    text = p.read_text() if p.is_file() else TEMPLATE
    for sec, defs in DEFAULTS.items():
        if sec not in conf:
            continue
        span = _top_value(text, sec)
        for k in defs:
            v = _literal(conf[sec].get(k, defs[k]))
            pat = re.compile(r'("' + re.escape(k) + r'"\s*:\s*)("(?:[^"\\]|\\.)*"|true|false|-?[0-9.eE+-]+)'
                             r'(,?)([ \t]*)')
            m = pat.search(text, span[0], span[1]) if span else None
            if m:                                    # the // comment after the value keeps its column
                pad = m.group(4)
                if text.startswith("//", m.end()):
                    pad = " " * max(1, len(m.group(2)) + len(pad) - len(v))
                text = text[:m.start()] + m.group(1) + v + m.group(3) + pad + text[m.end():]
            elif span:                               # add the key at the start of its section
                text = text[:span[0] + 1] + f'\n    "{k}": {v},' + text[span[0] + 1:]
            else:                                    # add the section before the final }
                end = text.rstrip().rfind("}")
                body = ", ".join(f'"{kk}": {_literal(conf[sec].get(kk, dd))}' for kk, dd in defs.items())
                head = text[:end].rstrip()
                text = head + ("," if not head.endswith("{") else "") + f'\n  "{sec}": {{ {body} }}\n' + text[end:]
            span = _top_value(text, sec)
    text = _save_lists(text, conf)
    parsed = jsonc.loads(text, str(p))               # never write a file that does not parse
    if not isinstance(parsed, dict):
        raise Error(f"{p}: would not be an object")
    fileio.replace_text(p, text)
    return p
