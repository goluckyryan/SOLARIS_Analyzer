"""expInfo.jsonc: the experiment's name, its last run and its elog ID (greatPlan.md Phase 4).

The DAQ (SOLARIS_DAQ `ExpInfo.h`) writes it to <rawDataPath>/expInfo.jsonc, reached from here as
data_raw/expInfo.jsonc. It replaces expName.sh.

    // SOLARIS experiment info, written by the DAQ: only the values change; comments and other keys stay.
    {
      "type": "expInfo",
      "expName": "32Si_dp",
      "runID": 42,
      "elogID": 1234
    }

    import expinfo
    info = expinfo.load("data_raw/expInfo.jsonc")      # {"expName": ..., "runID": ..., "elogID": ...}
    expinfo.write(path, expName="32Si_dp", runID=43, elogID=1234)

Writes edit only the values, as text: other keys, their order, spacing and comments stay byte for byte;
a missing key goes before the closing '}'; a missing file is written whole; the replacement is atomic.
These rules, with identical results, are those of ExpInfo.h; tests/expinfo compares the two.
Standard library only (plus cleopatra/jsonc.py and fileio.py).
"""
import json
import shlex
from pathlib import Path

import fileio
import jsonc

FILE_NAME = "expInfo.jsonc"
HEADER = "// SOLARIS experiment info, written by the DAQ: only the values change; comments and other keys stay.\n"
FIELDS = ("expName", "runID", "elogID")


class Error(ValueError):
    pass


# ------------------------------------------------------------------ text helpers (as ExpInfo.h detail::)
_WS = " \t\n\r"


def _blank(t):
    """(comments -> spaces with line breaks kept, [block comment ranges], closed); positions unchanged."""
    out, blocks, n, i, closed = list(t), [], len(t), 0, True
    if n and t[0] == "\ufeff":
        out[0] = " "
        i = 1
    while i < n:
        c = t[i]
        if c == '"':
            i += 1
            while i < n and t[i] != '"' and t[i] != "\n":
                i += 2 if t[i] == "\\" else 1
            i += 1
        elif t.startswith("//", i):
            while i < n and t[i] != "\n":
                if t[i] != "\r":
                    out[i] = " "
                i += 1
        elif t.startswith("/*", i):
            j = t.find("*/", i + 2)
            if j < 0:
                j, closed = n, False
            else:
                j += 2
            for k in range(i, j):
                if t[k] not in "\n\r":
                    out[k] = " "
            blocks.append((i, j))
            i = j
        else:
            i += 1
    return "".join(out), blocks, closed


def _skip_value(s, i):
    n = len(s)
    if i >= n:
        return -1
    c = s[i]
    if c == '"':
        i += 1
        while i < n and s[i] != '"':
            if s[i] == "\n":
                return -1
            i += 2 if s[i] == "\\" else 1
        return i + 1 if i < n else -1
    if c in "{[":
        depth = 0
        while i < n:
            d = s[i]
            if d == '"':
                i = _skip_value(s, i)
                if i < 0:
                    return -1
                continue
            if d in "{[":
                depth += 1
            if d in "}]":
                depth -= 1
                if depth == 0:
                    return i + 1
            i += 1
        return -1
    j = i
    while j < n and s[j] not in _WS + ",}]":
        j += 1
    return j if j > i else -1


def _parse_top(visible):
    """(ok, open, close, [(key, key start, value start, value end)]) of the top-level object."""
    n, i, members = len(visible), 0, []
    fail = (False, -1, -1, members)

    def ws(i):
        while i < n and visible[i] in _WS:
            i += 1
        return i
    i = ws(i)
    if i >= n or visible[i] != "{":
        return fail
    open_, i = i, i + 1
    while True:
        i = ws(i)
        if i >= n:
            return fail
        if visible[i] == "}":
            close, i = i, i + 1
            break
        if visible[i] != '"':
            return fail
        ks = i
        ke = _skip_value(visible, i)
        if ke < 0:
            return fail
        try:
            key = json.loads(visible[ks:ke])
        except ValueError:
            return fail
        i = ws(ke)
        if i >= n or visible[i] != ":":
            return fail
        i = ws(i + 1)
        vs, ve = i, _skip_value(visible, i)
        if ve < 0:
            return fail
        members.append((key, ks, vs, ve))
        i = ws(ve)
        if i < n and visible[i] == ",":
            i += 1
            continue
        if i < n and visible[i] == "}":
            close, i = i, i + 1
            break
        return fail
    return ws(i) == n, open_, close, members


def _line_start(t, pos):
    return t.rfind("\n", 0, pos) + 1


def _indent_of(t, pos):
    ls = j = _line_start(t, pos)
    while j < len(t) and t[j] in " \t":
        j += 1
    return t[ls:j]


def quote(s):
    return json.dumps(s, ensure_ascii=False)


def set_value(text, key, literal):
    """text with the top-level `key` set to `literal` (JSON text): replaced where it is, or added as the
    last member (own line, indentation of the last member; same line for a one-line object; a trailing
    comma style kept). Raises Error when the text is not one JSONC object."""
    visible, blocks, closed = _blank(text)
    ok, open_, close, members = _parse_top(visible)
    if not closed or not ok:
        raise Error("not a JSONC object")
    for k, _, vs, ve in members:
        if k == key:
            return text[:vs] + literal + text[ve:]
    member = quote(key) + ": " + literal
    p = close - 1
    while p > open_ and visible[p] in _WS:
        p -= 1
    if p == open_:
        return text[:open_ + 1] + "\n  " + member + "\n" + text[close:]
    trailing = visible[p] == ","
    last_ks = members[-1][1]
    if _line_start(text, last_ks) == _line_start(text, open_):
        return text[:p + 1] + (" " + member + "," if trailing else ", " + member) + text[p + 1:]
    t = text
    if not trailing:
        t = t[:p + 1] + "," + t[p + 1:]
        close += 1
        blocks = [(a + 1, b + 1) if a > p else (a, b) for a, b in blocks]
    line = _indent_of(t, last_ks) + member + ("," if trailing else "")
    eol = p + 1
    while True:
        eol = t.find("\n", eol)
        if eol < 0 or eol >= close:
            break
        inside = next((b for a, b in blocks if a < eol < b), None)
        if inside is None:
            break
        eol = inside
    if 0 <= eol < close:
        crlf = eol > 0 and t[eol - 1] == "\r"
        cut = eol - 1 if crlf else eol
        return t[:cut] + ("\r\n" if crlf else "\n") + line + t[cut:]
    return t[:close] + "\n" + line + "\n" + t[close:]


# ------------------------------------------------------------------ read / write
def fresh(expName, runID=-1, elogID=0):
    return (HEADER + "{\n"
            '  "type": "expInfo",\n'
            f'  "expName": {quote(expName)},\n'
            f'  "runID": {int(runID)},\n'
            f'  "elogID": {int(elogID)}\n'
            "}\n")


def _is_int(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and float(v).is_integer()


def parse(text, source="expInfo.jsonc"):
    """{"expName", "runID", "elogID"} from expInfo text; jsonc.Error / Error on bad content.
    Rules: one object, no duplicate keys, "type": "expInfo", expName a string, runID and elogID
    integers. Other keys are allowed and ignored."""
    d = jsonc.loads(text, source)
    if not isinstance(d, dict):
        raise Error(f"{source}: not a JSON object")
    if d.get("type") != "expInfo":
        raise Error(f'{source}: "type" must be "expInfo"')
    if not isinstance(d.get("expName"), str):
        raise Error(f'{source}: "expName" must be a string')
    for k in ("runID", "elogID"):
        if not _is_int(d.get(k)):
            raise Error(f'{source}: "{k}" must be an integer')
    return {"expName": d["expName"], "runID": int(d["runID"]), "elogID": int(d["elogID"])}


def load(path):
    path = Path(path)
    return parse(path.read_text(encoding="utf-8"), str(path))


def updated(old, expName, runID, elogID):
    """The new file text: old with type, expName, runID, elogID set (fresh() when old is None). A key
    already holding the wanted value is left as written. Raises Error when old is not a JSONC object or
    has another "type"."""
    if old is None:
        return fresh(expName, runID, elogID)
    t = old
    for key, want in (("type", "expInfo"), ("expName", expName), ("runID", int(runID)), ("elogID", int(elogID))):
        try:
            d = jsonc.loads(t)
        except jsonc.Error:
            d = None
        if not isinstance(d, dict):
            raise Error("not a JSONC object")
        cur = d.get(key, None) if key in d else _MISSING
        if key == "type" and cur is not _MISSING and cur != "expInfo":
            raise Error('"type" is not "expInfo"')
        if isinstance(want, str):
            same = isinstance(cur, str) and cur == want
        else:
            same = cur is not _MISSING and _is_num(cur) and float(cur) == float(want)
        if same:
            continue
        t = set_value(t, key, quote(want) if isinstance(want, str) else str(want))
    return t


_MISSING = object()


def _is_num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def write(path, expName, runID, elogID):
    """Write the three fields: field-level when the file exists, whole when not, atomically; the file is
    not touched when nothing changes. Returns True when it was written."""
    path = Path(path)
    old = path.read_text(encoding="utf-8") if path.exists() else None
    text = updated(old, expName, runID, elogID)
    if text == old:
        return False
    fileio.replace_text(path, text)
    return True


def update(path, **fields):
    """write() with only some fields given; the others keep their value in the file (defaults
    runID -1, elogID 0 for a new file, which needs expName)."""
    unknown = set(fields) - set(FIELDS)
    if unknown:
        raise TypeError("unknown expInfo field(s): " + ", ".join(sorted(unknown)))
    path = Path(path)
    cur = load(path) if path.exists() else {"runID": -1, "elogID": 0}
    cur.update(fields)
    if "expName" not in cur:
        raise Error(f"{path}: a new expInfo needs expName")
    return write(path, cur["expName"], cur["runID"], cur["elogID"])


def shell(info):
    """The fields as shell assignments (for `eval` in the old Process_* scripts until Phase 2)."""
    return "\n".join(f"{k}={shlex.quote(str(info[k]))}" for k in FIELDS)
