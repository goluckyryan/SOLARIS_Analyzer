"""The run syntax of the Runs field, the CLI and analysis.jsonc's runGroups (greatPlan 7d). Standard library only.

    42            a run                       40-45         a range
    last          the run being recorded      @name         a run group (analysis.jsonc "runGroups")
    !42  !40-45  !@name   leave out (also ^42: bash expands ! on the command line unless quoted)

Items are separated by commas or spaces (a comma inside brackets is part of a name: "@16N(d,p) runs"). Everything left out is removed after everything included, so the
order does not matter: "30-60,!45" = "!45 30-60". A group's own runs cannot name a group or 'last'.
@name: the name as written (case does not matter), else a unique start of it; a name may hold spaces, so
"@good alpha, 70" is the group "good alpha" and run 70, and "@alpha 70-72" (no such name) is the group
whose name starts with "alpha", then 70-72.
"""
import re

MAX_RANGE = 10000


class Error(ValueError):
    pass


def _balanced(s):
    depth = 0
    for c in s:
        depth += c in "([{"
        depth -= c in ")]}"
        if depth < 0:
            return False
    return depth == 0


def _split(text):
    """split at the commas outside brackets"""
    out, depth, cur = [], 0, []
    for c in text:
        if c in "([{":
            depth += 1
        elif c in ")]}":
            depth = max(0, depth - 1)
        if c == "," and depth == 0:
            out.append("".join(cur))
            cur = []
        else:
            cur.append(c)
    out.append("".join(cur))
    return out


def check_name(name):
    """a group name: not empty, brackets balanced, a comma only inside brackets ("16N(d,p) production"),
    does not start with @ ! ^ or a space"""
    if not isinstance(name, str) or not name.strip():
        return "a group name cannot be empty"
    if name != name.strip():
        return f"group name {name!r}: no spaces at the start or end"
    if not _balanced(name):
        return f"group name {name!r}: brackets not balanced"
    if len(_split(name)) > 1:
        return f"group name {name!r}: a comma only inside brackets, like 16N(d,p)"
    if name[0] in "@!^":
        return f"group name {name!r}: cannot start with {name[0]}"
    return ""


def find_group(groups, key):
    """the group (dict with "name") for @key: the exact name (case does not matter), else the one name that
    starts with key. Raises Error (no such group / several)."""
    k = key.strip().lower()
    for g in groups:
        if g["name"].lower() == k:
            return g
    hits = [g for g in groups if g["name"].lower().startswith(k)]
    if len(hits) == 1:
        return hits[0]
    if not hits:
        names = ", ".join(g["name"] for g in groups) or "none in analysis.jsonc"
        raise Error(f"@{key}: no such run group (groups: {names})")
    raise Error(f"@{key}: several groups start so: " + ", ".join(g["name"] for g in hits))


def _items(text):
    """split into items: commas always; spaces too, except inside an @name (see the module doc)"""
    out = []
    for seg in _split(text):
        seg = seg.strip()
        if not seg:
            continue
        neg = ""
        if seg[0] in "!^":
            neg, seg = "!", seg[1:].lstrip()
        if seg.startswith("@"):
            out.append((neg, seg))                   # the whole segment; _resolve splits it when needed
            continue
        words = seg.split()
        out.append((neg, words[0]))
        out += [("", w) for w in words[1:]]
    return out


def parse(text, last=None, groups=None, in_group=False):
    """text -> sorted unique runs. last: the run being recorded (None/negative: 'last' is an error).
    groups: the run groups [{"name", "runs", ...}] (None: @ is an error). in_group: the text is a group's own
    runs (no @, no 'last')."""
    if isinstance(text, (list, tuple)):
        text = ",".join(str(t) for t in text)
    plus, minus = set(), set()
    pending = list(_items(text))
    while pending:
        neg, tok = pending.pop(0)
        dest = minus if neg else plus
        if tok.startswith("^") or tok.startswith("!"):
            raise Error(f"{tok!r}: one ! or ^ is enough")
        if tok.startswith("@"):
            if in_group:
                raise Error(f"{tok}: a group's runs cannot name a group")
            if groups is None:
                raise Error(f"{tok}: no run groups here")
            name = tok[1:].strip()
            try:
                g = find_group(groups, name)
            except Error:
                first, _, rest = name.partition(" ")
                if not rest:
                    raise
                g = find_group(groups, first)        # "@alpha 70-72": the group, then the rest as items
                pending = [("", w) for w in rest.split()] + pending
            dest.update(parse(g["runs"], in_group=True))
            continue
        if tok == "last":
            if in_group:
                raise Error("'last' cannot be in a group")
            if last is None or last < 0:
                raise Error("'last': no run yet (expInfo.jsonc runID < 0, or no expInfo.jsonc)")
            dest.add(last)
            continue
        m = re.fullmatch(r"(\d+)(?:-(\d+))?", tok)
        if not m:
            raise Error(f"not a run, range, 'last', @group or !…: {tok!r}")
        a, b = int(m.group(1)), int(m.group(2) or m.group(1))
        if b < a:
            raise Error(f"range {tok}: the end is before the start")
        if b - a > MAX_RANGE:
            raise Error(f"range {tok}: more than {MAX_RANGE} runs")
        dest.update(range(a, b + 1))
    return sorted(plus - minus)


def range_string(runs):
    """[3,4,5,9] -> "3-5,9" """
    out, runs = [], sorted(set(runs))
    i = 0
    while i < len(runs):
        j = i
        while j + 1 < len(runs) and runs[j + 1] == runs[j] + 1:
            j += 1
        out.append(str(runs[i]) if i == j else f"{runs[i]}-{runs[j]}")
        i = j + 1
    return ",".join(out)


def group_names(text):
    """the names after @ in text as written (for the record in mon_*.root); "" when none"""
    return [seg.strip().lstrip("!^").strip()[1:].strip() for seg in _split(str(text))
            if seg.strip().lstrip("!^").strip().startswith("@")]
