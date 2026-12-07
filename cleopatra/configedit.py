"""Edit config.jsonc as TEXT, so comments and layout are kept (used by SolSim and `Solaris`).

    import configedit
    text = configedit.set_value(text, "config.jsonc", ["simulation", "events"], "50000")
    text, report = configedit.write_levels(text, "config.jsonc", 0, [(0.0, "3/2+"), (1.01, "1/2+")])

set_value replaces one value where it is; write_levels makes a reaction's "levels" hold a given set
of excitation energies (rows you typed stay as written); append_reaction / write_design add reactions
and write a SolSim design back. Every result is checked to be a valid config. Standard library only.
"""
import datetime
import json
import re

import configcheck
import jsonc
import nucdata

# ------------------------------------------------------------------ where values are in the text
class Node:
    def __init__(self, kind, start, end, children=None):
        self.kind, self.start, self.end, self.children = kind, start, end, children   # end: one past the last char


def _span_tree(stripped):
    """Spans of every value in JSON text whose comments are already blanked (jsonc.strip keeps positions)."""
    n = len(stripped)

    def ws(i):
        while i < n and stripped[i] in " \t\r\n":
            i += 1
        return i

    def value(i):
        i = ws(i)
        c = stripped[i]
        if c == "{":
            kids, j = {}, ws(i + 1)
            while stripped[j] != "}":
                k, j = string(j)
                j = ws(j)
                assert stripped[j] == ":"
                v, j = value(j + 1)
                kids[k] = v
                j = ws(j)
                if stripped[j] == ",":
                    j = ws(j + 1)
            return Node("object", i, j + 1, kids), j + 1
        if c == "[":
            kids, j = [], ws(i + 1)
            while stripped[j] != "]":
                v, j = value(j)
                kids.append(v)
                j = ws(j)
                if stripped[j] == ",":
                    j = ws(j + 1)
            return Node("array", i, j + 1, kids), j + 1
        if c == '"':
            _, j = string(i)
            return Node("string", i, j), j
        m = re.compile(r"-?\d+(\.\d+)?([eE][+-]?\d+)?|true|false|null").match(stripped, i)
        assert m, f"unexpected character at {i}"
        return Node("scalar", i, m.end()), m.end()

    def string(i):
        assert stripped[i] == '"'
        j = i + 1
        while stripped[j] != '"':
            j += 2 if stripped[j] == "\\" else 1
        return stripped[i + 1:j], j + 1

    root, _ = value(0)
    return root


def _levels_node(text, source, i):
    stripped = jsonc.strip(text, source)
    root = _span_tree(stripped)
    rx = root.children["reactions"].children[i]
    lv = rx.children.get("levels")
    return stripped, lv


def _blank_comments(text):
    """Comments -> spaces, everything else (including trailing commas) kept, positions preserved.
    jsonc.strip also removes trailing commas, which would hide a comma that is really in the file."""
    out, i, n = list(text), 0, len(text)
    while i < n:
        c = text[i]
        if c == '"':
            i += 1
            while i < n and text[i] != '"':
                i += 2 if text[i] == "\\" else 1
            i += 1
        elif text.startswith("//", i):
            while i < n and text[i] != "\n":
                out[i] = " "
                i += 1
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            for k in range(i, j):
                if out[k] not in "\r\n":
                    out[k] = " "
            i = j
        else:
            i += 1
    return "".join(out)


def _line_start(text, pos):
    return text.rfind("\n", 0, pos) + 1


def _indent_of(text, pos):
    ls = _line_start(text, pos)
    m = re.match(r"[ \t]*", text[ls:])
    return m.group(0)


def set_value(text, source, keys, literal, add=False):
    """Replace one value in the text, e.g. set_value(t, f, ["simulation", "events"], "50000"); an int key
    indexes a list (["detectors", "arrays", 0, "firstPos_mm"]). Everything else, comments included, stays
    as written. add=True: a missing last key of an object is inserted (first in that object)."""
    node = _span_tree(jsonc.strip(text, source))
    for n, k in enumerate(keys):
        if node.kind == "object" and isinstance(k, str) and k in node.children:
            node = node.children[k]
        elif node.kind == "array" and isinstance(k, int) and 0 <= k < len(node.children):
            node = node.children[k]
        elif add and n == len(keys) - 1 and node.kind == "object" and isinstance(k, str):
            visible = _blank_comments(text)
            j = node.start + 1
            while j < node.end - 1 and visible[j] in " \t\r\n":
                j += 1
            empty = visible[j] == "}"
            if empty:
                return text[:node.start + 1] + f' "{k}": {literal} ' + text[node.start + 1:]
            ind = _indent_of(text, j) if text[_line_start(text, j):j].strip() == "" else ""
            sep = ("\n" + ind) if ind else " "
            return text[:j] + f'"{k}": {literal},' + sep + text[j:]
        else:
            raise jsonc.Error(source, 0, 0, ".".join(map(str, keys)) + ": not found")
    return text[:node.start] + literal + text[node.end:]


def delete_key(text, source, keys):
    """Remove one member of an object, e.g. delete_key(t, f, ["detectors", "elum", "radius_mm"]): its line
    (comment included) when it is alone on it, else just the member; a comma left before a closing brace
    goes too. A missing key: text unchanged."""
    node = _span_tree(jsonc.strip(text, source))
    for k in keys[:-1]:
        if node.kind == "object" and isinstance(k, str) and k in node.children:
            node = node.children[k]
        elif node.kind == "array" and isinstance(k, int) and 0 <= k < len(node.children):
            node = node.children[k]
        else:
            return text
    if node.kind != "object" or keys[-1] not in node.children:
        return text
    val = node.children[keys[-1]]
    visible = _blank_comments(text)
    start = visible.rfind(f'"{keys[-1]}"', node.start, val.start)
    j = val.end
    while j < node.end - 1 and visible[j] in " \t":
        j += 1
    comma = visible[j] == ","
    end = j + 1 if comma else val.end
    ls = _line_start(text, start)
    le = text.find("\n", end)
    le = len(text) if le < 0 else le
    alone = text[ls:start].strip() == "" and visible[end:le].strip() == ""
    if alone:
        start, end = ls, min(le + 1, len(text))
    else:
        while end < len(text) and text[end] in " \t":
            end += 1
        if end == len(text) or text[end] in "\r\n":   # nothing after it on the line: no trailing blanks
            while start > ls and text[start - 1] in " \t":
                start -= 1
    if not comma:                          # the last member: drop the comma before it
        i = start - 1
        while i > node.start and visible[i] in " \t\r\n":
            i -= 1
        if visible[i] == ",":
            text = text[:i] + text[i + 1:]
            start, end = start - 1, end - 1
    return text[:start] + text[end:]


def literal(v):
    """A JSON value as config.jsonc text (whole floats keep one decimal, like the template)."""
    if isinstance(v, bool) or v is None or isinstance(v, str):
        return json.dumps(v)
    if isinstance(v, float):
        return _fmt(v) if abs(v) < 1e6 else repr(v)
    if isinstance(v, int):
        return str(v)
    if isinstance(v, list):
        return "[" + ", ".join(literal(x) for x in v) + "]"
    if isinstance(v, dict):
        return "{ " + ", ".join(f'"{k}": {literal(x)}' for k, x in v.items()) + " }"
    raise TypeError(type(v))


def _fmt(x):
    s = f"{x:.4f}".rstrip("0").rstrip(".")
    return s if "." in s else s + ".0"


def write_levels(text, source, i, wanted, note="SolSim", today=None):
    """Make reactions[i].levels hold exactly the excitation energies in
    wanted = [(Ex_MeV, jp_or_""), ...] or [(Ex_MeV, jp, width_MeV_or_None), ...].

    Rows whose Ex is in wanted (within 1 keV) stay as written (their xsec, SF and comments; their sigma
    too, unless a width is given that differs: then only that number is replaced); rows whose Ex is not
    are removed (with their line, when the row is alone on it); the new Ex are appended as
    [Ex, 1.0, 1.0, width] with a comment "// <jp> (<note>, <date>)". sigma is the natural width of the
    state: 0 unless given (bound states are 0; an unbound state's width is the user's).
    Returns (new_text, {"kept": [...], "added": [...], "removed": [...], "width": [...]}). Checked."""
    cfg = configcheck.load_text(text, source, allow_empty_levels=True)
    R = cfg.reactions[i]
    wanted = [tuple(w) + (None,) * (3 - len(w)) for w in wanted]
    widths = []
    for k, row in enumerate(R.levels):              # width changes of kept rows: replace the number only
        w = next((x for x in wanted if abs(x[0] - row[0]) < 0.001), None)
        if w is not None and w[2] is not None and abs(w[2] - row[3]) > 1e-9:
            text = set_value(text, source, ["reactions", i, "levels", k, 3], _fmt(w[2]))
            widths.append(row[0])
    today = today or datetime.date.today().isoformat()
    _, lv = _levels_node(text, source, i)
    if lv is None:
        raise jsonc.Error(source, 0, 0, f'reactions[{i}]: add "levels": [ ] to {R.name} first')
    want = sorted(wanted, key=lambda w: w[0])
    have = [row[0] for row in R.levels]
    near = lambda a, b: abs(a - b) < 0.001                                    # noqa: E731
    remove = [k for k, e in enumerate(have) if not any(near(e, w[0]) for w in want)]
    add = [w for w in want if not any(near(w[0], e) for e in have)]
    report = {"kept": [e for k, e in enumerate(have) if k not in remove], "removed": [have[k] for k in remove],
              "added": [w[0] for w in add], "width": widths}

    # remove rows, last first so earlier positions stay valid
    visible = _blank_comments(text)
    for k in reversed(remove):
        node = lv.children[k]
        a, b = node.start, node.end
        j = b
        while j < len(visible) and visible[j] in " \t":
            j += 1
        if j < len(visible) and visible[j] == ",":
            b = j + 1
        ls = _line_start(text, a)
        le = text.find("\n", b)
        le = len(text) if le < 0 else le
        if visible[ls:a].strip() == "" and visible[b:le].strip() == "":     # alone on its line: drop the line
            text = text[:ls] + text[le + 1:]
        else:
            text = text[:a] + text[b:]
        visible = _blank_comments(text)
    if remove:
        _, lv = _levels_node(text, source, i)
        # a trailing comma left before "]" is fine in JSONC; nothing else to fix

    if add:
        visible = _blank_comments(text)
        close = lv.end - 1
        last = close - 1
        while last > lv.start and visible[last] in " \t\r\n":
            last -= 1
        if visible[last] not in "[,":
            text = text[:last + 1] + "," + text[last + 1:]
            close += 1
        open_indent = _indent_of(text, lv.start)
        own_line = text[_line_start(text, close):close].strip() == ""
        row_indent = _indent_of(text, lv.children[0].start) if lv.children else open_indent + "  "
        if row_indent == open_indent:
            row_indent = open_indent + "  "
        lines = []
        for k, (ex, jp, width) in enumerate(add):
            comma = "," if k < len(add) - 1 else ""
            row = f"[ {_fmt(ex)}, 1.0, 1.0, {_fmt(width or 0.0)} ]{comma}"
            lines.append(f"{row_indent}{row:<34s} // {jp or '?'} ({note}, {today})")
        block = "\n".join(lines) + "\n"
        if own_line:
            at = _line_start(text, close)
            text = text[:at] + block + text[at:]
        else:
            text = text[:close] + "\n" + block + open_indent + text[close:]

    configcheck.load_text(text, source, allow_empty_levels=True)
    return text, report


def append_reaction(text, source, reaction, level_notes=None, note="SolSim", today=None):
    """Append a reaction object (a dict: light, enabled, side, weight, levels [[Ex, xsec, SF, sigma], ...],
    optional others) to "reactions". level_notes: a comment per level row (e.g. its Jpi)."""
    today = today or datetime.date.today().isoformat()
    root = _span_tree(jsonc.strip(text, source))
    rx = root.children.get("reactions") if root.kind == "object" else None
    if rx is None or rx.kind != "array":
        raise jsonc.Error(source, 0, 0, 'reactions: not found (a config needs "reactions": [ ... ])')
    visible = _blank_comments(text)
    close = rx.end - 1
    last = close - 1
    while last > rx.start and visible[last] in " \t\r\n":
        last -= 1
    if visible[last] not in "[,":
        text = text[:last + 1] + "," + text[last + 1:]
        close += 1
    open_indent = _indent_of(text, rx.start)
    ind = _indent_of(text, rx.children[0].start) if rx.children else open_indent + "  "
    if ind == open_indent:
        ind = open_indent + "  "
    i2 = ind + "  "
    lines = [ind + "{" + f"                                      // added by {note}, {today}"]
    keys = [k for k in reaction if k != "levels"]
    for k in keys:
        lines.append(f'{i2}"{k}": {literal(reaction[k])},')
    lines.append(f'{i2}"levels": [')
    rows = reaction.get("levels", [])
    for n, row in enumerate(rows):
        comma = "," if n < len(rows) - 1 else ""
        r = "[ " + ", ".join(_fmt(float(x)) for x in row) + " ]" + comma
        c = (level_notes or [""] * len(rows))[n]
        lines.append((f"{i2}  {r:<32s} // {c}" if c else f"{i2}  {r}"))
    lines.append(f"{i2}]")
    lines.append(ind + "}")
    block = "\n".join(lines) + "\n"
    own_line = text[_line_start(text, close):close].strip() == ""
    if own_line:
        at = _line_start(text, close)
        text = text[:at] + block + text[at:]
    else:
        text = text[:close] + "\n" + block + open_indent + text[close:]
    return text


def design_changes(old, new, path=()):
    """[(key path, new value)] where the parsed config new differs from old (dicts recursively, lists of
    objects element by element over the common length, other lists / values whole). Keys only in old
    are not reported (nothing is deleted); extra list elements are not either (see write_design)."""
    out = []
    if isinstance(old, dict) and isinstance(new, dict):
        for k, v in new.items():
            if k not in old:
                out.append((path + (k,), v))
            else:
                out += design_changes(old[k], v, path + (k,))
    elif isinstance(old, list) and isinstance(new, list) and old and all(isinstance(x, dict) for x in old + new):
        for i in range(min(len(old), len(new))):
            out += design_changes(old[i], new[i], path + (i,))
    elif old != new or type(old) is bool and type(new) is not bool:
        out.append((path, new))
    return out


def write_design(text, source, design, levels=None, notes=None, note="SolSim"):
    """Write a design (a parsed config dict, edited) into config.jsonc text, keeping everything else.

    - every changed value (design_changes against the text's own config) is replaced where it is;
    - reactions beyond the text's are appended (append_reaction);
    - levels: {reaction index: [(Ex, note[, width]), ...]} replaces those reactions' "levels" (write_levels
      for the existing ones, the rows of the appended ones; width = natural width, default 0).
      Returns (new_text, report)."""
    old = jsonc.loads(text, source)
    report = {"values": [], "reactions_added": [], "levels": {}}
    n_old = len(old.get("reactions", []))
    for path, v in design_changes(old, design):
        if path and path[-1] == "levels":
            continue                                    # levels: below
        text = set_value(text, source, list(path), literal(v), add=True)
        report["values"].append(".".join(f"[{p}]" if isinstance(p, int) else p for p in path).replace(".[", "["))
    levels = levels or {}
    for i, R in enumerate(design.get("reactions", [])[n_old:], start=n_old):
        R = dict(R)
        lv = levels.get(i)
        if lv is not None:
            lv = sorted((tuple(w) + (None,) * (3 - len(w)) for w in lv), key=lambda w: w[0])
            R["levels"] = [[w[0], 1.0, 1.0, w[2] or 0.0] for w in lv]
            nt = [w[1] for w in lv]
        else:
            nt = None
        text = append_reaction(text, source, R, nt, note=note)
        report["reactions_added"].append(R.get("light"))
    for i, lv in levels.items():
        if i < n_old:
            text, rep = write_levels(text, source, i, lv, note=note)
            if rep["added"] or rep["removed"] or rep["width"]:
                report["levels"][i] = rep
    configcheck.load_text(text, source)
    return text, report
