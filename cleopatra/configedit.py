"""Edit config.jsonc as TEXT, so comments and layout are kept (`solaris config fetch-iaea`).

    import configedit
    new_text, report = configedit.fetch_iaea(text, "config.jsonc")

For every reaction with an "iaea" block, the matching IAEA levels of its heavy recoil are written into
its "levels" as rows tagged with a trailing "// IAEA <Jpi>" comment, under a "// IAEA levels ..."
header line. Running it again first removes the rows and header it added before (recognised by those
comments), so it can be repeated after changing the filter or maxEx. Rows you typed yourself are never
touched; an IAEA level within 1 keV of one of your rows is skipped, so a state is not listed twice.
Standard library only.
"""
import datetime
import re

import configcheck
import jsonc
import nucdata

MARK = "// IAEA"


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


def _remove_tagged(text, source, i):
    """Remove the lines of reactions[i].levels that a previous fetch added."""
    _, lv = _levels_node(text, source, i)
    inner_start, inner_end = lv.start + 1, lv.end - 1
    body = text[inner_start:inner_end]
    kept, removed = [], 0
    for line in body.splitlines(keepends=True):
        code = line.split("//", 1)[0] if "//" in line else line
        comment = line[len(code):].strip()
        if comment.startswith(MARK):
            removed += 1
            continue
        kept.append(line)
    return text[:inner_start] + "".join(kept) + text[inner_end:], removed


def set_value(text, source, keys, literal):
    """Replace one value in the text, e.g. set_value(t, f, ["simulation", "events"], "50000").
    Everything else, comments included, stays as written."""
    node = _span_tree(jsonc.strip(text, source))
    for k in keys:
        if node.kind != "object" or k not in node.children:
            raise jsonc.Error(source, 0, 0, ".".join(keys) + ": not found")
        node = node.children[k]
    return text[:node.start] + literal + text[node.end:]


def _fmt(x):
    s = f"{x:.4f}".rstrip("0").rstrip(".")
    return s if "." in s else s + ".0"


def fetch_iaea(text, source, refresh=False, offline=False, today=None, log=print, cache=None):
    """Return (new_text, report) with IAEA rows (re)written for every reaction that has an "iaea" block.
    cache: folder of the IAEA answers; default nucdata.cache_dir(source), i.e. "iaea" next to the file."""
    cfg = configcheck.load_text(text, source, allow_empty_levels=True)
    mt = nucdata.MassTable()
    today = today or datetime.date.today().isoformat()
    report = []

    for R in cfg.reactions:
        if R.iaea is None:
            continue
        i = R.index
        _, lv = _levels_node(text, source, i)
        if lv is None:
            raise jsonc.Error(source, 0, 0, f'reactions[{i}]: add "levels": [ ] to {R.name} first; fetch-iaea fills it')

        text, n_removed = _remove_tagged(text, source, i)
        manual = [row[0] for row in configcheck.load_text(text, source, allow_empty_levels=True).reactions[i].levels]

        info = {}
        all_levels = nucdata.iaea_levels(R.heavyA, R.heavyZ, mt, refresh=refresh, offline=offline,
                                         cache=cache or nucdata.cache_dir(source), info=info)
        picked = nucdata.filter_levels(all_levels, R.iaea["filter"], R.iaea["maxEx"])
        rows, skipped = [], []
        for L in picked:
            if any(abs(L.Ex - e) < 0.001 for e in manual):
                skipped.append(L)
                continue
            rows.append(L)

        report.append({"reaction": R.name, "heavy": mt.name(R.heavyA, R.heavyZ), "found": len(all_levels),
                       "added": rows, "skipped": skipped, "removed": n_removed,
                       "cache": info["path"], "fetched": info["fetched"]})
        if not rows:
            continue

        # insert before the closing ] of "levels"
        _, lv = _levels_node(text, source, i)
        visible = _blank_comments(text)                        # commas kept, unlike jsonc.strip
        close = lv.end - 1
        last = close - 1
        while last > lv.start and visible[last] in " \t\r\n":
            last -= 1
        if visible[last] not in "[,":                         # a row is there without a trailing comma
            text = text[:last + 1] + "," + text[last + 1:]
            close += 1

        open_indent = _indent_of(text, lv.start)
        own_line = text[_line_start(text, close):close].strip() == ""
        if lv.children:
            row_indent = _indent_of(text, lv.children[0].start)
            if row_indent == open_indent:                     # rows on the same line as "[": indent them anew
                row_indent = open_indent + "  "
        else:
            row_indent = open_indent + "  "

        sigma = R.iaea["sigma"]
        lines = [f'{row_indent}{MARK} levels of {mt.name(R.heavyA, R.heavyZ)}: filter "{R.iaea["filter"]}", '
                 f'Ex <= {R.iaea["maxEx"]:g} MeV, fetched {today} (solaris config fetch-iaea)']
        for k, L in enumerate(rows):
            comma = "," if k < len(rows) - 1 else ""
            row = f"[ {_fmt(L.Ex)}, 1.0, 1.0, {_fmt(sigma)} ]{comma}"
            lines.append(f"{row_indent}{row:<34s} {MARK} {L.jp or '?'}")
        block = "\n".join(lines) + "\n"

        if own_line:
            at = _line_start(text, close)
            text = text[:at] + block + text[at:]
        else:
            text = text[:close] + "\n" + block + open_indent + text[close:]

    # the result must still be a valid config
    configcheck.load_text(text, source)
    return text, report
