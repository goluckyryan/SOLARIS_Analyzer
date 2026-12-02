"""JSONC reader for every SOLARIS analysis config: JSON plus // and /* */ comments and trailing commas.

    import jsonc                                     # cleopatra/ is on sys.path (scripts in cleopatra/ get it automatically)
    cfg = jsonc.load_file("detectorGeo.jsonc")      # raises jsonc.Error

Standard library only. This is a line-for-line mirror of cleopatra/Jsonc.h (the C++ reader); the
shared cases in tests/jsonc/ must be accepted or rejected identically by both. Keep them in step.

Rules on top of strict JSON (RFC 8259):
  - `// ...` to end of line, and `/* ... */` (not nested) are comments, outside strings only.
  - A comma directly before `}` or `]` (whitespace/comments in between allowed) is ignored, but
    only after a value: `[,]`, `{,}`, `[1,,]` stay errors.
  - A leading byte-order mark is ignored.
  - Duplicate keys in one object are an error.
  - NaN / Infinity are not numbers (errors), as in strict JSON.

strip() replaces comments and ignored commas by spaces (newlines are kept), so every character keeps
its position and error line:column numbers refer to the file as written.
"""
import json

__all__ = ["Error", "strip", "loads", "load_file"]


class Error(ValueError):
    """A parse error; str() is 'source:line:col: message' ('source: message' when line is 0)."""

    def __init__(self, source, line, col, msg):
        self.source, self.line, self.col, self.msg = source, line, col, msg
        where = f"{source}:{line}:{col}" if line > 0 else source
        super().__init__(f"{where}: {msg}")


def _line_col(text, offset):
    offset = min(offset, len(text))
    line = text.count("\n", 0, offset) + 1
    col = offset - (text.rfind("\n", 0, offset) + 1) + 1
    return line, col


def strip(text, source="<text>"):
    """Comments and trailing commas -> spaces; a leading BOM -> a space. Positions are preserved.

    Raises Error only for an unterminated block comment; every other problem is left for the JSON
    parser, which then reports it at the right place.
    """
    out = list(text)
    n = len(out)
    i = 0
    if n and out[0] == "\ufeff":
        out[0] = " "
        i = 1

    last_sig = ""            # last significant character seen (a string counts as '"')
    comma_pending = False    # a ',' that a following '}' or ']' would make trailing
    comma_pos = 0
    before_comma = ""        # the significant character before that comma

    while i < n:
        c = out[i]

        if c == '"':                                        # string: copy verbatim, honour escapes
            i += 1
            while i < n and out[i] != '"':
                if out[i] == "\\" and i + 1 < n:
                    i += 1
                if out[i] == "\n":
                    break                                   # unterminated: let the parser report it
                i += 1
            if i < n and out[i] == '"':
                i += 1
            last_sig = '"'
            comma_pending = False
            continue

        if c == "/" and i + 1 < n and out[i + 1] == "/":    # line comment
            while i < n and out[i] != "\n":
                if out[i] != "\r":
                    out[i] = " "
                i += 1
            continue

        if c == "/" and i + 1 < n and out[i + 1] == "*":    # block comment
            start = i
            out[i] = out[i + 1] = " "
            i += 2
            closed = False
            while i < n:
                if out[i] == "*" and i + 1 < n and out[i + 1] == "/":
                    out[i] = out[i + 1] = " "
                    i += 2
                    closed = True
                    break
                if out[i] not in "\n\r":
                    out[i] = " "
                i += 1
            if not closed:
                raise Error(source, *_line_col(text, start), "unterminated /* comment")
            continue

        if c in " \t\n\r":
            i += 1
            continue

        # a significant character
        if c in "}]" and comma_pending and before_comma not in ("[", "{", ","):
            out[comma_pos] = " "                            # trailing comma after a value: drop it
        if c == ",":
            comma_pending = True
            comma_pos = i
            before_comma = last_sig
        else:
            comma_pending = False
        last_sig = c
        i += 1

    return "".join(out)


class _Duplicate(Exception):
    pass


def _no_duplicates(pairs):
    seen = set()
    for k, _ in pairs:
        if k in seen:
            raise _Duplicate(k)
        seen.add(k)
    return dict(pairs)


def _no_constant(name):
    raise ValueError(f"{name} is not a JSON number")


def loads(text, source="<text>"):
    """Parse JSONC text. `source` names the input in error messages (usually the file path)."""
    stripped = strip(text, source)
    try:
        return json.loads(stripped, object_pairs_hook=_no_duplicates, parse_constant=_no_constant)
    except _Duplicate as e:
        raise Error(source, 0, 0, f'duplicate key "{e.args[0]}"') from None
    except json.JSONDecodeError as e:
        raise Error(source, e.lineno, e.colno, e.msg) from None
    except ValueError as e:                                  # NaN / Infinity
        raise Error(source, 0, 0, str(e)) from None


def load_file(path):
    """Read and parse a JSONC file (UTF-8). Raises Error if it cannot be read or does not parse."""
    try:
        with open(path, encoding="utf-8") as f:
            text = f.read()
    except OSError as e:
        raise Error(str(path), 0, 0, f"cannot open file ({e.strerror})") from None
    except UnicodeDecodeError as e:
        raise Error(str(path), 0, 0, f"not UTF-8 ({e.reason})") from None
    return loads(text, str(path))
