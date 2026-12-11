"""Safe file writes shared by the CLI and SolSim. Standard library only.

replace_text(path, text): the new content appears all at once (a unique temporary file next to the
target, then rename), so a crash never leaves a half-written config, and two writers never share the
temporary name. temp_file(folder, prefix, suffix, text): a new uniquely named file.
"""
import os
import tempfile
from pathlib import Path


def temp_file(folder, prefix, suffix, text):
    """A new uniquely named file in folder holding text; returns its Path (the caller removes it)."""
    fd, name = tempfile.mkstemp(prefix=prefix, suffix=suffix, dir=folder)
    path = Path(name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            f.write(text)
    except BaseException:
        path.unlink(missing_ok=True)
        raise
    return path


def replace_text(path, text):
    """Write text to path atomically, keeping the permissions of an existing file."""
    path = Path(path)
    tmp = temp_file(path.parent, f".{path.name}.", ".tmp", text)
    try:
        mode = path.stat().st_mode & 0o7777 if path.exists() else 0o666 & ~_UMASK
        os.chmod(tmp, mode)
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def _read_umask():
    mask = os.umask(0)   # read once at import, before any worker thread exists
    os.umask(mask)
    return mask


_UMASK = _read_umask()
