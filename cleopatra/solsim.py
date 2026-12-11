#!/usr/bin/env python3
"""SolSim: the SOLARIS simulation GUI (greatPlan.md S6).

    Solaris solsim [config.jsonc]          (or: .venv/bin/python cleopatra/solsim.py [config.jsonc])

Tabs:
  Setup       config.jsonc editor; validated as you type with the same rules as the C++ programs
              (configcheck); tree view (double-click jumps to the text).
  Kinematics  design: a working copy of the config (field, beam, target, arrays, recoil, reactions,
              levels with their width = sigma; new reactions; IAEA levels, cache first) drawn as e-z,
              thetaCM-z and r-z without Monte Carlo (kinematics.py), with the thetaCM range each array
              covers per level; an unbound level with width 0 is highlighted; "Write to config.jsonc"
              writes the changes (configedit.write_design) and saves.
  Levels      IAEA level schemes (as PtolemyGUI's Ex window), any number of nuclei side by side (default:
              the heavy recoils of config.jsonc); Sn, Sp, Salpha; the nucleus in big type underneath.
  DWBA        channel table (reaction, spins, orbital, Ex, ELab, potentials from potentials.h, checked as
              InFileCreator reads them, spin-pi against gs-spin x orbital; Add Channel; "Write to DWBA
              file" rewrites the channel lines and saves) above the DWBA input editor; runs `Solaris dwba`;
              plots the angular distributions (.Xsec.txt); "Use in simulation".
  Simulate    runs `Solaris sim ...` (SimTransfer) with live log and progress; Stop. thetaCM
              weights: isotropic, a DWBA.root or a .txt table, and "Run DWBA first" (`Solaris dwba` on
              the DWBA tab's input, then the simulation with its .root). Before a DWBA run the config
              levels are matched with the DWBA channels (dwbainput.match); anything to decide opens a
              dialog (greatPlan.md S6b). Editor for simChecker.jsonc.
  Sim Result  reads transfer.root with uproot and draws the pads simChecker.jsonc lists (pEZ, pExCal,
              pQCal, pThetaCM, ...), gated and ranged as it says: one channel at a time, or with
              "allChannels" every channel in the same pads (pExCal then drawn as pQCal = Q0 - ExCal).

The GUI never does physics of its own: it calls configcheck / kinematics in-process and runs the
Solaris CLI (hence SimTransfer, InFileCreator, ptolemy, ExtractXSec) as a subprocess, so what it does
is exactly what the terminal does. Needs PyQt6, matplotlib, numpy, uproot (requirements.txt).
"""
import copy
import json
import math
import os
import re
import sys
import threading
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
REPO = _HERE.parent
sys.path.insert(0, str(_HERE))
os.environ.setdefault("SOLARISANADIR", str(REPO))

import numpy as np                                                  # noqa: E402
from PyQt6 import QtCore, QtGui, QtWidgets                          # noqa: E402
from PyQt6.QtCore import Qt                                         # noqa: E402
import matplotlib                                                   # noqa: E402
import matplotlib.patches                                           # noqa: E402
matplotlib.use("QtAgg")
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT   # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm                       # noqa: E402
from matplotlib.figure import Figure                                                 # noqa: E402

import configcheck   # noqa: E402
import configedit    # noqa: E402
import fileio        # noqa: E402
import jsonc         # noqa: E402
import elum          # noqa: E402
import recoil        # noqa: E402
import optimize      # noqa: E402
import kinematics    # noqa: E402

SOLARIS_CLI = REPO / "armory" / "Solaris"

# ---------------------------------------------------------------- plot style
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]  # fixed order
TEXT2, GRID, NEUTRAL = "#666666", "#e7e7e7", "#9c9c9c"
ELASTIC_INK = "#3a3a3a"     # the elastically scattered beam in the Recoil tab (not a series hue)
BLUES = LinearSegmentedColormap.from_list("solsim_blues", ["#cce3fd", "#84b9f3", "#257de0", "#1757ac", "#0e3d7e"])
matplotlib.rcParams.update({
    "axes.edgecolor": NEUTRAL, "axes.labelcolor": "#222222", "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "xtick.color": TEXT2, "ytick.color": TEXT2, "axes.titlesize": 10,
    "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "legend.frameon": False, "lines.linewidth": 1.6, "axes.axisbelow": True,
})
ANSI = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")


def series_color(i, n):
    """Categorical color of item i of n; more than 8 items share slot 1 (they get direct labels)."""
    return SERIES[i] if n <= len(SERIES) else SERIES[0]


def default_file(arg, name):
    if arg:
        return Path(arg).resolve()
    if Path(name).is_file():
        return Path(name).resolve()
    return REPO / "working" / name


# ================================================================= text location in JSONC
_TOK = re.compile(r"([^.\[\]]+)|\[(\d+)\]")


def parse_path(s):
    """'reactions[0].levels[1]' -> ['reactions', 0, 'levels', 1]; None if s is not a key path."""
    if not re.fullmatch(r"[A-Za-z_][\w]*(\[\d+\]|\.[A-Za-z_]\w*)*", s):
        return None
    return [m.group(1) if m.group(1) is not None else int(m.group(2)) for m in _TOK.finditer(s)]


def locate(text, keys):
    """Offset of the deepest value along keys that exists in text, or None."""
    try:
        node = configedit._span_tree(jsonc.strip(text, "<editor>"))
    except Exception:
        return None
    pos = node.start
    for k in keys:
        if node.kind == "object" and isinstance(k, str) and k in node.children:
            node = node.children[k]
        elif node.kind == "array" and isinstance(k, int) and k < len(node.children):
            node = node.children[k]
        else:
            break
        pos = node.start
    return pos


# ================================================================= editor widgets
class _LineNumbers(QtWidgets.QWidget):
    def __init__(self, ed):
        super().__init__(ed)
        self.ed = ed

    def sizeHint(self):
        return QtCore.QSize(self.ed.number_width(), 0)

    def paintEvent(self, ev):
        self.ed.paint_numbers(ev)


class CodeEditor(QtWidgets.QPlainTextEdit):
    """Monospace editor with line numbers and one highlighted error line."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont))
        self.setLineWrapMode(QtWidgets.QPlainTextEdit.LineWrapMode.NoWrap)
        self.setTabStopDistance(self.fontMetrics().horizontalAdvance(" ") * 2)
        self.numbers = _LineNumbers(self)
        self.blockCountChanged.connect(lambda _: self.setViewportMargins(self.number_width(), 0, 0, 0))
        self.updateRequest.connect(self._update_numbers)
        self.setViewportMargins(self.number_width(), 0, 0, 0)

    def number_width(self):
        return 12 + self.fontMetrics().horizontalAdvance("9") * max(3, len(str(self.blockCount())))

    def _update_numbers(self, rect, dy):
        if dy:
            self.numbers.scroll(0, dy)
        else:
            self.numbers.update(0, rect.y(), self.numbers.width(), rect.height())

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        cr = self.contentsRect()
        self.numbers.setGeometry(QtCore.QRect(cr.left(), cr.top(), self.number_width(), cr.height()))

    def paint_numbers(self, ev):
        p = QtGui.QPainter(self.numbers)
        p.fillRect(ev.rect(), QtGui.QColor("#f4f4f4"))
        p.setPen(QtGui.QColor(TEXT2))
        block = self.firstVisibleBlock()
        top = round(self.blockBoundingGeometry(block).translated(self.contentOffset()).top())
        h = self.fontMetrics().height()
        while block.isValid() and top <= ev.rect().bottom():
            if block.isVisible():
                p.drawText(0, top, self.numbers.width() - 6, h, Qt.AlignmentFlag.AlignRight, str(block.blockNumber() + 1))
            top += round(self.blockBoundingRect(block).height())
            block = block.next()
        p.end()

    def mark_line(self, line):
        """Highlight 1-based line (0 or None: clear)."""
        sels = []
        if line:
            block = self.document().findBlockByNumber(line - 1)
            if block.isValid():
                s = QtWidgets.QTextEdit.ExtraSelection()
                s.format.setBackground(QtGui.QColor("#fde2e2"))
                s.format.setProperty(QtGui.QTextFormat.Property.FullWidthSelection, True)
                s.cursor = QtGui.QTextCursor(block)
                sels.append(s)
        self.setExtraSelections(sels)

    def goto_offset(self, pos):
        c = self.textCursor()
        c.setPosition(min(pos, len(self.toPlainText())))
        self.setTextCursor(c)
        self.centerCursor()
        self.setFocus()

    def set_text_undoable(self, text):
        c = QtGui.QTextCursor(self.document())
        c.select(QtGui.QTextCursor.SelectionType.Document)
        c.insertText(text)


def unsaved(editor, path):
    """True if the editor's text differs from the file on disk (a text equal to the file again, e.g.
    after writing changes and putting the old values back, is not unsaved)."""
    doc = editor.document()
    if not doc.isModified():
        return False
    try:
        if path is not None and Path(path).is_file() and Path(path).read_text(encoding="utf-8") == editor.toPlainText():
            doc.setModified(False)
            return False
    except OSError:
        pass
    return True


def _fmt(color, bold=False, italic=False):
    f = QtGui.QTextCharFormat()
    f.setForeground(QtGui.QColor(color))
    if bold:
        f.setFontWeight(QtGui.QFont.Weight.Bold)
    f.setFontItalic(italic)
    return f


class JsoncHighlighter(QtGui.QSyntaxHighlighter):
    """Keys, strings, numbers, true/false/null, // and /* */ comments (a scanner, so "//" in a string is text)."""
    F_KEY, F_STR, F_NUM = _fmt("#1757ac", bold=True), _fmt("#007a5e"), _fmt("#b5520f")
    F_KW, F_COM = _fmt("#6a4ce2"), _fmt("#8a8a8a", italic=True)
    WORD = re.compile(r"-?\d+(\.\d+)?([eE][+-]?\d+)?|true|false|null")

    def highlightBlock(self, t):
        i, n = 0, len(t)
        in_block = self.previousBlockState() == 1
        self.setCurrentBlockState(0)
        while i < n:
            if in_block:
                j = t.find("*/", i)
                end = n if j < 0 else j + 2
                self.setFormat(i, end - i, self.F_COM)
                if j < 0:
                    self.setCurrentBlockState(1)
                    return
                in_block, i = False, end
                continue
            c = t[i]
            if t.startswith("//", i):
                self.setFormat(i, n - i, self.F_COM)
                return
            if t.startswith("/*", i):
                in_block = True
                continue
            if c == '"':
                j = i + 1
                while j < n and t[j] != '"':
                    j += 2 if t[j] == "\\" else 1
                j = min(j + 1, n)
                is_key = t[j:].lstrip().startswith(":")
                self.setFormat(i, j - i, self.F_KEY if is_key else self.F_STR)
                i = j
                continue
            m = self.WORD.match(t, i)
            if m and (i == 0 or not (t[i - 1].isalnum() or t[i - 1] == "_")):
                self.setFormat(i, m.end() - i, self.F_KW if m.group(0)[0].isalpha() else self.F_NUM)
                i = m.end()
                continue
            i += 1


class HashCommentHighlighter(QtGui.QSyntaxHighlighter):
    """DWBA input: lines starting with # are comments."""
    def highlightBlock(self, t):
        if t.lstrip().startswith("#"):
            self.setFormat(0, len(t), JsoncHighlighter.F_COM)


class PlotPanel(QtWidgets.QWidget):
    """A matplotlib figure with its toolbar. Besides the toolbar: drag along an axis (on its tick labels)
    to zoom that axis only, the mouse wheel over an axis zooms it around the pointer, double-click on an
    axis goes back to the view of the last redraw."""

    STRIP = 45          # px outside the axes box that count as "on the axis"

    def __init__(self, parent=None, figsize=(9, 5)):
        super().__init__(parent)
        self.fig = Figure(figsize=figsize, layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.toolbar)
        lay.addWidget(self.canvas, 1)
        self.views = {}
        self._drag = None               # (ax, "x"|"y", start data value, band artist)
        for ev, fn in (("button_press_event", self._press), ("motion_notify_event", self._move),
                       ("button_release_event", self._release), ("scroll_event", self._scroll)):
            self.canvas.mpl_connect(ev, fn)
        self.canvas.setToolTip("drag along an axis to zoom it; wheel over an axis: zoom; double-click an axis: reset")

    def remember_view(self):
        """Call after drawing: the limits that double-click on an axis goes back to."""
        self.views = {ax: (ax.get_xlim(), ax.get_ylim()) for ax in self.fig.axes}

    def _which(self, ev):
        """(axes, "x" or "y") when the pointer is on an axis strip of a plot, else (None, None)."""
        if ev.x is None or self.toolbar.mode:
            return None, None
        for ax in self.fig.axes:
            if not ax.get_visible() or not ax.axison or ax.name != "rectilinear" or ax.get_label() == "<colorbar>":
                continue
            b = ax.bbox
            if b.x0 <= ev.x <= b.x1 and b.y0 - self.STRIP <= ev.y < b.y0:
                return ax, "x"
            if b.y0 <= ev.y <= b.y1 and b.x0 - self.STRIP <= ev.x < b.x0:
                return ax, "y"
        return None, None

    def _value(self, ax, which, ev):
        inv = ax.transData.inverted()
        x, y = inv.transform((ev.x, ev.y))
        return x if which == "x" else y

    def _press(self, ev):
        ax, which = self._which(ev)
        if ax is None or ev.button != 1:
            return
        if ev.dblclick:
            if ax in self.views:
                self.toolbar.push_current()
                xl, yl = self.views[ax]
                (ax.set_xlim if which == "x" else ax.set_ylim)(xl if which == "x" else yl)
                self.canvas.draw_idle()
            return
        v = self._value(ax, which, ev)
        band = (ax.axvspan if which == "x" else ax.axhspan)(v, v, color=SERIES[0], alpha=0.18, lw=0)
        self._drag = (ax, which, v, band)

    def _move(self, ev):
        if not self._drag or ev.x is None:
            return
        ax, which, v0, band = self._drag
        v = self._value(ax, which, ev)
        lo, hi = sorted((v0, v))
        if which == "x":
            band.set_x(lo)
            band.set_width(hi - lo)
        else:
            band.set_y(lo)
            band.set_height(hi - lo)
        self.canvas.draw_idle()

    def _release(self, ev):
        if not self._drag:
            return
        ax, which, v0, band = self._drag
        self._drag = None
        band.remove()
        v = self._value(ax, which, ev) if ev.x is not None else v0
        lo, hi = sorted((v0, v))
        cur = ax.get_xlim() if which == "x" else ax.get_ylim()
        if hi - lo > 1e-3 * abs(cur[1] - cur[0]):          # a click without a drag does nothing
            self.toolbar.push_current()
            if cur[0] > cur[1]:
                lo, hi = hi, lo
            (ax.set_xlim if which == "x" else ax.set_ylim)(lo, hi)
        self.canvas.draw_idle()

    def _scroll(self, ev):
        ax, which = self._which(ev)
        if ax is None:
            return
        f = 0.8 if ev.button == "up" else 1.25
        v = self._value(ax, which, ev)
        a, b = ax.get_xlim() if which == "x" else ax.get_ylim()
        if (ax.get_xscale() if which == "x" else ax.get_yscale()) == "log":
            la, lb, lv = np.log10([max(a, 1e-300), max(b, 1e-300), max(v, 1e-300)])
            new = 10 ** (lv + (la - lv) * f), 10 ** (lv + (lb - lv) * f)
        else:
            new = v + (a - v) * f, v + (b - v) * f
        (ax.set_xlim if which == "x" else ax.set_ylim)(*new)
        self.canvas.draw_idle()


class RichHeader(QtWidgets.QHeaderView):
    """A table header whose labels may be HTML (e.g. "E<sub>b</sub> [MeV]"); plain labels as usual."""

    def __init__(self, orientation, parent=None):
        super().__init__(orientation, parent)
        self.setSectionsClickable(True)

    def _doc(self, i):
        t = self.model().headerData(i, self.orientation(), Qt.ItemDataRole.DisplayRole) if self.model() else None
        if not isinstance(t, str) or "<" not in t:
            return None
        doc = QtGui.QTextDocument()
        doc.setDocumentMargin(0)
        doc.setDefaultFont(self.font())
        doc.setHtml(t)
        return doc

    def paintSection(self, painter, rect, i):
        doc = self._doc(i)
        if doc is None:
            super().paintSection(painter, rect, i)
            return
        opt = QtWidgets.QStyleOptionHeader()
        self.initStyleOptionForIndex(opt, i)
        opt.rect = rect
        opt.text = ""
        painter.save()
        self.style().drawControl(QtWidgets.QStyle.ControlElement.CE_Header, opt, painter, self)
        sz = doc.size()
        painter.setClipRect(rect)
        painter.translate(rect.x() + (rect.width() - sz.width()) / 2, rect.y() + (rect.height() - sz.height()) / 2)
        doc.drawContents(painter)
        painter.restore()

    def sectionSizeFromContents(self, i):
        base = super().sectionSizeFromContents(i)
        doc = self._doc(i)
        if doc is None:
            return base
        return QtCore.QSize(int(math.ceil(doc.idealWidth())) + 12, max(base.height(), int(math.ceil(doc.size().height())) + 6))


class Worker(QtCore.QThread):
    """App-owned work; deliver results on the GUI thread only after the thread exits."""
    finished_with = QtCore.pyqtSignal(object, object)
    active = set()

    def __init__(self, fn, parent=None):
        super().__init__(QtWidgets.QApplication.instance())
        self.fn = fn
        self.owner = parent
        self.window = parent
        while self.window is not None and self.window.parentWidget() is not None:
            self.window = self.window.parentWidget()
        self.cancelled = False
        self.result = self.error = None
        if parent is not None:
            parent.destroyed.connect(self.cancel)
        self.finished.connect(self._finished)
        self.active.add(self)
        if getattr(self.window, "_closing", False):
            self.cancel()

    @QtCore.pyqtSlot()
    def cancel(self):
        self.cancelled = True
        self.requestInterruption()

    def run(self):
        try:
            if not self.cancelled:
                self.result = self.fn()
        except Exception as e:
            self.error = e

    @QtCore.pyqtSlot()
    def _finished(self):
        try:
            if not self.cancelled:
                self.finished_with.emit(self.result, self.error)
        finally:
            if self.owner is not None and getattr(self.owner, "_worker", None) is self:
                self.owner._worker = None
            self.active.discard(self)
            self.fn = self.owner = self.window = self.result = self.error = None
            self.deleteLater()


def background_busy(window):
    opt = getattr(window, "opt", None)
    return (any(w.window is window for w in Worker.active)
            or (opt is not None and (opt._job is not None or opt._el_job is not None)))


class ProcessLog(QtWidgets.QWidget):
    """Runs one command (QProcess, stdout+stderr merged) and shows its output live."""
    line = QtCore.pyqtSignal(str)
    done = QtCore.pyqtSignal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.log = QtWidgets.QPlainTextEdit(readOnly=True)
        self.log.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont))
        self.log.setMaximumBlockCount(20000)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.log)
        self.proc = None
        self._buf = ""
        self._stopping = False

    def running(self):
        return self.proc is not None and self.proc.state() != QtCore.QProcess.ProcessState.NotRunning

    def start(self, args, cwd):
        if self.running():
            return
        if self.proc is not None:
            self.proc.deleteLater()
        self._buf = ""
        self._stopping = False
        self.proc = QtCore.QProcess(self)
        self.proc.setProcessChannelMode(QtCore.QProcess.ProcessChannelMode.MergedChannels)
        env = QtCore.QProcessEnvironment.systemEnvironment()
        env.insert("SOLARISANADIR", str(REPO))
        env.insert("NO_COLOR", "1")
        self.proc.setProcessEnvironment(env)
        self.proc.setWorkingDirectory(str(cwd))
        self.proc.readyReadStandardOutput.connect(self._read)
        self.proc.started.connect(self._started)
        self.proc.finished.connect(self._finished)
        self.proc.errorOccurred.connect(self._error)
        self.append(f"$ {' '.join(args)}\n")
        self.proc.start(sys.executable, [str(_HERE / "runprocess.py"), *map(str, args)])

    def _started(self):
        if self._stopping:
            self.proc.closeWriteChannel()

    def stop(self):
        if self.running() and not self._stopping:
            self._stopping = True
            self.append("\n[stopping run…]\n")
            # EOF asks the supervisor to terminate, then kill and reap its owned group.
            # If QProcess is still starting, _started delivers the same request.
            if self.proc.state() == QtCore.QProcess.ProcessState.Running:
                self.proc.closeWriteChannel()

    def append(self, text):
        self.log.moveCursor(QtGui.QTextCursor.MoveOperation.End)
        self.log.insertPlainText(text)
        self.log.moveCursor(QtGui.QTextCursor.MoveOperation.End)

    def _read(self):
        text = ANSI.sub("", bytes(self.proc.readAllStandardOutput()).decode(errors="replace")).replace("\r", "\n")
        self.append(text)
        self._buf += text
        *lines, self._buf = self._buf.split("\n")
        for ln in lines:
            self.line.emit(ln)

    def _finished(self, code, status):
        self._read()
        if self._buf:
            self.line.emit(self._buf)
            self._buf = ""
        ok = status == QtCore.QProcess.ExitStatus.NormalExit and not self._stopping
        self.append(f"\n[exit status {code if ok else 'crashed/stopped'}]\n")
        self.done.emit(code if ok else -1)

    def _error(self, err):
        if err == QtCore.QProcess.ProcessError.FailedToStart:
            self.append(f"\n[could not start: {self.proc.errorString()}]\n")
            self.done.emit(-1)


def solaris_cmd(*args):
    return [sys.executable, str(SOLARIS_CLI)] + [str(a) for a in args]


# ================================================================= Setup tab
class SetupTab(QtWidgets.QWidget):
    config_changed = QtCore.pyqtSignal(object, object)   # (configcheck.Config or None, parsed dict or None)
    path_changed = QtCore.pyqtSignal(object)

    def __init__(self, path, parent=None):
        super().__init__(parent)
        self.path = Path(path)
        self.cfg = None
        self.raw = None

        bar = QtWidgets.QHBoxLayout()
        self.lbl_path = QtWidgets.QLabel()
        self.lbl_path.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        for text, fn in [("Open…", self.open), ("Save", self.save), ("Save as…", self.save_as), ("Reload", self.reload)]:
            b = QtWidgets.QPushButton(text)
            b.clicked.connect(fn)
            bar.addWidget(b)
        bar.addStretch(1)
        bar.addWidget(self.lbl_path)

        self.editor = CodeEditor()
        self.hl = JsoncHighlighter(self.editor.document())
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        self.status.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.status.setCursor(Qt.CursorShape.PointingHandCursor)
        self.status.mousePressEvent = lambda ev: self._goto_error()
        self.summary = QtWidgets.QPlainTextEdit(readOnly=True)
        self.summary.setFont(self.editor.font())
        self.summary.setMaximumHeight(140)
        self.summary.setLineWrapMode(QtWidgets.QPlainTextEdit.LineWrapMode.NoWrap)
        self.tree = QtWidgets.QTreeWidget()
        self.tree.setHeaderLabels(["key", "value"])
        self.tree.setColumnWidth(0, 200)
        self.tree.itemDoubleClicked.connect(self._tree_jump)

        right = QtWidgets.QWidget()
        rl = QtWidgets.QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.addWidget(self.status)
        rl.addWidget(self.summary)
        rl.addWidget(QtWidgets.QLabel("Structure (double-click: go to the text)"))
        rl.addWidget(self.tree, 1)
        split = QtWidgets.QSplitter()
        split.addWidget(self.editor)
        split.addWidget(right)
        split.setStretchFactor(0, 3)
        split.setStretchFactor(1, 2)

        lay = QtWidgets.QVBoxLayout(self)
        lay.addLayout(bar)
        lay.addWidget(split, 1)

        self.timer = QtCore.QTimer(self, singleShot=True, interval=400)
        self.timer.timeout.connect(self.validate)
        self.editor.textChanged.connect(self.timer.start)
        self.error_pos = None
        self.load(self.path)

    # ---- files
    def load(self, path):
        path = Path(path)
        try:
            text = path.read_text(encoding="utf-8")
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, "SolSim", f"Cannot open {path}:\n{e.strerror}")
            text = ""
        self.path = path.resolve()
        self.editor.setPlainText(text)
        self.editor.document().setModified(False)
        self.lbl_path.setText(str(self.path))
        self.path_changed.emit(self.path)
        self.validate()

    def maybe_save(self, why="Continue"):
        """True if it is fine to go on (saved, discarded, or nothing to save)."""
        if not unsaved(self.editor, self.path):
            return True
        r = QtWidgets.QMessageBox.question(
            self, "SolSim", f"{self.path.name} has unsaved changes. Save them?",
            QtWidgets.QMessageBox.StandardButton.Save | QtWidgets.QMessageBox.StandardButton.Discard
            | QtWidgets.QMessageBox.StandardButton.Cancel)
        if r == QtWidgets.QMessageBox.StandardButton.Save:
            return self.save()
        return r == QtWidgets.QMessageBox.StandardButton.Discard

    def open(self):
        if not self.maybe_save():
            return
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Open config", str(self.path.parent), "JSONC (*.jsonc *.json);;All (*)")
        if f:
            self.load(f)

    def reload(self):
        if self.maybe_save():
            self.load(self.path)

    def save(self):
        return self._write(self.path)

    def save_as(self):
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save config as", str(self.path), "JSONC (*.jsonc)")
        if not f:
            return False
        if self._write(Path(f)):
            self.path = Path(f).resolve()
            self.lbl_path.setText(str(self.path))
            self.path_changed.emit(self.path)
            self.validate()
            return True
        return False

    def _write(self, path):
        try:
            fileio.replace_text(path, self.editor.toPlainText())
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, "SolSim", f"Cannot write {path}:\n{e.strerror}")
            return False
        self.editor.document().setModified(False)
        return True

    # ---- validation
    def require_valid(self):
        self.validate()
        if self.cfg is None:
            QtWidgets.QMessageBox.warning(self, "Write to config.jsonc", "The Setup editor has errors; fix them first.")
            return False
        return True

    def validate(self):
        self.timer.stop()
        self.cfg = None
        self.raw = None
        text = self.editor.toPlainText()
        self.error_pos = None
        try:
            self.raw = jsonc.loads(text, self.path.name)
        except jsonc.Error as e:
            self.raw = None
            self.tree.clear()
            self._show_error(e, text)
            self.config_changed.emit(None, None)
            return
        self._fill_tree(self.raw)
        try:
            self.cfg = configcheck.load_text(text, self.path.name)
        except jsonc.Error as e:
            self._show_error(e, text)
            self.config_changed.emit(None, self.raw)
            return
        self.editor.mark_line(None)
        self.status.setText('<b style="color:#008a17">✔ valid</b> — same rules as the C++ programs')
        self.summary.setPlainText(configcheck.summary(self.cfg))
        self.config_changed.emit(self.cfg, self.raw)

    def _show_error(self, e, text):
        line = e.line
        if not line:
            keys = parse_path(e.msg.split(": ", 1)[0])
            pos = locate(text, keys) if keys else None
            if pos is not None:
                line = text.count("\n", 0, pos) + 1
                self.error_pos = pos
        elif e.line:
            lines = text.split("\n")
            self.error_pos = sum(len(x) + 1 for x in lines[:e.line - 1]) + max(e.col - 1, 0)
        self.editor.mark_line(line)
        where = f" (line {line}, click to go there)" if line else ""
        self.status.setText(f'<b style="color:#ec4647">✖ error</b>{where}<br>{_html(e.msg)}')
        self.summary.setPlainText("")

    def _goto_error(self):
        if self.error_pos is not None:
            self.editor.goto_offset(self.error_pos)

    def _fill_tree(self, j):
        open_keys = set()
        it = QtWidgets.QTreeWidgetItemIterator(self.tree)
        while it.value():
            if it.value().isExpanded():
                open_keys.add(tuple(it.value().data(0, Qt.ItemDataRole.UserRole)))
            it += 1
        self.tree.clear()

        def add(parent, key, v, path):
            if isinstance(v, dict):
                label = ""
            elif isinstance(v, list):
                label = f"[{len(v)}]" if any(isinstance(x, (dict, list)) for x in v) else "[" + ", ".join(map(str, v)) + "]"
            else:
                label = str(v)
            item = QtWidgets.QTreeWidgetItem(parent, [str(key), label])
            item.setData(0, Qt.ItemDataRole.UserRole, path)
            if isinstance(v, dict):
                for k, x in v.items():
                    add(item, k, x, path + [k])
            elif isinstance(v, list) and any(isinstance(x, (dict, list)) for x in v):
                for k, x in enumerate(v):
                    name = x.get("name") or x.get("reaction") if isinstance(x, dict) else None
                    add(item, f"[{k}]" + (f"  {name}" if isinstance(name, str) else ""), x, path + [k])
            item.setExpanded(tuple(path) in open_keys or len(path) <= 1 and not open_keys)
        if isinstance(j, dict):
            for k, v in j.items():
                add(self.tree, k, v, [k])

    def _tree_jump(self, item, col):
        pos = locate(self.editor.toPlainText(), item.data(0, Qt.ItemDataRole.UserRole))
        if pos is not None:
            self.editor.goto_offset(pos)


def _html(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace("\n", "<br>")


# ================================================================= Kinematics tab
TH_RZ = 10.0     # default thetaCM [deg] of a level's orbits on the Kinematics r-z plot


class _ElumCancelled(Exception):
    pass


def _elum_positions(P, s, ev, g, zs, theta_max, step):
    """OptimizeTab's elum search, GUI-free (runs on a thread): (rows of P.elum_scan, [(z, elum.seen)] of
    the beam's elastic scattering on the target isotope at the allowed positions with sigma > 0)."""
    rows = P.elum_scan(s, g, zs, ev, progress=lambda k, n: step(k, n, "positions checked"))
    c = P.config_for(s)
    chans = [R for R in configcheck.elastic_channels(c) if (R.targetA, R.targetZ) == (c.targetA, c.targetZ) and R.bi == 0]
    show = []
    if chans:
        R = chans[0]
        K = kinematics.Kinematics(c, R)
        sign = 1 if c.B_T > 0 else -1
        ok = [row for row in rows if row["allowed"]]
        for k, row in enumerate(ok):
            step(k, len(ok), "elastic scattering at the allowed positions")
            g2 = copy.copy(g)
            g2.pos = row["z"]
            sc = elum.scan(K, g2, c.bore_mm, sign)
            sc["frac"] = np.where(sc["th"] < theta_max, sc["frac"], 0.0)
            rr = elum.seen(K, sc, R.beamZ, R.targetZ)
            if rr["sigma"] > 0:
                show.append((row["z"], rr))
    return rows, show


class OptimizeTab(QtWidgets.QWidget):
    """Setup optimization (greatPlan.md S11): the field, beam energy, array positions and recoil-detector
    position that maximize the forward-weighted thetaCM coverage of the picked levels (light on an array and
    heavy on the recoil detector), within the usable magnet length; one array: the best setup, two: the
    trade-off of their scores (click a point; it is refined). For the selected setup: the recoil dE / E
    thicknesses from the available ones, and the elum positions that block nothing of interest.
    "Write to config.jsonc" writes the setup. The physics is cleopatra/optimize.py."""

    ELUM_THETA_CM_MAX = 40.0

    def __init__(self, parent=None):
        super().__init__(parent)
        self.cfg = None
        self.setup = None
        self.ela = None                 # the Elastic tab (Send to Elastic tab)
        self.kin = None                 # the Kinematics tab (Show in Kinematics tab)
        self.show_tab = None            # MainWindow: bring a tab to the front
        self.problem = None
        self.result = None
        self.selected = None            # (coarse Point, refined Setup, evaluation)
        self.tele = None                # (rows, chosen index)
        self.elum_rows = []
        self._job = None                # running thread state
        self.poll = QtCore.QTimer(self, interval=100)
        self.poll.timeout.connect(self._poll)
        self._el_job = None             # the elum position search (find_elum), like _job
        self.el_poll = QtCore.QTimer(self, interval=100)
        self.el_poll.timeout.connect(self._poll_elum)

        def dspin(lo, hi, step, dec, suffix, value, tip=""):
            w = QtWidgets.QDoubleSpinBox()
            w.setRange(lo, hi)
            w.setSingleStep(step)
            w.setDecimals(dec)
            w.setSuffix(suffix)
            w.setValue(value)
            w.setToolTip(tip)
            w.setKeyboardTracking(False)
            return w
        self.sp_b1 = dspin(0.1, 4, 0.25, 2, " T", 1.0)
        self.sp_b2 = dspin(0.1, 4, 0.25, 2, " T", 4.0)
        self.sp_bs = dspin(0.01, 2, 0.05, 2, " T", 0.25)
        self.sp_e1 = dspin(0.5, 15, 0.5, 2, " MeV/u", 6.0)
        self.sp_e2 = dspin(0.5, 15, 0.5, 2, " MeV/u", 12.0)
        self.sp_es = dspin(0.05, 5, 0.25, 2, " MeV/u", 1.0)
        self.chk_fixE = QtWidgets.QCheckBox("fix the beam energy (config value)")
        self.chk_fixE.toggled.connect(self._fixE)
        self.sp_len = dspin(100, 10000, 50, 0, " mm", 2300.0, "usable length of the magnet: the whole layout fits in it")
        self.sp_gap = dspin(0, 1000, 5, 0, " mm", 50.0, "minimum distance of each array's near edge and of the "
                            "recoil detector from the target")
        self.sp_step = dspin(5, 200, 5, 0, " mm", 20.0, "position step of the global search (the selected point "
                             "is refined to 1 mm)")
        self.cmb_w = QtWidgets.QComboBox()
        self.cmb_w.addItems([f"exponential: exp(−θCM / {optimize.EXP_DEG:g}°)", "forward: (1 + cos θCM) / 2", "flat"])
        self.cmb_w.setToolTip("weight of each θCM degree in the score")
        self.cmb_goal = QtWidgets.QComboBox()
        self.cmb_goal.addItems(["both", "only upstream", "only downstream"])
        self.cmb_goal.setToolTip("both: the trade-off of the two arrays; only upstream / downstream: that array "
                                 "alone, as if the other one were disabled (not in the layout, not scored; config.jsonc "
                                 "keeps it as it is). Changing it runs the search again.")
        self.cmb_goal.currentIndexChanged.connect(self._goal_changed)
        gs = QtWidgets.QGroupBox("Search")
        fs = QtWidgets.QGridLayout(gs)

        def lab(text, center=False):
            w = QtWidgets.QLabel(text)
            w.setAlignment((Qt.AlignmentFlag.AlignHCenter if center else Qt.AlignmentFlag.AlignRight)
                           | Qt.AlignmentFlag.AlignVCenter)
            return w
        for j, t in enumerate(("min", "max", "step")):
            fs.addWidget(lab(t, center=True), 0, 1 + j)
        fs.addWidget(lab("|B|"), 1, 0)
        for j, w in enumerate((self.sp_b1, self.sp_b2, self.sp_bs)):
            fs.addWidget(w, 1, 1 + j)
        fs.addWidget(lab("beam E"), 2, 0)
        for j, w in enumerate((self.sp_e1, self.sp_e2, self.sp_es)):
            fs.addWidget(w, 2, 1 + j)
        fs.addWidget(self.chk_fixE, 3, 1, 1, 3)
        fs.addWidget(lab("usable length"), 4, 0)
        fs.addWidget(self.sp_len, 4, 1)
        fs.addWidget(lab("min gap"), 4, 2)
        fs.addWidget(self.sp_gap, 4, 3)
        fs.addWidget(lab("position step"), 5, 0)
        fs.addWidget(self.sp_step, 5, 1)
        fs.addWidget(lab("weight"), 5, 2)
        fs.addWidget(self.cmb_w, 5, 3)
        self.b_explain = QtWidgets.QPushButton("Explain…")
        self.b_explain.setToolTip("how the optimization works")
        self.b_explain.clicked.connect(self.explain)
        fs.addWidget(self.b_explain, 6, 3)
        fs.addWidget(lab("optimize for"), 6, 0)
        fs.addWidget(self.cmb_goal, 6, 1)

        self.tree = QtWidgets.QTreeWidget()
        self.tree.setHeaderLabels(["reaction / level", "array"])
        self.tree.setToolTip("the levels whose θCM coverage is maximized")
        self.tree.setMaximumHeight(150)
        self.b_run = QtWidgets.QPushButton("Run")
        self.b_run.clicked.connect(self.run)
        self.b_stop = QtWidgets.QPushButton("Stop")
        self.b_stop.setEnabled(False)
        self.b_stop.clicked.connect(self.stop)
        self.bar = QtWidgets.QProgressBar()
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        hr = QtWidgets.QHBoxLayout()
        hr.addWidget(self.b_run)
        hr.addWidget(self.b_stop)
        hr.addWidget(self.bar, 1)

        # ---- the selected setup
        self.tbl = QtWidgets.QTableWidget(0, 3)
        self.tbl.setHorizontalHeaderLabels(["", "config", "selected"])
        self.tbl.verticalHeader().setVisible(False)
        self.tbl.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.tbl.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.tbl.setMaximumHeight(230)
        self.ed_dE = QtWidgets.QLineEdit("50, 80, 120")
        self.ed_dE.setToolTip("available ΔE thicknesses [µm]")
        self.ed_E = QtWidgets.QLineEdit("500, 1000")
        self.ed_E.setToolTip("available E thicknesses [µm]")
        for e in (self.ed_dE, self.ed_E):
            e.editingFinished.connect(self._telescope)
        self.tbl_t = QtWidgets.QTableWidget(0, 4)
        self.tbl_t.setHorizontalHeaderLabels(["ΔE + E [µm]", "punch ΔE", "stop in E", "|ΔE−E|/(ΔE+E)"])
        self.tbl_t.verticalHeader().setVisible(False)
        self.tbl_t.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.tbl_t.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.tbl_t.setMaximumHeight(170)
        self.b_write = QtWidgets.QPushButton("Write to config.jsonc")
        self.b_write.setToolTip("B, beam energy, array positions, recoil position and the chosen ΔE / E (saved; "
                                "Ctrl+Z in Setup, then Save, undoes)")
        self.b_write.setEnabled(False)
        self.b_write.clicked.connect(self.write_config)
        self.b_kin = QtWidgets.QPushButton("Show in Kinematics tab")
        self.b_kin.setToolTip("the selected setup into the Kinematics tab's working copy, not into config.jsonc; "
                              "each covered level's r-z angle is its minimum θCM in the bottom plot "
                              "(that tab's Write to config.jsonc writes the setup)")
        self.b_kin.setEnabled(False)
        self.b_kin.clicked.connect(self.to_kinematics)
        vs = QtWidgets.QVBoxLayout()
        vs.addWidget(self.tbl)
        ht = QtWidgets.QHBoxLayout()
        ht.addWidget(QtWidgets.QLabel("ΔE [µm]"))
        ht.addWidget(self.ed_dE)
        ht.addWidget(QtWidgets.QLabel("E [µm]"))
        ht.addWidget(self.ed_E)
        vs.addLayout(ht)
        vs.addWidget(self.tbl_t)
        hw = QtWidgets.QHBoxLayout()
        hw.addWidget(self.b_kin)
        hw.addWidget(self.b_write)
        vs.addLayout(hw)

        # ---- elum
        self.cmb_el = QtWidgets.QComboBox()
        self.cmb_el.addItems(["disk", "S1", "stub"])
        self.sp_elz = dspin(1, 200, 5, 0, " mm", 20.0, "z step of the elum scan")
        self.sp_eld = dspin(1, 500, 5, 1, " mm", ELUM_DEFAULTS["stub"]["perpDist"],
                            "stub: its distance from the axis (perpDist_mm), fixed; the scan varies z only")
        self.sp_eld.valueChanged.connect(self._clear_elum)
        self.lbl_eld = QtWidgets.QLabel("distance")
        self.cmb_el.currentTextChanged.connect(self._el_type)
        self.b_el = QtWidgets.QPushButton("Find elum positions")
        self.b_el.setEnabled(False)
        self.b_el.clicked.connect(lambda: self.find_elum())
        self.lbl_el = QtWidgets.QLabel()
        self.lbl_el.setWordWrap(True)
        self.bar_el = QtWidgets.QProgressBar()
        self.bar_el.setTextVisible(True)
        self.bar_el.setVisible(False)
        self.tbl_el = QtWidgets.QTableWidget(0, 4)
        self.tbl_el.setHorizontalHeaderLabels(["z [mm]", "θCM bands [deg]", "integrated σ [mb]", "E_a [MeV]"])
        self.tbl_el.verticalHeader().setVisible(False)
        self.tbl_el.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.tbl_el.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.tbl_el.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.tbl_el.setToolTip("allowed elum positions: the beam's elastic scattering on the target isotope there")
        self.tbl_el.itemSelectionChanged.connect(self.redraw)
        self._el_show = []
        self.b_send = QtWidgets.QPushButton("Send to Elastic tab")
        self.b_send.setToolTip("the selected row's elum as the Elastic tab's what-if elum (write the setup first, so "
                               "that tab uses its field and energy)")
        self.b_send.clicked.connect(self.send_elum)
        gel = QtWidgets.QGroupBox("Elum: positions that block nothing of interest")
        ve = QtWidgets.QVBoxLayout(gel)
        he = QtWidgets.QHBoxLayout()
        he.addWidget(QtWidgets.QLabel("type"))
        he.addWidget(self.cmb_el)
        he.addWidget(self.lbl_eld)
        he.addWidget(self.sp_eld)
        he.addWidget(QtWidgets.QLabel("step"))
        he.addWidget(self.sp_elz)
        he.addWidget(self.b_el)
        ve.addLayout(he)
        self.lbl_el_gate = QtWidgets.QLabel(f"Elastic acceptance: θCM < {self.ELUM_THETA_CM_MAX:g}°; maxLoops = 3")
        self.lbl_el_gate.setWordWrap(True)
        self.lbl_el_gate.setToolTip("Adjust maxLoops in the Elum controls. It starts from the configured value "
                                    "for matching types, otherwise 3. Hits beyond it or the bore wall are excluded. "
                                    "Transfer-particle protection is separate and is not limited to these turns.")
        self.b_el_criteria = QtWidgets.QPushButton("Criteria")
        self.b_el_criteria.setToolTip("Elum acceptance rules, transfer protection, and model limitations")
        self.b_el_criteria.clicked.connect(self.show_elum_criteria)
        self.sp_el_loops = QtWidgets.QSpinBox()
        self.sp_el_loops.setRange(1, 1000)
        self.sp_el_loops.setValue(3)
        self.sp_el_loops.setToolTip("Maximum elastic turns; sub-one-turn hits are included. Change this, then find positions again.")
        self.sp_el_loops.valueChanged.connect(self._el_loops_changed)
        limits = QtWidgets.QHBoxLayout()
        limits.addWidget(QtWidgets.QLabel("maxLoops"))
        limits.addWidget(self.sp_el_loops)
        limits.addStretch()
        limits.addWidget(self.b_el_criteria)
        ve.addLayout(limits)
        self._elum_criteria = QtWidgets.QDialog(self)
        self._elum_criteria.setWindowTitle("Elum criteria and considerations")
        criteria_layout = QtWidgets.QVBoxLayout(self._elum_criteria)
        criteria_layout.addWidget(self.lbl_el_gate)
        criteria_text = QtWidgets.QTextBrowser()
        criteria_text.setOpenExternalLinks(False)
        criteria_text.setHtml(ELUM_CRITERIA)
        criteria_layout.addWidget(criteria_text)
        criteria_close = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Close)
        criteria_close.rejected.connect(self._elum_criteria.reject)
        criteria_layout.addWidget(criteria_close)
        self._elum_criteria.resize(720, 640)
        ve.addWidget(self.bar_el)
        ve.addWidget(self.lbl_el)
        ve.addWidget(self.tbl_el, 1)
        ve.addWidget(self.b_send)

        self.plot = PlotPanel(figsize=(10, 8))
        self.plot.canvas.mpl_connect("button_press_event", self._click)
        array_page = QtWidgets.QWidget()
        array_layout = QtWidgets.QVBoxLayout(array_page)
        array_layout.addWidget(gs)
        array_layout.addWidget(self.tree)
        array_layout.addLayout(hr)
        array_layout.addWidget(self.status)
        array_layout.addLayout(vs)
        array_layout.addStretch()
        elum_page = QtWidgets.QWidget()
        elum_layout = QtWidgets.QVBoxLayout(elum_page)
        elum_hint = QtWidgets.QLabel("Select an optimized setup in Array + RDT first; ELUM uses that setup.")
        elum_hint.setWordWrap(True)
        elum_layout.addWidget(elum_hint)
        elum_layout.addWidget(gel, 1)
        self.search_tabs = QtWidgets.QTabWidget()
        for title, page in (("Array + RDT", array_page), ("ELUM", elum_page)):
            scroll = QtWidgets.QScrollArea()
            scroll.setWidget(page)
            scroll.setWidgetResizable(True)
            self.search_tabs.addTab(scroll, title)
        extra_search_width = round(30 * self.logicalDpiX() / 72)
        self.search_tabs.setMinimumWidth(600 + extra_search_width)
        self.search_tabs.setMaximumWidth(700 + extra_search_width)
        lay = QtWidgets.QHBoxLayout(self)
        lay.addWidget(self.search_tabs)
        lay.addWidget(self.plot, 1)

    # ---- config
    def set_config(self, cfg):
        if self._job is not None:
            self._job.update(cancel=True, stale=True)
        # levels unchecked by hand stay unchecked; new ones come checked, except with another beam than the first
        # (a contaminant / isomeric beam's channel), which come unchecked; checked by hand they stay checked
        off, on_extra = self._unpicked_keys(), self._picked_keys()
        first = self.cfg is None
        self.cfg = cfg
        if cfg is None:
            return
        self.chk_fixE.setText(f"fix the beam energy at the config.jsonc value, {cfg.beam_E_MeVu:g} MeV/u")
        if first:
            E = cfg.beam_E_MeVu
            self.sp_e1.setValue(max(0.5, E - 3))
            self.sp_e2.setValue(min(15.0, E + 3))
            if cfg.elum.type == "stub":
                self.sp_eld.setValue(cfg.elum.perpDist)
            self.cmb_el.setCurrentText(cfg.elum.type)
            self._el_type()
        self.sp_eld.setMaximum(cfg.bore_mm - 0.1)
        self._reset_elum_loops()
        self._clear_elum()
        self.tree.blockSignals(True)
        self.tree.clear()
        for i, R in enumerate(cfg.channels):  # every (reaction, beam); key = channel index
            if not R.enabled:
                continue
            arrs = ", ".join(A.name for A in kinematics.reaching_arrays(cfg, R))
            top = QtWidgets.QTreeWidgetItem([R.name, arrs])
            top.setFlags(top.flags() | Qt.ItemFlag.ItemIsUserCheckable | Qt.ItemFlag.ItemIsAutoTristate)
            for L in R.levels:
                it = QtWidgets.QTreeWidgetItem([f"Ex {L[0]:g} MeV", ""])
                it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                key = (R.name, float(L[0]))
                on = key not in off if R.bi == 0 else key in on_extra
                it.setCheckState(0, Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)
                it.setData(0, Qt.ItemDataRole.UserRole, (i, float(L[0])))
                top.addChild(it)
            self.tree.addTopLevelItem(top)
            top.setExpanded(True)
        self.tree.blockSignals(False)
        self.tree.resizeColumnToContents(0)
        two = any(A.enabled and A.firstPos < 0 for A in cfg.arrays) and any(A.enabled and A.firstPos > 0 for A in cfg.arrays)
        self.cmb_goal.setEnabled(two)
        if not two:
            self.cmb_goal.setCurrentIndex(0)
        self._fill_table()

    def _keys(self, checked):
        """(channel name, Ex) of the levels in the tree that are (checked=True) / are not checked."""
        out = set()
        if self.cfg is None:
            return out
        for t in range(self.tree.topLevelItemCount()):
            top = self.tree.topLevelItem(t)
            for c in range(top.childCount()):
                it = top.child(c)
                if (it.checkState(0) == Qt.CheckState.Checked) == checked:
                    i, ex = it.data(0, Qt.ItemDataRole.UserRole)
                    if i < len(self.cfg.channels):
                        out.add((self.cfg.channels[i].name, ex))
        return out

    def _unpicked_keys(self):
        return self._keys(False)

    def _picked_keys(self):
        return self._keys(True)

    def picks(self):
        p = {}
        for t in range(self.tree.topLevelItemCount()):
            top = self.tree.topLevelItem(t)
            for c in range(top.childCount()):
                it = top.child(c)
                if it.checkState(0) == Qt.CheckState.Checked:
                    i, ex = it.data(0, Qt.ItemDataRole.UserRole)
                    p.setdefault(i, []).append(ex)
        return p

    def _fixE(self, on):
        for w in (self.sp_e1, self.sp_e2, self.sp_es):
            w.setEnabled(not on)

    def ranges(self):
        B = (self.sp_b1.value(), max(self.sp_b1.value(), self.sp_b2.value()), self.sp_bs.value())
        if self.chk_fixE.isChecked():
            E = (self.cfg.beam_E_MeVu, self.cfg.beam_E_MeVu, 1.0)
        else:
            E = (self.sp_e1.value(), max(self.sp_e1.value(), self.sp_e2.value()), self.sp_es.value())
        return B, E

    def explain(self):
        d = QtWidgets.QDialog(self)
        d.setWindowTitle("How the setup optimization works")
        t = QtWidgets.QTextBrowser()
        t.setOpenExternalLinks(False)
        t.setHtml(OPTIMIZE_EXPLAIN.format(exp=optimize.EXP_DEG))
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(d.reject)
        v = QtWidgets.QVBoxLayout(d)
        v.addWidget(t)
        v.addWidget(bb)
        d.resize(720, 640)
        self._explain = d
        d.show()

    def make_problem(self):
        return optimize.Problem(self.cfg, self.picks(), optimize.WEIGHTS[self.cmb_w.currentIndex()],
                                self.sp_len.value(), self.sp_gap.value(), True,
                                only={1: "up", 2: "down"}.get(self.cmb_goal.currentIndex()))

    # ---- the search (a thread; numpy releases the GIL)
    def run(self, wait=False):
        if self.cfg is None or self._job is not None or getattr(self.window(), "_closing", False):
            return
        try:
            self.problem = self.make_problem()
        except ValueError as e:
            self.status.setText(f'<span style="color:#ec4647">{e}</span>')
            return
        B, E = self.ranges()
        problem, step = self.problem, self.sp_step.value()
        job = {"k": 0, "n": 1, "cancel": False, "result": None, "error": None, "t0": time.time(),
               "stale": False}

        def work():
            try:
                job["result"] = problem.search(B, E, step=step,
                                                    progress=lambda k, n: job.update(k=k, n=n),
                                                    cancel=lambda: job["cancel"])
            except Exception as e:          # shown in the status line
                job["error"] = repr(e)
        self._job = job
        self.b_run.setEnabled(False)
        self.b_stop.setEnabled(True)
        self.status.setText("searching…")
        th = threading.Thread(target=work, daemon=True)
        job["thread"] = th
        th.start()
        if wait:                            # tests
            th.join()
            self._poll()
        else:
            self.poll.start()

    def stop(self):
        if self._job is not None:
            self._job["cancel"] = True
        self._cancel_elum()

    def _poll(self):
        job = self._job
        if job is None:
            self.poll.stop()
            return
        self.bar.setMaximum(max(job["n"], 1))
        self.bar.setValue(job["k"])
        if job["thread"].is_alive():
            return
        self.poll.stop()
        self._job = None
        self.b_run.setEnabled(True)
        self.b_stop.setEnabled(False)
        if getattr(self, "_shutdown", False) or job["stale"]:
            self.status.setText("Search discarded: closing or configuration changed.")
            return
        if job["error"]:
            self.status.setText(f'<span style="color:#ec4647">search failed: {job["error"]}</span>')
            return
        self.result = job["result"]
        r = self.result
        dt = time.time() - job["t0"]
        if not r.front:
            self.status.setText("no feasible setup in these ranges")
            self.redraw()
            return
        stopped = " (stopped)" if job["cancel"] else ""
        self.status.setText(f"{r.n_eval} (B, E) pairs in {dt:.1f} s{stopped}; {len(r.front)} setup(s) on the front"
                            + (" — click a point to select it" if len(r.front) > 1 else ""))
        self.select(optimize.best_point(r.front))

    # ---- selection
    def _goal_changed(self):
        """A different problem (the other array left out): search again."""
        if self.result is not None and self._job is None:
            self.run()

    def select(self, point, keep_BE=False):
        """keep_BE: refine the positions only, at the point's B and E (a point clicked on a score-vs-field curve)."""
        P = self.problem
        B, E = self.ranges()
        if keep_BE:
            b, e = point.setup.B, point.setup.E
            s = P.refine(point.setup, fix_E=True, bounds={"B": (b, b), "E": (e, e)})
        else:
            s = P.refine(point.setup, fix_E=self.chk_fixE.isChecked(), bounds={"B": B[:2], "E": E[:2]})
        ev = P.evaluate(s)
        self.selected = (point, s, ev)
        self.b_write.setEnabled(True)
        self.b_kin.setEnabled(self.kin is not None)
        self.b_el.setEnabled(True)
        self._clear_elum()
        self._telescope()
        self._fill_table()
        self.redraw()

    def _click(self, ev):
        if self.result is None or not self.result.front or ev.inaxes is None or ev.inaxes is not getattr(self, "ax_t", None):
            return
        ax = ev.inaxes
        best, dmin = None, 1e9
        single = self.problem.sides() != ["up", "down"]
        for p in (self.curve_points() if single else self.result.front):
            x, y = self._xy(p)
            px, py = ax.transData.transform((x, y))
            d = math.hypot(px - ev.x, py - ev.y)
            if d < dmin:
                best, dmin = p, d
        if best is not None and dmin < 30:
            self.select(best, keep_BE=single)          # a clicked field stays (refined: positions)

    def curve_points(self):
        """One array: the best point of each (B, E), the dots of the score-vs-field curves."""
        side = self.problem.sides()[0]
        best = {}
        for p in self.result.points:
            v = p.s_up if side == "up" else p.s_down
            k = (p.setup.B, p.setup.E)
            if k not in best or v > best[k][0]:
                best[k] = (v, p)
        for p in self.result.front:              # the overall best stands for its (B, E)
            best[(p.setup.B, p.setup.E)] = (0, p)
        return [p for _, p in best.values()]

    def _xy(self, p):
        if self.problem.sides() == ["up", "down"]:
            return p.s_up, p.s_down
        return p.setup.B, (p.s_up if p.s_up is not None else p.s_down)

    @staticmethod
    def _floats(text):
        out = []
        for tok in re.split(r"[,\s]+", text.strip()):
            try:
                v = float(tok)
            except ValueError:
                continue
            if v > 0:
                out.append(v)
        return out

    def _telescope(self):
        self.tele = None
        self.tbl_t.setRowCount(0)
        if self.selected is None:
            return
        _, s, ev = self.selected
        try:
            rows, best = self.problem.telescope_choice(s, self._floats(self.ed_dE.text()), self._floats(self.ed_E.text()),
                                                       recoil.Tables(self.problem.config_for(s)), ev)
        except ImportError:
            self.status.setText(self.status.text() + " — ΔE–E needs pycatima")
            return
        self.tele = (rows, best)
        self.tbl_t.setRowCount(len(rows))
        for k, r in enumerate(rows):
            vals = [f"{r['dE']:g} + {r['E']:g}", "yes" if r["punch"] else "no", "yes" if r["stop"] else "no",
                    f"{r['metric']:.3f}" if r["metric"] == r["metric"] else "—"]
            tip = "; ".join(f"{n} Ex {x:g}: {why}" for n, x, why in r["fails"]) or "every covered heavy recoil passes"
            for j, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                it.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                it.setToolTip(tip)
                if k == best:
                    f = it.font()
                    f.setBold(True)
                    it.setFont(f)
                self.tbl_t.setItem(k, j, it)
        self._fill_table()

    def _fill_table(self):
        c = self.cfg
        if c is None:
            return
        rows = [("|B| [T]", f"{abs(c.B_T):g}"), ("beam E [MeV/u]", f"{c.beam_E_MeVu:g}")]
        P = self.problem
        ups = [A for A in c.arrays if A.enabled and A.firstPos < 0]
        downs = [A for A in c.arrays if A.enabled and A.firstPos > 0]
        for A in ups + downs:
            rows.append((f"{A.name} firstPos [mm]", f"{A.firstPos:g}"))
        rows.append(("recoil pos [mm]", f"{c.recoil_pos:g}"))
        rows.append(("recoil ΔE + E [µm]", f"{c.recoil_dE_um:g} + {c.recoil_E_um:g}"))
        sel = []
        if self.selected is not None and P is not None:
            _, s, ev = self.selected
            sel = [f"{s.B:.3f}", f"{s.E:.3f}"]
            for A in ups + downs:                     # by side: the config may have been reloaded since
                f = s.up if A.firstPos < 0 else s.down
                sel.append("—" if f is None else f"{f:.1f}")
            sel.append(f"{s.zr:.1f}" + (" (after the array)" if P.A_down is not None and s.zr > s.down else ""))
            t = self.tele
            sel.append(f"{t[0][t[1]]['dE']:g} + {t[0][t[1]]['E']:g}" if t and t[1] is not None else "—")
        n = len(rows)
        extra = []
        if self.selected is not None and P is not None:
            _, s, ev = self.selected
            for side in P.sides():
                extra.append((f"score: {P.array(side).name}", "", f"{ev[side]:.2f}"))
            for (i, ex), d in sorted(ev["per"].items()):
                extra.append((f"{c.channels[i].name} Ex {ex:g}", "", f"{d['degrees']:.1f}° covered"))
        self.tbl.setRowCount(n + len(extra))
        for k, (name, cv) in enumerate(rows):
            for j, v in enumerate((name, cv, sel[k] if k < len(sel) else "")):
                self.tbl.setItem(k, j, QtWidgets.QTableWidgetItem(v))
        for k, (name, cv, v) in enumerate(extra):
            for j, x in enumerate((name, cv, v)):
                self.tbl.setItem(n + k, j, QtWidgets.QTableWidgetItem(x))

    # ---- drawing
    def redraw(self):
        fig = self.plot.fig
        fig.clear()
        self.ax_t = None
        if self.result is None or self.problem is None:
            self.plot.canvas.draw_idle()
            return
        P, r = self.problem, self.result
        gsp = fig.add_gridspec(2, 2, height_ratios=[3, 2])
        ax_t, ax_l, ax_c = fig.add_subplot(gsp[0, 0]), fig.add_subplot(gsp[0, 1]), fig.add_subplot(gsp[1, :])
        self.ax_t = ax_t
        two = P.sides() == ["up", "down"]
        if two:
            xs = [p.s_up for p in r.points]
            ys = [p.s_down for p in r.points]
            ax_t.scatter(xs, ys, s=8, color=NEUTRAL, alpha=0.5, label="best per (B, E)", lw=0)
            fx = [p.s_up for p in r.front]
            fy = [p.s_down for p in r.front]
            o = np.argsort(fx)
            ax_t.plot(np.array(fx)[o], np.array(fy)[o], "-o", color=SERIES[0], ms=6, lw=2, label="trade-off (front)")
            ax_t.set_xlabel(f"score: {P.A_up.name} array [weighted °]")
            ax_t.set_ylabel(f"score: {P.A_down.name} array [weighted °]")
            ax_t.set_title("trade-off (click a point)")
        else:
            side = P.sides()[0]
            cps = self.curve_points()
            Es = sorted({p.setup.E for p in cps})
            for k, e in enumerate(Es):
                pts = sorted(self._xy(p) for p in cps if p.setup.E == e)
                ax_t.plot([x for x, _ in pts], [y for _, y in pts], "-o", color=SERIES[k % len(SERIES)], lw=1.5, ms=3.5,
                          label=f"{e:g} MeV/u" if len(Es) <= 8 else None)
            ax_t.set_xlabel("|B| [T]")
            ax_t.set_ylabel(f"score: {P.array(side).name} array [weighted °]")
            ax_t.set_title("best score vs field (click a point)")
        if self.selected is not None:                    # on the dot picked (its refined values: the table)
            x, y = self._xy(self.selected[0])
            ax_t.plot([x], [y], "o", ms=12, mfc="none", mec=SERIES[1], mew=2.5, label="selected")
        ax_t.grid(color=GRID)
        ax_t.legend(fontsize=8, loc="best")
        if self.selected is not None:
            self._draw_layout(ax_l)
            self._draw_coverage(ax_c)
        self.plot.remember_view()
        self.plot.canvas.draw_idle()

    def _draw_layout(self, ax):
        P = self.problem
        _, s, ev = self.selected
        c = self.cfg
        m1, m2 = P.magnet(s)
        ax.add_patch(matplotlib.patches.Rectangle(
            (m1, 0), m2 - m1, c.bore_mm, facecolor=NEUTRAL, alpha=0.12, lw=0,
            label=f"usable length {P.length:g} mm; bore radius {c.bore_mm:g} mm"))
        ax.plot([m1, m2], [c.bore_mm, c.bore_mm], color=NEUTRAL, lw=1, ls='--', label='bore wall')
        rids = sorted({i for (i, _) in ev["per"]})
        rmax = 0.0
        for t in P.tracks(s, ev):                        # first state, smallest covered thetaCM (as the bars below)
            col = SERIES[rids.index(t["rid"]) % len(SERIES)]
            name = self.cfg.channels[t["rid"]].name
            ax.plot(*t["light"], color=col, lw=1.3, label=f"{name} Ex {t['ex']:g}, θCM {t['th']:.1f}°: light")
            ax.plot(*t["heavy"], color=col, lw=1.3, ls="--", label="heavy")
            rmax = max(rmax, float(np.nanmax(t["light"][1])), float(np.nanmax(t["heavy"][1])))
        for A, f, col in ((P.A_up, s.up, "#5a5a5a"), (P.A_down, s.down, "#8a8a8a")):   # neutrals: colour = reaction
            if A is None or f is None:
                continue
            A2 = copy.copy(A)
            A2.firstPos = f
            for k, (z1, z2) in enumerate(kinematics.detector_spans(A2)):
                ax.add_patch(matplotlib.patches.Rectangle((z1, A.perp), z2 - z1, 3, color=col,
                                                          label=A.name if k == 0 else None))
        ax.plot([s.zr, s.zr], [c.recoil_innerR, c.recoil_outerR], color="#222222", lw=4, solid_capstyle="butt",
                label="recoil detector")
        ax.plot([0], [0], marker="|", ms=20, color="black", label="target")
        sel = self.tbl_el.currentRow() if self.tbl_el.selectionModel().hasSelection() else -1
        if 0 <= sel < len(getattr(self, "_el_show", [])):
            z = self._el_show[sel][0]
            g = self.elum_geo()
            if g.type == "stub":
                ax.plot([z, z + g.length], [g.perpDist, g.perpDist], color=SERIES[4], lw=4,
                        label="elum stub (selected row)")
                rmax = max(rmax, g.perpDist)
            else:
                inner, outer = (g.innerR, g.outerR) if g.type == "S1" else (0.0, g.radius)
                ax.plot([z, z], [inner, outer], color=SERIES[4], lw=4, solid_capstyle="butt",
                        label=f"elum {g.type} (selected row)")
                rmax = max(rmax, outer)
            for track in self._elum_tracks(s, z):
                col = SERIES[2] if track['isotope'] == 'd' else SERIES[3]
                if 'z' not in track:
                    ax.plot([], [], color=col, ls=':', label=f"elastic {track['isotope']}: no hits below 40°")
                    continue
                ax.plot(track['z'], track['r'], color=col, ls=':' if track['bound'] == 'min' else '-.', lw=1.6,
                        label=f"elastic {track['isotope']}, θCM {track['theta']:.2f}°, "
                              f"{track['bound']} turns {track['turns']:.3f}")
                ax.plot(track['z'][-1], track['r'][-1], 'o', color=col, ms=4)
                rmax = max(rmax, float(np.max(track['r'])))
        ax.set_xlim(m1 - 50, m2 + 50)
        ax.set_ylim(0, max(c.recoil_outerR * 1.4, rmax * 1.1, 15))
        ax.set_xlabel("z [mm]")
        ax.set_ylabel("distance from the axis [mm]")
        ax.set_title(f"layout: |B| {s.B:.2f} T, {s.E:.2f} MeV/u")
        ax.grid(color=GRID)
        ax.legend(fontsize=7, loc="upper right", framealpha=0.85)

    def _elum_tracks(self, s, z):
        g = self.elum_geo()
        g.pos = z
        c = self.problem.config_for(s)
        key = (s.key(), tuple(sorted(vars(g).items())), c.bore_mm,
               tuple((a, b, d, n) for a, b, d, n in c.material), tuple((b.A, b.Z, b.Ex_MeV) for b in c.beams), c.B_T)
        cached = getattr(self, '_elum_track_cache', None)
        if cached is not None and cached[0] == key:
            return cached[1]
        tracks = []
        sign = 1 if c.B_T > 0 else -1
        detector = elum.Elum(g, c.bore_mm)
        for R in configcheck.elastic_channels(c):
            if R.bi != 0:                      # the Optimize tab works with the main (first) beam
                continue
            isotope = {(2, 1): 'd', (12, 6): '¹²C'}.get((R.targetA, R.targetZ))
            if isotope is None:
                continue
            K = kinematics.Kinematics(c, R)
            sc = elum.scan(K, g, c.bore_mm, sign)
            accepted = np.flatnonzero((sc['frac'] > 0) & (sc['th'] < self.ELUM_THETA_CM_MAX))
            if not accepted.size:
                tracks.append({'isotope': isotope})
                continue
            theta = sc['th'][accepted]
            light = K.light(0.0, theta)
            rho = np.asarray(light['rho'], float)
            lab = np.radians(180 - np.asarray(light['thetaLab'], float))
            if g.type == 'stub':
                phis = np.radians(np.arange(360))
                hits, turns = detector.stub_hits(lab[:, None], phis[None, :], rho[:, None], sign)
            else:
                phis = np.array([0.0])
                hits, turns = detector.round_hits(lab[:, None], rho[:, None])
            # Stub scan turns are azimuthal means; find extrema over actual hits instead.
            candidates = np.flatnonzero(hits & np.isfinite(turns))
            if not candidates.size:
                tracks.append({'isotope': isotope})
                continue
            values = turns.ravel()[candidates]
            for bound, index in (('min', candidates[np.argmin(values)]),
                                 ('max', candidates[np.argmax(values)])):
                row, col = np.unravel_index(index, hits.shape)
                hit = detector.cal_hit(float(lab[row]), float(phis[col]), float(rho[row]), sign)
                if hit['code'] != elum.HIT:
                    continue
                z0 = float(np.asarray(light['z0'])[row])
                zz = np.linspace(0, hit['z'], max(200, int(hit['turns'] * 200)))
                rr = 2 * rho[row] * np.abs(np.sin(np.pi * zz / z0))
                tracks.append(dict(isotope=isotope, bound=bound, turns=hit['turns'],
                                   theta=float(theta[row]), phi=float(np.degrees(phis[col])), z=zz, r=rr))
        self._elum_track_cache = (key, tracks)
        return tracks

    def _draw_coverage(self, ax):
        P = self.problem
        _, s, ev = self.selected
        items = sorted(ev["per"].items())
        rids = sorted({i for (i, _), _ in items})
        for k, ((i, ex), d) in enumerate(items):
            th, cov = d["th"], d["covered"]
            if cov.any():
                edges = np.flatnonzero(np.diff(np.r_[0, cov.astype(int), 0]))
                for a, b in zip(edges[::2], edges[1::2]):
                    ax.add_patch(matplotlib.patches.Rectangle((th[a], k - 0.35), th[b - 1] - th[a] + (th[1] - th[0]), 0.7,
                                                              color=SERIES[rids.index(i) % len(SERIES)]))
            if cov.any():
                c_th = th[cov]
                lab = f"{c_th.min():.1f}–{c_th.max():.1f}°, total {d['degrees']:.1f}°"
            else:
                lab = "not covered"
            ax.text(181, k, lab, va="center", fontsize=7, color=TEXT2)
        ax.set_yticks(range(len(items)))
        ax.set_yticklabels([f"{self.cfg.channels[i].name} Ex {ex:g}" for (i, ex), _ in items], fontsize=8)
        ax.set_xlim(0, 215)
        ax.set_xticks(range(0, 181, 15))
        ax.set_ylim(-0.6, len(items) - 0.4)
        ax.invert_yaxis()
        ax.set_xlabel("θCM [deg]")
        ax.set_title("θCM covered (light on an array and heavy on the recoil detector), refined setup; right: "
                     "min–max and total covered θCM", fontsize=9)
        ax.grid(color=GRID, axis="x")

    # ---- elum
    def elum_geo(self):
        t = self.cmb_el.currentText()
        g = copy.copy(self.cfg.elum) if self.cfg.elum.type == t else configcheck.ElumGeo()
        if self.cfg.elum.type != t:
            g.type = t
            for k, v in ELUM_DEFAULTS[t].items():
                setattr(g, k, v)
        if g.type == "stub":
            g.perpDist = self.sp_eld.value()
        g.maxLoops = self.sp_el_loops.value()
        g.enabled = True
        return g

    def _clear_elum(self, *_):
        self._cancel_elum()                 # its result would belong to the old setup
        self._elum_track_cache = None
        self.elum_rows = []
        self._el_show = []
        self.tbl_el.setRowCount(0)
        self.lbl_el.clear()
        self.redraw()

    def show_elum_criteria(self):
        self._update_elum_gate()
        self._elum_criteria.show()
        self._elum_criteria.raise_()
        self._elum_criteria.activateWindow()

    def _update_elum_gate(self):
        if self.cfg is None:
            return
        self.lbl_el_gate.setText(
            f"Elastic acceptance: θCM < {self.ELUM_THETA_CM_MAX:g}°; maxLoops = {self.elum_geo().maxLoops} "
            f"(turns ≤ limit); bore radius = {self.cfg.bore_mm:g} mm. "
            "Hits reaching the bore wall before Elum are excluded.")

    def _reset_elum_loops(self):
        if self.cfg is None:
            return
        limit = self.cfg.elum.maxLoops if self.cfg.elum.type == self.cmb_el.currentText() else 3
        with QtCore.QSignalBlocker(self.sp_el_loops):
            self.sp_el_loops.setValue(limit)
        self._update_elum_gate()

    def _el_loops_changed(self, *_):
        self._update_elum_gate()
        self._clear_elum()

    def _el_type(self, *_):
        self._reset_elum_loops()
        stub = self.cmb_el.currentText() == "stub"
        self.lbl_eld.setVisible(stub)
        self.sp_eld.setVisible(stub)
        self.tbl_el.horizontalHeaderItem(0).setText("z start [mm]" if stub else "z [mm]")
        self.tbl_el.setToolTip("Elastic acceptance for the selected optimized field and beam energy, not the saved setup. "
                              "Separate θCM bands are separated by semicolons. "
                              "For a stub, z is its upstream edge; hits span its full length. "
                              "Select a row to show minimum- and maximum-turn elastic d and ¹²C paths below θCM 40°. "
                              "Elastic paths ignore interception by the arrays and recoil detector.")
        self._clear_elum()

    def find_elum(self, wait=False):
        """Search elum positions on a thread (audit P2: no event pumping); _poll_elum shows the result.
        wait: block until done (tests)."""
        if self.selected is None or self._el_job is not None or getattr(self.window(), "_closing", False):
            return
        P = self.problem
        _, s, ev = self.selected
        g = self.elum_geo()
        m1, m2 = P.magnet(s)
        dz = self.sp_elz.value()
        z0 = max(g.blockerGap + 1, 10.0) if g.type != "stub" else 10.0
        zs = np.arange(dz * math.ceil(max(z0, m1) / dz), m2 + 1e-9, dz)        # on multiples of the step
        theta_max = self.ELUM_THETA_CM_MAX
        job = {"k": 0, "n": 1, "what": "positions checked", "cancel": False, "stale": False,
               "result": None, "error": None}

        def step(k, n, what):
            if job["cancel"]:
                raise _ElumCancelled()
            job.update(k=k, n=n, what=what)

        def work():
            try:
                job["result"] = _elum_positions(P, s, ev, g, zs, theta_max, step)
            except _ElumCancelled:
                job["stale"] = True
            except Exception as e:          # shown in the elum label
                job["error"] = repr(e)
        self._el_job = job
        self.b_el.setEnabled(False)
        self.bar_el.setVisible(True)
        th = threading.Thread(target=work, daemon=True)
        job["thread"] = th
        th.start()
        if wait:
            th.join()
            self._poll_elum()
        else:
            self.el_poll.start()

    def _poll_elum(self):
        job = self._el_job
        if job is None:
            self.el_poll.stop()
            return
        self.bar_el.setMaximum(max(job["n"], 1))
        self.bar_el.setValue(job["k"])
        self.bar_el.setFormat(f"{job['what']}: %v / %m")
        if job["thread"].is_alive():
            return
        self.el_poll.stop()
        self._el_job = None
        self.bar_el.setVisible(False)
        self.b_el.setEnabled(self.selected is not None)
        if getattr(self, "_shutdown", False) or job["stale"]:
            return
        if job["error"]:
            self.lbl_el.setText(f'<span style="color:#ec4647">elum search failed: {job["error"]}</span>')
            return
        self._show_elum(*job["result"])

    def _cancel_elum(self):
        if self._el_job is not None:
            self._el_job.update(cancel=True, stale=True)

    def _show_elum(self, rows, show):
        self.elum_rows = rows
        accepted_z = {z for z, _ in show}
        iv = optimize.intervals([dict(row, allowed=row["z"] in accepted_z) for row in rows])
        gate = f"θCM < {self.ELUM_THETA_CM_MAX:g}°"
        self.lbl_el.setText((f"allowed z ({gate}): " + ", ".join(
            f"{a:g}–{b:g} mm" if b > a else f"{a:g} mm" for a, b in iv))
            if iv else f"No non-blocking position has elastic acceptance with {gate}.")
        self._el_show = show
        self.tbl_el.clearSelection()
        self.tbl_el.setRowCount(len(show))
        for k, (z, rr) in enumerate(show):
            bands = "; ".join(f"{lo:.2f} – {hi:.2f}" for lo, hi in rr["bands"])
            vals = [f"{z:g}", bands, f"{rr['sigma']:.4g}", f"{rr['e'][0]:.2f} – {rr['e'][1]:.2f}"]
            for j, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                it.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                self.tbl_el.setItem(k, j, it)

    def send_elum(self):
        k = self.tbl_el.currentRow()
        if self.ela is None or not (0 <= k < len(getattr(self, "_el_show", []))):
            return
        z = self._el_show[k][0]
        g = self.elum_geo()
        self.ela.cmb_type.setCurrentText(g.type)
        self.ela.sp_pos.setValue(z)
        self.ela.sp_loops.setValue(g.maxLoops)
        self.ela.sp_thk.setValue(g.thickness)
        if g.type == "stub":
            self.ela.sp_perp.setValue(g.perpDist)
            self.ela.sp_phi.setValue(g.phi)
        else:
            self.ela.sp_gap.setValue(g.blockerGap)
        c = self.problem.config_for(self.selected[1])
        for i, R in enumerate(self.ela.channels):
            if (R.targetA, R.targetZ) == (c.targetA, c.targetZ):
                self.ela.cmb.setCurrentIndex(i)
                break

    # ---- write
    def changes(self):
        """The selected setup as [(config path, value)]: B_T (the config's sign), beam E_MeVu, recoil pos_mm,
        firstPos_mm of the arrays, and the chosen dE_um / E_um."""
        P = self.problem
        _, s, _ = self.selected
        sign = 1 if self.cfg.B_T >= 0 else -1
        ed = [(["field", "B_T"], round(sign * s.B, 3)), (["beam", "E_MeVu"], round(s.E, 3)),
              (["detectors", "recoil", "pos_mm"], round(s.zr, 1))]
        for A, f in ((P.A_up, s.up), (P.A_down, s.down)):
            if A is not None and f is not None:
                ed.append((["detectors", "arrays", P.cfg.arrays.index(A), "firstPos_mm"], round(f, 1)))
        t = self.tele
        if t and t[1] is not None:
            for k, v in (("dE_um", t[0][t[1]]["dE"]), ("E_um", t[0][t[1]]["E"])):
                ed.append((["detectors", "recoil", k], int(v) if float(v).is_integer() else v))
        return ed

    def to_kinematics(self):
        if self.kin is None or self.selected is None:
            return
        if not self.kin.apply_design([(tuple(k), v) for k, v in self.changes()]):
            return
        # the r-z thetaCM of a level (per config reaction) = its covered minimum; the first beam's channel wins
        per = sorted(self.selected[2]["per"].items(), key=lambda kv: -self.cfg.channels[kv[0][0]].bi)
        for (ci, ex), coverage in per:
            covered = coverage["th"][coverage["covered"]]
            i = self.cfg.channels[ci].ri
            if not covered.size or self.kin.dcfg is None or not 0 <= i < len(self.kin.dcfg.reactions):
                continue
            if i not in self.kin.levels:
                self.kin.levels[i] = [[row[0], "", "config", TH_RZ, row[3]]
                                      for row in self.kin.dcfg.reactions[i].levels]
            for level in self.kin.levels[i]:
                if abs(level[0] - ex) < 0.0001:
                    level[3] = float(covered.min())
        if self.show_tab:
            self.show_tab(self.kin)

    def config_edits(self, text, source):
        ed = self.changes()
        for keys, v in ed:
            add = keys[-1] in ("dE_um", "E_um")
            text = configedit.set_value(text, source, keys, configedit.literal(float(v) if isinstance(v, float) else v),
                                        add=add)
        return text

    def write_config(self):
        if self.setup is None or self.selected is None:
            return
        if not self.setup.require_valid():
            return
        ed = self.setup.editor
        text = ed.toPlainText()
        try:
            new = self.config_edits(text, str(self.setup.path))
            configcheck.load_text(new, str(self.setup.path), allow_empty_levels=True)
        except (jsonc.Error, KeyError, IndexError) as e:
            QtWidgets.QMessageBox.warning(self, "Write to config.jsonc", str(e))
            return
        saved = True
        if new != text:
            ed.set_text_undoable(new)
            saved = self.setup.save()
            self.setup.validate()
        self.status.setText(self.status.text().split(" — written")[0]
                            + (" — written to config.jsonc (saved)" if saved else
                               " — written to the Setup editor, but saving config.jsonc FAILED"))


class KinematicsTab(QtWidgets.QWidget):
    """Design tab: a working copy ("design") of the config — field, beam, target, array positions (and
    on/off), recoil position, reactions
    and their levels — drawn as e-z, thetaCM-z and r-z without Monte Carlo; "Write to config.jsonc" puts
    the changes into the Setup editor (only what changed; comments kept; one Ctrl+Z there undoes it)."""

    settings_changed = QtCore.pyqtSignal()

    SIDES = ["both", "upstream", "downstream"]

    def __init__(self, parent=None):
        super().__init__(parent)
        self.cfg = None              # the config in the Setup editor (configcheck.Config)
        self.design = None           # the working copy: a parsed config dict
        self.dcfg = None             # configcheck.Config of the design (last valid)
        self.design_err = None
        self.dirty = False
        self.setup = None            # SetupTab, set by MainWindow
        self.levels = {}             # reaction index -> [[Ex, jp, source, thetaCM_rz, width], ...]
        self.synced = None           # the parsed config the design last followed
        self._design_generation = 0
        self._iaea_request = None

        self.cmb = QtWidgets.QComboBox()
        self.cmb.setToolTip("the reaction drawn and edited here")
        self.cmb.currentIndexChanged.connect(self._reaction_selected)
        self.ed_lines = QtWidgets.QLineEdit("10, 20, 30, 40, 50")
        self.ed_lines.setToolTip("thetaCM lines on the e-z plot [deg] (on-axis limit, as heliosmatics)")
        self.ed_lines.editingFinished.connect(self.redraw)
        self.chk_bore = QtWidgets.QCheckBox("bore limit", checked=True)
        self.chk_bore.toggled.connect(self.redraw)

        self.note = QtWidgets.QLabel()
        self.plot = PlotPanel(figsize=(12, 5))

        # ---- levels table
        self.table = QtWidgets.QTableWidget()
        self.table.setHorizontalHeader(RichHeader(Qt.Orientation.Horizontal, self.table))   # E<sub>b</sub> … labels
        self.table.setMinimumHeight(150)
        self.table.itemChanged.connect(self._edited)
        lv = QtWidgets.QHBoxLayout()
        b_add = QtWidgets.QPushButton("+ Ex")
        b_add.setToolTip("add a level (then type its Ex in the table)")
        b_add.clicked.connect(self._add)
        b_del = QtWidgets.QPushButton("− selected")
        b_del.clicked.connect(self._remove)
        b_cfg = QtWidgets.QPushButton("Ex from config")
        b_cfg.setToolTip("back to this reaction's levels in config.jsonc")
        b_cfg.clicked.connect(self._from_config)
        self.btn_iaea = QtWidgets.QPushButton("Load IAEA levels")
        self.btn_iaea.setToolTip("levels of the heavy recoil from IAEA LiveChart: the cache (iaea/ next to the config) first,\n"
                                 "fetched only when it is not in the cache; added to the list (Ex already there are kept)")
        self.btn_iaea.clicked.connect(self._load_iaea)
        self.cmb_flt = QtWidgets.QComboBox()
        self.cmb_flt.addItems(["all", "known", "+", "-", "+all", "-all"])
        self.cmb_flt.setToolTip("all: every level; known: firm Jπ; + / -: firm parity; +all / -all: firm or tentative parity")
        self.sp_maxEx = QtWidgets.QDoubleSpinBox(minimum=0, maximum=50, value=5, decimals=2, singleStep=0.5, suffix=" MeV")
        self.sp_maxEx.setToolTip("IAEA levels up to this Ex")
        for w in [QtWidgets.QLabel("Levels"), b_add, b_del, b_cfg, QtWidgets.QLabel("   "), self.btn_iaea,
                  QtWidgets.QLabel("filter"), self.cmb_flt, QtWidgets.QLabel("Ex ≤"), self.sp_maxEx]:
            lv.addWidget(w)
        lv.addStretch(1)
        self.lbl_lv = QtWidgets.QLabel()
        self.redraw_timer = QtCore.QTimer(self, singleShot=True, interval=300)
        self.redraw_timer.timeout.connect(self.redraw)

        lv_page = QtWidgets.QWidget()
        bl = QtWidgets.QVBoxLayout(lv_page)
        bl.setContentsMargins(0, 0, 0, 0)
        bl.addLayout(lv)
        bl.addWidget(self.lbl_lv)
        bl.addWidget(self.table, 1)

        # ---- thetaCM per detector (heliosmatics' thetaCM calculator), for the design and the reaction above
        self.cmb_dex = QtWidgets.QComboBox(editable=True)
        self.cmb_dex.setToolTip("Ex [MeV]: pick a level of the table or type any value")
        self.cmb_dex.setMinimumWidth(110)
        self.cmb_dex.lineEdit().editingFinished.connect(self._fill_dets)
        self.cmb_dex.activated.connect(lambda _: self._fill_dets())
        self.sp_thgate = QtWidgets.QDoubleSpinBox(minimum=0, maximum=90, value=10, decimals=1, singleStep=1, suffix="°")
        self.sp_thgate.setToolTip("thetaCM gate: only thetaCM above this (as the simChecker gate thetaCM > 10)")
        self.sp_xgate = QtWidgets.QDoubleSpinBox(minimum=1, maximum=100, value=95, decimals=0, singleStep=5, suffix=" %")
        self.sp_xgate.setToolTip("X gate: the central part of each detector used (cuts (100 - X)/2 % at each end)")
        for w in (self.sp_thgate, self.sp_xgate):
            w.valueChanged.connect(lambda _: self._fill_dets())
        dh = QtWidgets.QHBoxLayout()
        for w in [QtWidgets.QLabel("Ex"), self.cmb_dex, QtWidgets.QLabel("   θCM gate >"), self.sp_thgate,
                  QtWidgets.QLabel("   X gate"), self.sp_xgate]:
            dh.addWidget(w)
        dh.addStretch(1)
        self.det_table = QtWidgets.QTableWidget()
        self.det_table.setHorizontalHeader(RichHeader(Qt.Orientation.Horizontal, self.det_table))
        self.det_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.lbl_det = QtWidgets.QLabel()
        det_page = QtWidgets.QWidget()
        dl = QtWidgets.QVBoxLayout(det_page)
        dl.setContentsMargins(0, 0, 0, 0)
        dl.addLayout(dh)
        dl.addWidget(self.lbl_det)
        dl.addWidget(self.det_table, 1)
        self._det_ctx = None                         # (K, arrays) of the last redraw

        bottom = QtWidgets.QTabWidget()
        bottom.addTab(lv_page, "Levels")
        bottom.addTab(det_page, "θCM per detector")
        self.bottom_tabs = bottom
        vsplit = QtWidgets.QSplitter(Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        vsplit.addWidget(bottom)
        vsplit.setStretchFactor(0, 3)
        vsplit.setStretchFactor(1, 1)

        # ---- design panel
        self.panel = self._build_panel()
        scroll = QtWidgets.QScrollArea()
        scroll.setWidget(self.panel)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
        scroll.setMinimumWidth(290)
        scroll.setMaximumWidth(380)
        left = QtWidgets.QWidget()
        lv2 = QtWidgets.QVBoxLayout(left)
        lv2.setContentsMargins(0, 0, 0, 0)
        lv2.addWidget(self.head)
        lv2.addWidget(scroll, 1)
        left.setMaximumWidth(380)
        hsplit = QtWidgets.QSplitter()
        hsplit.addWidget(left)
        hsplit.addWidget(vsplit)
        hsplit.setStretchFactor(0, 1)
        hsplit.setStretchFactor(1, 1)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(hsplit, 1)

    # ================================================================ design panel
    def _spin(self, lo, hi, dec, step, suffix=""):
        sp = QtWidgets.QDoubleSpinBox(minimum=lo, maximum=hi, decimals=dec, singleStep=step, suffix=suffix)
        sp.setKeyboardTracking(False)          # one change per typed number, not per key
        return sp

    def _build_panel(self):
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        self.bind = []                         # (widget, key path, kind)

        g = QtWidgets.QGroupBox("Reaction")
        f = QtWidgets.QFormLayout(g)
        self.ed_light = QtWidgets.QLineEdit()
        self.ed_light.setToolTip("the light particle (p, d, t, 3He, a, ...); heavy = beam + target − light")
        self.cmb_side = QtWidgets.QComboBox()
        self.cmb_side.addItems(self.SIDES)
        self.chk_ren = QtWidgets.QCheckBox("enabled")
        # several beams: every reaction runs with every beam; the plots and the table show one beam's channel
        self.cmb_beam = QtWidgets.QComboBox()
        self.cmb_beam.setToolTip("the beam whose channel of this reaction is drawn (plots, levels table, θCM per detector);\n"
                                 "the levels are the reaction's, the same rows for every beam")
        self.cmb_beam.currentIndexChanged.connect(lambda _: self.redraw())
        self.chk_others = QtWidgets.QCheckBox("other beams on e–z (grey)", checked=True)
        self.chk_others.setToolTip("the e–z curves of this reaction's levels with the other beams, to see where they overlap")
        self.chk_others.toggled.connect(lambda _: self.redraw())
        self.lbl_beam = QtWidgets.QLabel("drawn with beam")
        f.addRow(self.cmb)
        f.addRow("light", self.ed_light)
        f.addRow("side", self.cmb_side)
        f.addRow("", self.chk_ren)
        f.addRow(self.lbl_beam, self.cmb_beam)
        f.addRow("", self.chk_others)
        for wb in (self.lbl_beam, self.cmb_beam, self.chk_others):
            wb.setVisible(False)
        rb = QtWidgets.QHBoxLayout()
        b_new = QtWidgets.QPushButton("+ reaction")
        b_new.setToolTip("add a reaction (beam + target → light + heavy) to the design")
        b_new.clicked.connect(self._new_reaction)
        self.btn_rdel = QtWidgets.QPushButton("remove")
        self.btn_rdel.setToolTip("remove a reaction added here (not yet in config.jsonc); disable the others instead")
        self.btn_rdel.clicked.connect(self._remove_reaction)
        rb.addWidget(b_new)
        rb.addWidget(self.btn_rdel)
        f.addRow(rb)
        self.ed_light.editingFinished.connect(lambda: self._set_reaction("light", self.ed_light.text().strip()))
        self.cmb_side.currentTextChanged.connect(lambda t: self._set_reaction("side", t))
        self.chk_ren.toggled.connect(lambda b: self._set_reaction("enabled", b))
        v.addWidget(g)


        g = QtWidgets.QGroupBox("Field, beam, target")
        f = QtWidgets.QFormLayout(g)
        self.sp_B = self._spin(-10, 10, 3, 0.1, " T")
        self.ed_beam = QtWidgets.QLineEdit()
        self.ed_beam.setToolTip("beam isotopes, separated by commas (a cocktail / contaminated or isomeric beam): "
                                "every reaction runs with every beam")
        self.ed_beamEx = QtWidgets.QLineEdit()
        self.ed_beamEx.setToolTip("excitation energy of each beam [MeV], one per isotope (empty = all 0)")
        self.ed_frac = QtWidgets.QLineEdit()
        self.ed_frac.setToolTip("relative intensity of each beam, one per isotope (empty = all 1)")
        self.sp_E = self._spin(0.01, 500, 3, 0.5, " MeV/u")
        self.ed_target = QtWidgets.QLineEdit()
        f.addRow("B", self.sp_B)
        f.addRow("beams", self.ed_beam)
        f.addRow("beam Ex [MeV]", self.ed_beamEx)
        f.addRow("fractions", self.ed_frac)
        f.addRow("energy", self.sp_E)
        f.addRow("target", self.ed_target)
        self.bind += [(self.sp_B, ("field", "B_T"), "num"), (self.ed_beam, ("beam", "isotopes"), "beams"),
                      (self.ed_beamEx, ("beam", "Ex_MeV"), "list"), (self.ed_frac, ("beam", "fractions"), "list"),
                      (self.sp_E, ("beam", "E_MeVu"), "num"), (self.ed_target, ("target", "isotope"), "str")]
        v.addWidget(g)

        self.arrays_box = QtWidgets.QVBoxLayout()
        v.addLayout(self.arrays_box)
        self.array_widgets = []

        g = QtWidgets.QGroupBox("Recoil detector")
        f = QtWidgets.QFormLayout(g)
        self.sp_rpos = self._spin(-5000, 5000, 1, 10, " mm")
        f.addRow("position", self.sp_rpos)
        self.bind += [(self.sp_rpos, ("detectors", "recoil", "pos_mm"), "num")]
        v.addWidget(g)

        self.head = QtWidgets.QWidget()
        hv = QtWidgets.QVBoxLayout(self.head)
        hv.setContentsMargins(0, 0, 0, 0)
        self.lbl_design = QtWidgets.QLabel()
        self.lbl_design.setWordWrap(True)
        self.lbl_design.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        bb = QtWidgets.QHBoxLayout()
        b_reset = QtWidgets.QPushButton("Reset to config")
        b_reset.setToolTip("drop every change made here (design, reactions, levels)")
        b_reset.clicked.connect(self.reset_design)
        self.btn_write = QtWidgets.QPushButton("Write to config.jsonc")
        self.btn_write.setToolTip("write the changes into config.jsonc and save it: changed values are replaced where\n"
                                  "they are, new reactions appended, levels rewritten (rows kept as written where the Ex\n"
                                  "stays); comments kept. Ctrl+Z in the Setup editor (then Save) takes it back.")
        self.btn_write.clicked.connect(self._write)
        bb.addWidget(b_reset)
        bb.addWidget(self.btn_write)
        hv.addLayout(bb)
        self.lbl_design.setMinimumHeight(2 * self.lbl_design.fontMetrics().height() + 4)
        self.lbl_design.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignLeft)
        hv.addWidget(self.lbl_design)
        self.note.setWordWrap(True)
        self.note.hide()
        hv.addWidget(self.note)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel("θCM lines"))
        row.addWidget(self.ed_lines, 1)
        row.addWidget(self.chk_bore)
        hv.addLayout(row)
        v.addStretch(1)

        for wdg, path, kind in self.bind:
            self._connect(wdg, path, kind)
        return w

    def _connect(self, wdg, path, kind):
        if kind == "num":
            wdg.valueChanged.connect(lambda val, p=path: self._set(p, val))
        elif kind == "bool":
            wdg.toggled.connect(lambda b, p=path: self._set(p, b))
        elif kind == "str":
            wdg.editingFinished.connect(lambda w=wdg, p=path: self._set(p, w.text().strip()))
        elif kind == "list":
            wdg.editingFinished.connect(lambda w=wdg, p=path: self._set_list(p, w))
        elif kind == "beams":
            wdg.editingFinished.connect(lambda w=wdg, p=path: self._set_beams(p, w))

    def _build_arrays(self):
        """One group per array of the design (rebuilt when the number of arrays changes)."""
        n = len(self.design.get("detectors", {}).get("arrays", [])) if self.design else 0
        if len(self.array_widgets) == n:
            return
        while self.arrays_box.count():
            it = self.arrays_box.takeAt(0)
            if it.widget():
                it.widget().deleteLater()
        self.bind = [b for b in self.bind if b[1][:2] != ("detectors", "arrays")]
        self.array_widgets = []
        for k in range(n):
            g = QtWidgets.QGroupBox()
            f = QtWidgets.QFormLayout(g)
            en = QtWidgets.QCheckBox("enabled")
            fp = self._spin(-5000, 5000, 1, 10, " mm")
            fp.setToolTip("edge nearest the target; < 0 upstream, > 0 downstream")
            f.addRow(en)
            f.addRow("first position", fp)
            base = ("detectors", "arrays", k)
            items = [(en, base + ("enabled",), "bool"), (fp, base + ("firstPos_mm",), "num")]
            for wdg, path, kind in items:
                self._connect(wdg, path, kind)
            self.bind += items
            self.array_widgets.append(g)
            self.arrays_box.addWidget(g)

    def _get(self, path):
        d = self.design
        for k in path:
            d = d[k]
        return d

    def _fill_widgets(self):
        if self.design is None:
            return
        self._build_arrays()
        for k, g in enumerate(self.array_widgets):
            A = self.design["detectors"]["arrays"][k]
            g.setTitle(f"Array: {A.get('name', k)}")
        for wdg, path, kind in self.bind:
            try:
                v = self._get(path)
            except (KeyError, IndexError, TypeError):
                continue
            wdg.blockSignals(True)
            if kind == "num" and isinstance(v, (int, float)) and not isinstance(v, bool):
                wdg.setValue(v)
            elif kind == "bool":
                wdg.setChecked(bool(v))
            elif kind == "str":
                wdg.setText(str(v))
            elif kind in ("list", "beams") and isinstance(v, list):
                wdg.setText(", ".join(f"{x:g}" if isinstance(x, (int, float)) else str(x) for x in v))
            wdg.blockSignals(False)
        self._fill_reaction()

    def _fill_reaction(self):
        i = self.cmb.currentIndex()
        rs = self.design.get("reactions", []) if self.design else []
        ok = 0 <= i < len(rs)
        R = rs[i] if ok else {}
        for wdg in (self.ed_light, self.cmb_side, self.chk_ren):
            wdg.blockSignals(True)
            wdg.setEnabled(ok)
        self.ed_light.setText(str(R.get("light", "")))
        self.cmb_side.setCurrentText(R.get("side", "both"))
        self.chk_ren.setChecked(bool(R.get("enabled", False)))
        for wdg in (self.ed_light, self.cmb_side, self.chk_ren):
            wdg.blockSignals(False)
        self.btn_rdel.setEnabled(ok and i >= self._n_config_reactions())

    def _set(self, path, value):
        if self.design is None:
            return
        d = self.design
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = value
        self._design_changed()

    def apply_design(self, changes):
        """Put values into the working copy (not into config.jsonc): [(path, value)], e.g. from the Optimize
        tab; the widgets and plots follow. False when there is no design."""
        if self.design is None:
            return False
        for path, value in changes:
            d = self.design
            for k in path[:-1]:
                d = d.setdefault(k, {}) if isinstance(k, str) else d[k]
            d[path[-1]] = value
        self._fill_widgets()
        self._design_changed()
        return True

    def _set_list(self, path, wdg):
        try:
            vals = [float(x) for x in re.split(r"[,\s]+", wdg.text().strip()) if x]
        except ValueError:
            self.lbl_design.setText(f'<span style="color:#ec4647">{path[-1]}: numbers separated by commas</span>')
            return
        if not vals and path in (("beam", "Ex_MeV"), ("beam", "fractions")):
            vals = [0.0 if path[-1] == "Ex_MeV" else 1.0] * len(self._get(("beam", "isotopes")) or [])
        self._set(path, vals)

    def _set_beams(self, path, wdg):
        """beam.isotopes from "32Si, 32S"; Ex_MeV / fractions (when present) follow its length (new: 0 / 1)."""
        if self.design is None:
            return
        names = [x for x in re.split(r"[,\s]+", wdg.text().strip()) if x]
        if not names:
            self.lbl_design.setText('<span style="color:#ec4647">beams: at least one isotope</span>')
            return
        beam = self.design.setdefault("beam", {})
        for key, new in (("Ex_MeV", 0.0), ("fractions", 1.0)):
            if isinstance(beam.get(key), list):
                beam[key] = (beam[key] + [new] * len(names))[:len(names)]
        self._set(path, names)
        self._fill_widgets()

    def _set_reaction(self, key, value):
        i = self.cmb.currentIndex()
        if self.design is None or not 0 <= i < len(self.design.get("reactions", [])):
            return
        self.design["reactions"][i][key] = value
        self._design_changed()

    def _n_config_reactions(self):
        raw = self.setup.raw if self.setup else None
        return len(raw.get("reactions", [])) if isinstance(raw, dict) else 0

    def _new_reaction(self):
        if self.design is None:
            return
        light, ok = QtWidgets.QInputDialog.getText(self, "New reaction", "light particle (p, d, t, 3He, a, 6Li, ...):")
        if not ok or not light.strip():
            return
        rs = self.design.setdefault("reactions", [])
        rs.append({"light": light.strip(), "enabled": True, "side": "both", "weight": 1.0,
                   "levels": [[0.0, 1.0, 1.0, 0.0]]})
        i = len(rs) - 1
        self.levels[i] = [[0.0, "", "manual", TH_RZ, 0.0]]
        self._design_changed(select=i)

    def _remove_reaction(self):
        i = self.cmb.currentIndex()
        if self.design is None or i < self._n_config_reactions():
            return
        self.design["reactions"].pop(i)
        self.levels = {(k if k < i else k - 1): v for k, v in self.levels.items() if k != i}
        self._design_changed(select=max(i - 1, 0))

    def _design_changed(self, select=None):
        self._design_generation += 1
        try:
            self.dcfg = configcheck.load_text(json.dumps(self.design), "design", allow_empty_levels=True)
            self.design_err = None
        except jsonc.Error as e:
            self.design_err = e.msg
        self._refresh_combo(select)
        self._update_status()
        self.redraw_timer.start()

    def _refresh_combo(self, select=None):
        c = self.dcfg
        if c is None:
            return
        n_cfg = self._n_config_reactions()
        names = [R.name + ("  (new)" if R.index >= n_cfg else "") + ("" if R.enabled else "  (off)") for R in c.reactions]
        labels = [b.label for b in c.beams]
        bcur = self.cmb_beam.currentIndex()
        self.cmb_beam.blockSignals(True)
        if [self.cmb_beam.itemText(k) for k in range(self.cmb_beam.count())] != labels:
            self.cmb_beam.clear()
            self.cmb_beam.addItems(labels)
            self.cmb_beam.setCurrentIndex(bcur if 0 <= bcur < len(labels) else 0)
        self.cmb_beam.blockSignals(False)
        for wb in (self.lbl_beam, self.cmb_beam, self.chk_others):
            wb.setVisible(len(labels) > 1)
        cur = self.cmb.currentIndex() if select is None else select
        self.cmb.blockSignals(True)
        self.cmb.clear()
        self.cmb.addItems(names)
        if not 0 <= cur < len(names):
            cur = next((R.index for R in c.reactions if R.enabled), 0)
        self.cmb.setCurrentIndex(cur)
        self.cmb.blockSignals(False)
        self._fill_reaction()

    def _reaction_selected(self, _):
        self._fill_reaction()
        self.redraw()

    # ---- what differs from config.jsonc
    @staticmethod
    def consolidated(rows):
        """[(Ex, jp, width)] with a state listed more than once (within 1 keV) taken once: the first row's
        Ex; its Jπ and width, or those of a repeat when the first has none."""
        out = []
        for L in sorted(rows, key=lambda L: L[0]):
            same = next((u for u in out if abs(u[0] - L[0]) <= dwbainput.TOL), None)
            if same is None:
                out.append([L[0], L[1], L[4]])
            else:
                same[1] = same[1] or L[1]
                same[2] = same[2] or L[4]
        return [tuple(u) for u in out]

    def _levels_differ(self, i):
        if i not in self.levels:
            return False
        if self.cfg is None or i >= len(self.cfg.reactions):
            return True
        a = sorted((round(e, 4), round(w, 6)) for e, _, w in self.consolidated(self.levels[i]))
        b = sorted((round(row[0], 4), round(row[3], 6)) for row in self.cfg.reactions[i].levels)
        return a != b

    def changes(self):
        """Human-readable list of what the design changes in config.jsonc."""
        raw = self.setup.raw if self.setup else None
        if self.design is None or not isinstance(raw, dict):
            return []
        out = [".".join(f"[{p}]" if isinstance(p, int) else p for p in path).replace(".[", "[")
               for path, _ in configedit.design_changes(raw, self.design) if path[-1] != "levels"]
        n_cfg = len(raw.get("reactions", []))
        out += [f"new reaction ({R.get('light')})" for R in self.design.get("reactions", [])[n_cfg:]]
        out += [f"reactions[{i}].levels" for i in sorted(self.levels) if i < n_cfg and self._levels_differ(i)]
        return out

    def _update_status(self):
        ch = self.changes()
        if self.setup is not None and self.setup.cfg is None:
            self._note('<span style="color:#ec4647">The config has errors (Setup tab); the design keeps the last valid one.</span>')
        elif ch and self.synced is not None:
            setup_changed = self.setup.raw != self.synced
            design_changed = self.changes_without(self.synced)
            if setup_changed and design_changed:
                message = "Both the Setup configuration and Kinematics settings have changed since they last matched."
            elif setup_changed:
                message = "The Setup configuration has changed since they last matched; Kinematics settings are unchanged."
            else:
                message = "Kinematics settings have changed since they last matched; the Setup configuration is unchanged."
            self._note(message + " They do not match. Reset to config to use the Setup settings, "
                       "or Write to config.jsonc to apply the Kinematics settings.")
        else:
            self._note("")
        if self.design_err:
            self.lbl_design.setText(f'<b style="color:#ec4647">✖ design not valid</b> (plots show the last valid one):<br>'
                                    f'{_html(self.design_err)}')
        elif ch:
            self.lbl_design.setText(f'<b style="color:#b5520f">{len(ch)} change(s) not in config.jsonc</b>:<br>'
                                    + _html(", ".join(ch)))
        elif self.setup is not None and unsaved(self.setup.editor, self.setup.path):
            self.lbl_design.setText('<span style="color:#008a17">✔ design = the Setup editor</span>, '
                                    '<span style="color:#b5520f">which has changes not saved to config.jsonc '
                                    '(Setup tab: Save)</span>')
        else:
            self.lbl_design.setText('<span style="color:#008a17">✔ design = config.jsonc</span>')
        self.btn_write.setEnabled(bool(ch) and not self.design_err)
        self.btn_write.setText("Write to config.jsonc" + (" *" if ch else ""))
        self.settings_changed.emit()

    def simulation_text(self, text, source):
        """Apply the working design and physical levels without changing any widget or file."""
        if self.design is None or self.design_err:
            raise ValueError(self.design_err or "Kinematics has no configuration")
        design = copy.deepcopy(self.design)
        # Run controls belong to Simulation/Setup, not the Kinematics working copy.
        raw = jsonc.loads(text, source)
        if "simulation" in raw:
            design["simulation"] = raw["simulation"]
        levels = {i: self.consolidated(rows) for i, rows in self.levels.items()}
        for i, reaction in enumerate(design.get("reactions", [])):
            levels.setdefault(i, [(row[0], "", row[3]) for row in reaction.get("levels", [])])
        return configedit.write_design(text, source, design, levels=levels)[0]

    def reset_design(self):
        raw = self.setup.raw if self.setup else None
        if not isinstance(raw, dict):
            return
        self.design = copy.deepcopy(raw)
        self.synced = copy.deepcopy(raw)
        self.levels = {}
        self.dcfg = self.cfg
        self.design_err = None
        self._fill_widgets()
        self._design_changed()

    def _write(self):
        if self.setup is None or self.design is None or self.design_err:
            return
        # Validation notifies every tab synchronously; retain this pending design while checking Setup.
        design, levels = copy.deepcopy(self.design), copy.deepcopy(self.levels)
        if not self.setup.require_valid():
            return
        self.design, self.levels = design, levels
        ed = self.setup.editor
        text = ed.toPlainText()
        n_cfg = self._n_config_reactions()
        lv = {i: self.consolidated(self.levels[i]) for i in self.levels
              if (i >= n_cfg or self._levels_differ(i)) and self.levels[i]}
        try:
            new, rep = configedit.write_design(text, str(self.setup.path), self.design, levels=lv)
        except (jsonc.Error, KeyError, IndexError) as e:
            QtWidgets.QMessageBox.warning(self, "Write to config.jsonc", str(e))
            return
        if new == text:
            self._update_status()
            return
        for L in [x for v in self.levels.values() for x in v]:
            L[2] = "config"
        self.design = jsonc.loads(new, str(self.setup.path))
        self.synced = copy.deepcopy(self.design)    # include the written levels in the new baseline
        ed.set_text_undoable(new)
        saved = self.setup.save()             # to disk too: what the design shows is what the file holds
        self.setup.validate()                 # -> set_config: the design follows the new config
        parts = []
        if rep["values"]:
            parts.append(f"{len(rep['values'])} value(s)")
        if rep["reactions_added"]:
            parts.append("reaction(s) added: " + ", ".join(rep["reactions_added"]))
        if rep["levels"]:
            parts.append(f"levels of {len(rep['levels'])} reaction(s)")
        where = f"Written to {self.setup.path.name} (saved)" if saved else \
            f"Written to the Setup editor, but saving {self.setup.path.name} FAILED"
        self.lbl_lv.setText(f"{where}: " + "; ".join(parts) + ".  Ctrl+Z in the Setup editor (then Save) takes it back.")

    # ================================================================ levels
    def _R(self):
        i = self.cmb.currentIndex()
        c = self.dcfg
        return (i, c.reactions[i]) if c and 0 <= i < len(c.reactions) else (None, None)

    def _drawn(self):
        """The channel drawn: the current reaction with the beam picked in "drawn with beam" (first beam by default)."""
        i, R = self._R()
        if R is None:
            return None
        k = self.cmb_beam.currentIndex()
        return configcheck.channel(self.dcfg, i, k if 0 <= k < len(self.dcfg.beams) else 0)

    def _cur_levels(self):
        i, R = self._R()
        if R is None:
            return []
        if i not in self.levels:
            self.levels[i] = [[row[0], "", "config", TH_RZ, row[3]] for row in R.levels]
        return self.levels[i]

    def _add(self):
        lv = self._cur_levels()
        lv.append([max([L[0] for L in lv] + [0.0]) + 1.0, "", "manual", TH_RZ, 0.0])
        self._update_status()
        self.redraw()
        self.table.setCurrentCell(self.table.rowCount() - 1, 0)

    def _remove(self):
        rows = sorted({ix.row() for ix in self.table.selectedIndexes()}, reverse=True)
        lv = sorted(self._cur_levels(), key=lambda L: L[0])
        for r in rows:
            if 0 <= r < len(lv):
                lv.pop(r)
        i, _ = self._R()
        self.levels[i] = lv
        self._update_status()
        self.redraw()

    def _from_config(self):
        i, _ = self._R()
        self.levels.pop(i, None)
        self._update_status()
        self.redraw()

    def _edited(self, item):
        col = item.column()                     # 0 Ex, 1 width, 2 thetaCM for r-z
        if col not in (0, 1, 2):
            return
        lv = sorted(self._cur_levels(), key=lambda L: L[0])
        r = item.row()
        try:
            v = float(item.text().replace("°", ""))
            if v < 0 or (col == 2 and not 0 < v < 180):
                raise ValueError
        except ValueError:
            self.redraw_timer.start()           # puts the old value back
            return
        if r >= len(lv):
            return
        if col == 0 and abs(lv[r][0] - v) > 1e-9:
            lv[r][0], lv[r][2] = v, "manual"
        elif col == 1 and abs(lv[r][4] - v) > 1e-9:
            lv[r][4] = v                         # natural width: sigma in config.jsonc
            if lv[r][2] == "config":
                lv[r][2] = "manual"
        elif col == 2 and abs(lv[r][3] - v) > 1e-9:
            lv[r][3] = v                         # only the plot; the config has no such field
        else:
            return
        i, _ = self._R()
        self.levels[i] = lv
        self._update_status()
        self.redraw_timer.start()

    def _load_iaea(self):
        if getattr(self.window(), "_closing", False):
            return
        i, R = self._R()
        if R is None or self.design_err or self._iaea_request is not None:
            return
        import nucdata
        src = str(self.setup.path) if self.setup else None
        A, Z, flt, mx = R.heavyA, R.heavyZ, self.cmb_flt.currentText(), self.sp_maxEx.value()
        request = (self._design_generation, i, R, A, Z)
        self._iaea_request = request
        self.btn_iaea.setEnabled(False)
        self.btn_iaea.setText("Loading…")

        def job():
            mt = nucdata.MassTable()
            info = {}
            lv = nucdata.iaea_levels(A, Z, mt, cache=nucdata.cache_dir(src), info=info)
            return mt.name(A, Z), nucdata.filter_levels(lv, flt, mx), info

        self._worker = Worker(job, self)
        self._worker.finished_with.connect(lambda res, err: self._iaea_done(request, res, err))
        self._worker.start()

    def _iaea_done(self, request, res, err):
        if request is not self._iaea_request:
            return
        self._iaea_request = None
        self.btn_iaea.setEnabled(True)
        self.btn_iaea.setText("Load IAEA levels")
        generation, i, reaction, A, Z = request
        # A generation rejects edits even when parsing kept the last valid config.
        # Object identity also rejects replacements/reordering with the same nucleus.
        if (generation != self._design_generation or self.design_err or self.dcfg is None
                or not 0 <= i < len(self.dcfg.reactions)
                or self.dcfg.reactions[i] is not reaction
                or (reaction.heavyA, reaction.heavyZ) != (A, Z)):
            self.lbl_lv.setText("IAEA result discarded: the design changed while loading. Load levels again.")
            return
        if err is not None:
            QtWidgets.QMessageBox.warning(self, "IAEA levels", str(err))
            return
        name, picked, info = res
        lv = self.levels.setdefault(i, [[row[0], "", "config", TH_RZ, row[3]] for row in self.dcfg.reactions[i].levels])
        n_new = 0
        for L in picked:
            old = next((x for x in lv if abs(x[0] - L.Ex) < 0.001), None)
            if old is not None:
                old[1] = old[1] or L.jp
                continue
            lv.append([L.Ex, L.jp, "IAEA", TH_RZ, 0.0])          # width: 0 (bound); an unbound state's is yours
            n_new += 1
        where = "fetched from IAEA, cached in" if info["fetched"] else "from the cache"
        self.lbl_lv.setText(f"{name}: {len(picked)} IAEA level(s) pass the filter ({where} {info['path']}), {n_new} added")
        self._update_status()
        self.redraw()

    # ================================================================ config from the Setup tab
    def set_config(self, cfg):
        if cfg is None:
            self._note('<span style="color:#ec4647">The config has errors (Setup tab); the design keeps the last valid one.</span>')
            return
        self._note("")
        old_names = [R.name for R in self.cfg.reactions] if self.cfg else []
        self.cfg = cfg
        raw = self.setup.raw if self.setup else None
        if self.design is not None and self.changes_without(self.synced):     # changes made here, not written
            self._update_status()
            return
        # follow the config: design = config; level lists you did not change follow it too (their r-z thetaCM kept)
        self._design_generation += 1
        self.design = copy.deepcopy(raw)
        self.synced = copy.deepcopy(raw)      # the config the design last followed
        self.dcfg = cfg
        self.design_err = None
        new_levels = {}
        for i, old in self.levels.items():
            if i >= len(cfg.reactions) or (i < len(old_names) and old_names[i] != cfg.reactions[i].name):
                continue
            if all(L[2] == "config" for L in old):
                th = {round(L[0], 4): L[3] for L in old}
                new_levels[i] = [[row[0], "", "config", th.get(round(row[0], 4), TH_RZ), row[3]] for row in cfg.reactions[i].levels]
            else:
                new_levels[i] = old
        self.levels = new_levels
        self._fill_widgets()
        self._refresh_combo()
        self._update_status()
        self.dirty = True
        if self.isVisible():
            self.redraw()

    def changes_without(self, raw):
        """Design changes against raw (the new config), not counting level lists that follow the config."""
        if self.design is None or not isinstance(raw, dict):
            return False
        if any(p[-1] != "levels" for p, _ in configedit.design_changes(raw, self.design)):
            return True
        if len(self.design.get("reactions", [])) > len(raw.get("reactions", [])):
            return True
        reactions = raw.get("reactions", [])
        for i, rows in self.levels.items():
            if i >= len(reactions):
                return True
            current = sorted((round(e, 4), round(w, 6)) for e, _, w in self.consolidated(rows))
            baseline = sorted((round(row[0], 4), round(row[3], 6))
                              for row in reactions[i].get("levels", []))
            if current != baseline:
                return True
        return False

    def showEvent(self, ev):
        super().showEvent(ev)
        if self.dirty:
            self.redraw()

    def _note(self, html):
        self.note.setText(html)
        self.note.setVisible(bool(html))

    def _thetas(self):
        out = []
        for s in re.split(r"[,\s]+", self.ed_lines.text().strip()):
            try:
                v = float(s)
                if 0 < v < 180:
                    out.append(v)
            except ValueError:
                pass
        return out

    # light (b) and heavy (B) particle of one level at one thetaCM, as heliosmatics.js's table
    # (header label as HTML, drawn by RichHeader; tooltip)
    ORBIT_COLS = [("E<sub>b</sub> [MeV]", "light particle: lab kinetic energy"),
                  ("Z<sub>b0</sub> [mm]", "light particle: z after one full cyclotron turn (back on the axis)"),
                  ("Z<sub>b</sub> [mm]", "light particle: z where it hits the array (distance from the axis of the array on its side)"),
                  ("2ρ<sub>b</sub> [mm]", "light particle: orbit diameter"),
                  ("θLab<sub>b</sub> [deg]", "light particle: lab angle to the beam"),
                  ("T<sub>b</sub> [ns]", "light particle: cyclotron period"),
                  ("E<sub>B</sub> [MeV]", "heavy recoil: lab kinetic energy"),
                  ("θLab<sub>B</sub> [deg]", "heavy recoil: lab angle to the beam"),
                  ("Z<sub>B0</sub>/2 [mm]", "heavy recoil: z of half a turn (farthest from the axis)"),
                  ("2ρ<sub>B</sub> [mm]", "heavy recoil: orbit diameter")]

    @staticmethod
    def _orbit_values(K, Ex, th, arrays):
        """The ORBIT_COLS texts for level Ex at thetaCM th; Zb on the array on the light particle's side."""
        if not (Ex <= K.max_Ex() and 0 < th < 180):
            return ["—"] * len(KinematicsTab.ORBIT_COLS)
        L, H = K.light(Ex, th), K.heavy(Ex, th)
        z0 = float(L["z0"])
        side = [A for A in arrays if A.firstPos * z0 > 0]
        zb = float(K.z_hit(Ex, th, side[0].perp)) if side else float("nan")
        vals = [(float(L["e"]), 3), (z0, 1), (zb, 1), (2 * float(L["rho"]), 1), (float(L["thetaLab"]), 2),
                (float(L["t0"]), 2), (float(H["e"]), 3), (float(H["thetaLab"]), 2), (float(H["z0"]) / 2, 2),
                (2 * float(H["rho"]), 2)]
        return [f"{v:.{d}f}" if np.isfinite(v) else "—" for v, d in vals]

    def redraw(self):
        cfg = self.dcfg
        if cfg is None or not cfg.reactions or self.cmb.currentIndex() < 0:
            return
        self.dirty = False
        R = self._drawn()                      # the channel (reaction x beam) drawn
        try:
            K = kinematics.Kinematics(cfg, R)
        except Exception as e:
            self._note(f'<span style="color:#ec4647">{_html(str(e))}</span>')
            return
        arrays = kinematics.reaching_arrays(cfg, R) if R.enabled else [A for A in cfg.arrays if A.enabled]
        spans = {A.name: kinematics.detector_spans(A) for A in arrays}
        allz = [z for s in spans.values() for p in s for z in p]
        zmax = 1.15 * max([abs(z) for z in allz] + [abs(cfg.recoil_pos), 300.0])
        lo = -zmax if (not allz or min(allz) < 0) else 0
        hi = zmax if (not allz or max(allz) > 0) else 0
        z = np.linspace(lo, hi, 800)
        # default views (curves are drawn wider, for zooming out): e-z and thetaCM-z over the arrays +-10 %,
        # r-z over the arrays and the recoil detector +-10 %
        def padded(vals, fallback):
            if not vals:
                return fallback
            a, b = min(vals), max(vals)
            d = 0.1 * (b - a) if b > a else 50.0
            return (a - d, b + d)
        xE = padded(allz, (lo, hi))
        g_el = cfg.elum if cfg.elum.enabled else None
        elz = ([g_el.pos, g_el.pos + g_el.length] if g_el.type == "stub" else [g_el.blocker_pos(), g_el.pos]) if g_el else []
        xR = padded(allz + ([cfg.recoil_pos] if cfg.recoil_pos else []) + elz, (lo, hi))
        inE = lambda v: (v >= xE[0]) & (v <= xE[1])                     # noqa: E731
        rows = sorted(self._cur_levels(), key=lambda L: L[0])
        # a state listed twice (e.g. to see its orbits at two thetaCM) is one level: one e-z / thetaCM-z
        # curve and one colour; every row gets its own r-z orbit
        levels = []
        for L in rows:
            if L[0] <= K.max_Ex() and not any(abs(L[0] - e) <= dwbainput.TOL for e in levels):
                levels.append(L[0])
        levels = levels or [0.0]
        nL = len(levels)
        color_of = lambda ex: series_color(min(range(nL), key=lambda i: abs(levels[i] - ex)), nL)   # noqa: E731

        fig = self.plot.fig
        fig.clear()
        gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1])     # e-z : thetaCM-z : r-z share the width equally
        axE, axT, axR = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])

        def shade(ax):
            for A in arrays:
                for (z1, z2) in spans[A.name]:
                    ax.axvspan(min(z1, z2), max(z1, z2), color="#d7d7d7", alpha=0.45, lw=0, zorder=0)

        # ---- e-z
        shade(axE)
        emax = 0
        for i, Ex in enumerate(levels):
            col = series_color(i, nL)
            for A in arrays or [None]:
                a = A.perp if A else 0.0
                zz, ee = K.ez_curve(Ex, a, n=600)
                if A is not None:
                    keep = zz < 0 if A.firstPos < 0 else zz > 0
                    zz, ee = zz[keep], ee[keep]
                m = (zz >= lo) & (zz <= hi)
                if not m.any():
                    continue
                axE.plot(zz[m], ee[m], color=col, label=f"Ex {Ex:g}" if A is (arrays or [None])[0] else None)
                v = m & inE(zz)
                if not v.any():
                    continue
                emax = max(emax, float(np.nanmax(ee[v])))
                if nL > len(SERIES):
                    k = int(np.nanargmax(np.where(v, ee, -np.inf)))   # high-e end in view: the curves are apart there
                    axE.annotate(f"{Ex:g}", (zz[k], ee[k]), fontsize=7, color=TEXT2, xytext=(2, 0), textcoords="offset points")
        if len(cfg.beams) > 1 and self.chk_others.isChecked():
            styles = ["--", ":", "-."]
            others = [C for C in configcheck.channels_of(cfg, self.cmb.currentIndex()) if C is not R]
            for n, C in enumerate(others):
                try:
                    KC = kinematics.Kinematics(cfg, C)
                except Exception:
                    continue
                first = True
                for Ex in levels:
                    if Ex > KC.max_Ex():
                        continue
                    for A in arrays or [None]:
                        zz, ee = KC.ez_curve(Ex, A.perp if A else 0.0, n=600)
                        if A is not None:
                            keep = zz < 0 if A.firstPos < 0 else zz > 0
                            zz, ee = zz[keep], ee[keep]
                        m = (zz >= lo) & (zz <= hi)
                        if not m.any():
                            continue
                        axE.plot(zz[m], ee[m], color=NEUTRAL, lw=0.9, ls=styles[n % len(styles)], zorder=1,
                                 label=C.name if first else None)
                        first = False
        ytop = (emax or 10) * 1.1
        for deg in self._thetas():
            e = K.thetacm_line(deg, z)
            side = np.sign(float(K.light(levels[0], deg)["z0"]))       # a thetaCM goes to one side only
            ok = np.isfinite(e) & (e > 0) & (z * side > 0)
            if ok.any():
                axE.plot(z[ok], e[ok], color=NEUTRAL, lw=0.9, ls="--")
                vis = np.flatnonzero(ok & (e < 0.97 * ytop) & inE(z))
                if len(vis):
                    k = vis[np.argmax(np.abs(z[vis]))]          # where the line leaves the plot
                    axE.annotate(f"{deg:g}°", (z[k], e[k]), fontsize=8, color=TEXT2, xytext=(3, 0),
                                 textcoords="offset points", va="bottom", ha="left" if z[k] < 0 else "right")
        if self.chk_bore.isChecked():
            axE.plot(z, K.bore_line(z), color="#ec4647", lw=1.0, ls=":", label="bore")
        axE.set_xlim(*xE)
        axE.set_ylim(0, ytop)
        axE.set_xlabel("z [mm]")
        axE.set_ylabel("e [MeV]")
        axE.set_title(f"{R.name}  @ {cfg.beam_E_MeVu:g} MeV/u,  B = {cfg.B_T:g} T")
        if nL <= len(SERIES):
            axE.legend(loc="best")

        # ---- thetaCM-z
        shade(axT)
        th = np.linspace(0.2, 179.8, 900)
        for i, Ex in enumerate(levels):
            for A in arrays or [None]:
                zz = K.z_hit(Ex, th, A.perp if A else 0.0)
                if A is not None:
                    zz = np.where((zz < 0) if A.firstPos < 0 else (zz > 0), zz, np.nan)
                axT.plot(zz, th, color=series_color(i, nL))
        axT.set_xlim(*xE)
        axT.set_ylim(0, 180)
        axT.set_xlabel("z [mm]")
        axT.set_ylabel("θCM [deg]")
        axT.set_title("θCM of the first-loop hit")

        # ---- r-z
        rlo = min(lo, cfg.recoil_pos * 1.1) if cfg.recoil_pos else lo
        rhi = max(hi, cfg.recoil_pos * 1.1) if cfg.recoil_pos else hi
        rhi = max([rhi] + [1.1 * v for v in elz])
        zr = np.linspace(rlo, rhi, 1500)
        rtop = 0.0
        for Ex, deg in ([(L[0], L[3]) for L in rows if L[0] <= K.max_Ex()] or [(0.0, TH_RZ)]):
            col = color_of(Ex)
            z0 = float(K.light(Ex, deg)["z0"])
            rl = np.where(np.abs(zr) <= abs(z0), K.rz_light(Ex, deg, zr), np.nan)      # first loop
            rh = K.rz_heavy(Ex, deg, zr)
            axR.plot(zr, rl, color=col)
            axR.plot(zr, rh, color=col, ls="--", lw=1.1)
            vr = (zr >= xR[0]) & (zr <= xR[1])
            rtop = max(rtop, np.nanmax(np.r_[rl[vr], rh[vr], 0]))
        for A in arrays:
            for (z1, z2) in spans[A.name]:
                axR.plot([z1, z2], [A.perp, A.perp], color="#222222", lw=3, solid_capstyle="butt")
        if cfg.recoil_pos:
            axR.plot([cfg.recoil_pos] * 2, [cfg.recoil_innerR, cfg.recoil_outerR], color="#222222", lw=3, solid_capstyle="butt")
        el_r = 0.0
        if g_el:      # the elum (Elastic tab): detector in orange, blocker in grey
            kw = dict(lw=3, solid_capstyle="butt")
            if g_el.type == "stub":
                axR.plot([g_el.pos, g_el.pos + g_el.length], [g_el.perpDist] * 2, color=SERIES[1], **kw)
                el_r = g_el.perpDist
            else:
                r1, r2 = (0.0, g_el.radius) if g_el.type == "disk" else (g_el.innerR, g_el.outerR)
                axR.plot([g_el.pos] * 2, [r1, r2], color=SERIES[1], **kw)
                axR.plot([g_el.blocker_pos()] * 2, [g_el.blockerInnerR, g_el.blockerOuterR], color=NEUTRAL, **kw)
                el_r = max(r2, g_el.blockerOuterR)
            axR.annotate("elum", (g_el.pos, el_r), xytext=(3, 3), textcoords="offset points", fontsize=8, color=SERIES[1])
        if rtop > 0.8 * cfg.bore_mm:
            axR.axhline(cfg.bore_mm, color="#ec4647", lw=1.0, ls=":")
        rmax = min(1.08 * max([rtop, 20.0, el_r] + [A.perp for A in arrays] + [cfg.recoil_outerR or 0]), 1.05 * cfg.bore_mm)
        axR.set_xlim(*xR)
        axR.set_ylim(0, rmax)
        axR.set_xlabel("z [mm]")
        axR.set_ylabel("r [mm]")
        axR.set_title("orbits at each level's θCM (table)\nsolid: light, dashed: heavy", fontsize=9)
        self.plot.remember_view()
        self.plot.canvas.draw_idle()

        # ---- levels table: Ex, width, thetaCM for r-z (editable), source, thetaCM covered by each array, then
        #      the light (b) and heavy (B) particle at the row's thetaCM (as heliosmatics)
        self.table.blockSignals(True)
        self.table.clear()
        self.table.setRowCount(len(rows))
        n0 = 4 + len(arrays)                         # first heliosmatics column
        self.table.setColumnCount(n0 + len(self.ORBIT_COLS))
        self.table.setHorizontalHeaderLabels(["Ex [MeV]", "width [MeV]", "θCM for r–z", "from"]
                                             + [("θCM on array" + (f" ({A.name})" if len(arrays) > 1 else "")) for A in arrays]
                                             + [h for h, _ in self.ORBIT_COLS])
        for c, (_, tip) in enumerate(self.ORBIT_COLS):
            self.table.horizontalHeaderItem(n0 + c).setToolTip(tip + " (at the row's θCM for r–z)")
        ro = Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEnabled
        import nucdata
        S = nucdata.separation_energies(R.heavyA, R.heavyZ)
        thr = nucdata.particle_threshold(R.heavyA, R.heavyZ)
        sname = min((k for k in ("Sn", "Sp", "Sa") if k in S), key=lambda k: S[k], default="")
        for r, (Ex, jp, src, th, width) in enumerate(rows):
            self.table.setItem(r, 0, QtWidgets.QTableWidgetItem(f"{Ex:.4f}".rstrip("0").rstrip(".") if Ex else "0"))
            it = QtWidgets.QTableWidgetItem(f"{width:g}")
            unbound = Ex >= thr
            if unbound and width == 0:
                it.setBackground(QtGui.QColor("#fdf0d5"))
                it.setToolTip(f"unbound: above {sname} = {thr:.3f} MeV. Give its natural width (sigma in config.jsonc).")
            elif not unbound and width > 0:
                it.setBackground(QtGui.QColor("#fdf0d5"))
                it.setToolTip(f"bound (below {sname} = {thr:.3f} MeV): its natural width is 0.")
            else:
                it.setToolTip("natural width of the state = sigma in config.jsonc; 0 for a bound state"
                              + (f" (below {sname} = {thr:.3f} MeV)" if np.isfinite(thr) else ""))
            self.table.setItem(r, 1, it)
            it = QtWidgets.QTableWidgetItem(f"{th:g}°")
            it.setToolTip("thetaCM of this level's orbits on the r-z plot (not written to the config)")
            self.table.setItem(r, 2, it)
            it = QtWidgets.QTableWidgetItem(src)
            it.setFlags(ro)
            if jp:
                it.setToolTip(f"Jπ {jp}")
            self.table.setItem(r, 3, it)
            for j, A in enumerate(arrays):
                if Ex > K.max_Ex():
                    txt = "above the kinematic limit"
                else:
                    zs = [v for p in spans[A.name] for v in p]
                    t1, t2 = K.thetacm_range(Ex, A.perp, min(zs), max(zs), step=0.1)
                    txt = "—" if not np.isfinite(t1) else f"{t1:.1f}° – {t2:.1f}°"
                it = QtWidgets.QTableWidgetItem(txt)
                it.setFlags(ro)
                self.table.setItem(r, 4 + j, it)
            for c, txt in enumerate(self._orbit_values(K, Ex, th, arrays)):
                it = QtWidgets.QTableWidgetItem(txt)
                it.setFlags(ro)
                it.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                self.table.setItem(r, n0 + c, it)
        self.table.resizeColumnsToContents()
        self.table.blockSignals(False)
        # thetaCM per detector: the Ex list follows the levels, the typed / picked Ex is kept
        cur = self.cmb_dex.currentText()
        self.cmb_dex.blockSignals(True)
        self.cmb_dex.clear()
        self.cmb_dex.addItems([f"{L[0]:g}" for L in rows])
        self.cmb_dex.setCurrentText(cur if cur else (f"{rows[0][0]:g}" if rows else "0"))
        self.cmb_dex.blockSignals(False)
        self._det_ctx = (K, arrays)
        self._fill_dets()
        self._update_status()

    DET_COLS = [("array", ""), ("ID", "detector position index"),
                ("z<sub>1</sub> [mm]", "detector start (gated: the X gate cut off)"),
                ("z<sub>2</sub> [mm]", "detector end (gated)"),
                ("θ<sub>1</sub> [deg]", "thetaCM range that hits the gated detector, above the thetaCM gate"),
                ("θ<sub>2</sub> [deg]", ""), ("θ<sub>avg</sub> [deg]", "(θ1 + θ2) / 2"), ("Δθ [deg]", "|θ2 − θ1|"),
                ("sin(θ<sub>avg</sub>) Δθ", "solid-angle factor [rad]: dσ/dΩ = N / (2π sin(θ) Δθ · luminosity · eff.)")]

    def _fill_dets(self):
        """The thetaCM-per-detector table (heliosmatics' thetaCM calculator) for the Ex in the box."""
        t = self.det_table
        if self._det_ctx is None:
            return
        K, arrays = self._det_ctx
        try:
            Ex = float(self.cmb_dex.currentText())
        except ValueError:
            self.lbl_det.setText('<span style="color:#ec4647">Ex: not a number</span>')
            return
        rows = []
        if Ex > K.max_Ex():
            self.lbl_det.setText(f'<span style="color:#ec4647">Ex = {Ex:g} MeV is above the kinematic limit '
                                 f'({K.max_Ex():.3f} MeV)</span>')
        else:
            self.lbl_det.setText("")
            for A in arrays:
                for i, d in enumerate(kinematics.detector_thetacm(K, Ex, A, self.sp_xgate.value(), self.sp_thgate.value())):
                    rows.append((A.name, i) + d)
        t.clear()
        t.setColumnCount(len(self.DET_COLS))
        t.setHorizontalHeaderLabels([h for h, _ in self.DET_COLS])
        for c, (_, tip) in enumerate(self.DET_COLS):
            if tip:
                t.horizontalHeaderItem(c).setToolTip(tip)
        t.setRowCount(len(rows))
        for r, (name, i, z1, z2, g1, g2, t1, t2, avg, d, sd) in enumerate(rows):
            ok = np.isfinite(t1)
            vals = [name, str(i), f"{z1:.1f} ({g1:.1f})", f"{z2:.1f} ({g2:.1f})"] + \
                   ([f"{t1:.2f}", f"{t2:.2f}", f"{avg:.2f}", f"{d:.2f}", f"{sd:.3e}"] if ok else ["—"] * 5)
            for c, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                if c >= 2:
                    it.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                if not ok and c >= 4:
                    it.setToolTip("not reached at this Ex above the thetaCM gate")
                t.setItem(r, c, it)
        t.resizeColumnsToContents()


# ================================================================= Simulate tab
class CheckerEditor(QtWidgets.QWidget):
    """simChecker.jsonc editor (next to the config): validated as you type (configcheck.load_simchecker_text)."""
    changed = QtCore.pyqtSignal(object)        # configcheck.SimCheckerConfig or None

    def __init__(self, parent=None):
        super().__init__(parent)
        self.path = None
        self.cfg = None
        self.lbl = QtWidgets.QLabel()
        self.lbl.setWordWrap(True)
        bar = QtWidgets.QHBoxLayout()
        for text, fn in [("Save", self.save), ("Reload", self.reload)]:
            b = QtWidgets.QPushButton(text)
            b.clicked.connect(fn)
            bar.addWidget(b)
        bar.addWidget(self.lbl, 1)
        self.editor = CodeEditor()
        self.hl = JsoncHighlighter(self.editor.document())
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        title = QtWidgets.QLabel("<b>Plot settings</b>: simChecker.jsonc — pads, gate, ranges of the Sim Result tab")
        title.setWordWrap(True)
        lay.addWidget(title)
        lay.addLayout(bar)
        lay.addWidget(self.editor, 1)
        lay.addWidget(self.status)
        self.timer = QtCore.QTimer(self, singleShot=True, interval=400)
        self.timer.timeout.connect(self.validate)
        self.editor.textChanged.connect(self.timer.start)

    def load(self, path):
        """path = <config folder>/simChecker.jsonc; when missing, start from working/simChecker.jsonc (unsaved)."""
        self.path = Path(path).resolve()
        if self.path.is_file():
            text, new = self.path.read_text(encoding="utf-8"), False
        else:
            tpl = REPO / "working" / "simChecker.jsonc"
            text, new = (tpl.read_text(encoding="utf-8") if tpl.is_file() else ""), True
        self.editor.setPlainText(text)
        self.editor.document().setModified(False)     # a template you did not edit is not "unsaved"
        self.is_new = new
        self.lbl.setText(str(self.path) + ("  (new: from working/simChecker.jsonc, not saved)" if new else ""))
        self.validate()

    def reload(self):
        if self.path and self.maybe_save():
            self.load(self.path)

    def save(self):
        try:
            fileio.replace_text(self.path, self.editor.toPlainText())
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, "SolSim", f"Cannot write {self.path}:\n{e.strerror}")
            return False
        self.editor.document().setModified(False)
        self.lbl.setText(str(self.path))
        return True

    def maybe_save(self):
        if not unsaved(self.editor, self.path):
            return True
        r = QtWidgets.QMessageBox.question(
            self, "SolSim", f"{self.path.name} has unsaved changes. Save them?",
            QtWidgets.QMessageBox.StandardButton.Save | QtWidgets.QMessageBox.StandardButton.Discard
            | QtWidgets.QMessageBox.StandardButton.Cancel)
        if r == QtWidgets.QMessageBox.StandardButton.Save:
            return self.save()
        return r == QtWidgets.QMessageBox.StandardButton.Discard

    def validate(self):
        text = self.editor.toPlainText()
        try:
            self.cfg = configcheck.load_simchecker_text(text, self.path.name if self.path else "simChecker.jsonc")
        except jsonc.Error as e:
            self.cfg = None
            line = e.line
            if not line:
                keys = parse_path(e.msg.split(": ", 1)[0])
                pos = locate(text, keys) if keys else None
                line = text.count("\n", 0, pos) + 1 if pos is not None else 0
            self.editor.mark_line(line)
            self.status.setText(f'<b style="color:#ec4647">✖ error</b>{f" (line {line})" if line else ""}: {_html(e.msg)}')
            self.changed.emit(None)
            return
        self.editor.mark_line(None)
        c = self.cfg
        self.status.setText(f'<b style="color:#008a17">✔ valid</b> — {len(c.canvas)} × {len(c.canvas[0])} pads, '
                            f'gate "{_html(c.gate)}"')
        self.changed.emit(c)


class MatchDialog(QtWidgets.QDialog):
    """config.jsonc levels <-> DWBA channels, shown when something needs a decision before a run
    (greatPlan.md S6b). Per row: an Ex mismatch, several channels for one level, an ELab that is not the
    beam energy. Buttons: Update config.jsonc (add the DWBA states it lacks) / Run as is / Add missing
    channels in DWBA tab / Cancel. Afterwards: self.action, self.choices."""
    COLS = ["reaction", "config Ex", "DWBA channel", "status", "decision", "ELab"]

    def __init__(self, m, cfg, source, stale="", parent=None):
        super().__init__(parent)
        self.setWindowTitle("Simulate: config.jsonc levels and DWBA channels")
        self.m, self.cfg = m, cfg
        self.action = "cancel"
        self.choices = {i: dwbainput.default_choice(r) for i, r in enumerate(m.rows)}
        head = QtWidgets.QLabel()
        head.setWordWrap(True)
        txt = (f"<b>config.jsonc decides what is simulated</b>; the DWBA ({_html(source)}) gives the θCM distribution "
               "and the cross-section of each level it has a channel for (same reaction, |ΔEx| ≤ 1 keV).")
        if stale:
            txt += f'<br><span style="color:#b5520f">{_html(stale)}</span>'
        rules = dwbainput.yield_rule(m, cfg)
        if rules:
            txt += "<br><b>Yield rule</b>: " + "<br>".join(_html(r) for r in rules)
        head.setText(txt)
        self.table = QtWidgets.QTableWidget(len(m.rows), len(self.COLS))
        self.table.setHorizontalHeaderLabels(self.COLS)
        self.table.verticalHeader().setVisible(False)
        ro = Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEnabled
        for i, r in enumerate(m.rows):
            ex = f"{r.Ex:.3f}" if (r.Ex is not None and r.k is not None) else ""
            ch = "\n".join(c.label() + (f"  ({c.xsec:.4g} mb)" if c.xsec is not None else "") for c in r.chans)
            st = dwbainput.kind_text(r.kind) + (f" ({r.note})" if r.note and r.kind in ("near", "extra", "disabled", "unused") else "")
            for c, t in enumerate([r.reaction, ex, ch, st]):
                it = QtWidgets.QTableWidgetItem(t)
                it.setFlags(ro)
                if c == 3 and (r.kind in dwbainput.FLAGS or r.elab_bad):
                    it.setBackground(QtGui.QColor("#fde2e2" if r.kind in ("dup", "nochannel") else "#fdf0d5"))
                self.table.setItem(i, c, it)
            if r.kind == "near":
                cb = QtWidgets.QComboBox()
                cb.addItem("different states", "different")
                cb.addItem(f"same state, Ex = {r.Ex:.3f} (config): edit the DWBA channel", "config")
                cb.addItem(f"same state, Ex = {r.ch.Ex:.3f} (DWBA): edit config.jsonc", "dwba")
                cb.currentIndexChanged.connect(lambda _, i=i, cb=cb: self._set(i, "ex", cb.currentData()))
                self.table.setCellWidget(i, 4, cb)
            elif r.kind == "dup":
                cb = QtWidgets.QComboBox()
                cb.addItem("pick the channel to keep…", None)
                for n, c in enumerate(r.chans):
                    cb.addItem(f"keep {c.label()}", n)
                cb.currentIndexChanged.connect(lambda _, i=i, cb=cb: self._set(i, "keep", cb.currentData()))
                self.table.setCellWidget(i, 4, cb)
            if r.elab_bad:
                cb = QtWidgets.QComboBox()
                e = r.ch.elab_u
                cb.addItem(f"{e:g} MeV/u ≠ beam {cfg.beam_E_MeVu:g}: run anyway", "anyway")
                cb.addItem(f"set the channel's ELab to {cfg.beam_E_MeVu:g}MeV/u", "fix")
                cb.currentIndexChanged.connect(lambda _, i=i, cb=cb: self._set(i, "elab", cb.currentData()))
                self.table.setCellWidget(i, 5, cb)
        self.table.resizeColumnsToContents()
        self.table.resizeRowsToContents()
        self.why = QtWidgets.QLabel()
        self.why.setWordWrap(True)
        self.btn_update = QtWidgets.QPushButton("Update config.jsonc && run")
        self.btn_update.setToolTip("add the DWBA states config.jsonc lacks (and reactions only in DWBA) as levels\n"
                                   "[Ex, 1, 1, 0] // Jπ (DWBA); nothing is removed; levels without a channel stay isotropic")
        self.btn_asis = QtWidgets.QPushButton("Run as is")
        self.btn_asis.setToolTip("matched levels use DWBA, the others are isotropic; DWBA-only states are not simulated")
        self.btn_add = QtWidgets.QPushButton("Add missing channels in DWBA tab")
        self.btn_add.setToolTip("new DWBA channels for the config levels without one; fill in gs-spin, orbital, spin-π")
        b_cancel = QtWidgets.QPushButton("Cancel")
        self.btn_update.clicked.connect(lambda: self._done("update"))
        self.btn_asis.clicked.connect(lambda: self._done("asis"))
        self.btn_add.clicked.connect(lambda: self._done("add"))
        b_cancel.clicked.connect(self.reject)
        self.btn_add.setEnabled(any(r.kind in ("iso", "nochannel", "beam") for r in m.rows))
        has_new = any(r.kind in ("extra", "near", "new") for r in m.rows)
        self.btn_update.setEnabled(has_new)
        bar = QtWidgets.QHBoxLayout()
        for b in (self.btn_update, self.btn_asis, self.btn_add):
            bar.addWidget(b)
        bar.addStretch(1)
        bar.addWidget(b_cancel)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(head)
        lay.addWidget(self.table, 1)
        lay.addWidget(self.why)
        lay.addLayout(bar)
        self.resize(1050, 520)
        self._check()

    def _set(self, i, key, value):
        self.choices.setdefault(i, {})[key] = value
        self._check()

    def _check(self):
        why = []
        if dwbainput.undecided(self.m, self.choices):
            why.append("a level has several DWBA channels: pick the one to keep")
        if dwbainput.no_channel(self.m, self.choices):
            why.append("a reaction has no DWBA channel while others have, so its yield relative to theirs is unknown: "
                       "add its channels (button below), disable it, or untick DWBA")
        ok = not why
        has_new = any(r.kind in ("extra", "near", "new") for r in self.m.rows)
        self.btn_asis.setEnabled(ok)
        self.btn_update.setEnabled(ok and has_new)
        self.why.setText("" if ok else '<span style="color:#ec4647">' + _html("; ".join(why)) + "</span>")

    def _done(self, action):
        self.action = action
        self.accept()


class SimulateTab(QtWidgets.QWidget):
    finished_ok = QtCore.pyqtSignal(object)    # output path

    def __init__(self, setup, dwba_tab, parent=None, *, kinematics=None):
        super().__init__(parent)
        self.setup = setup
        self.dwba_tab = dwba_tab
        self.kinematics = kinematics
        self.lbl_cfg = QtWidgets.QLabel()
        self.lbl_kinematics = QtWidgets.QLabel()
        self.lbl_kinematics.setWordWrap(True)
        self.lbl_kinematics.hide()
        if kinematics is not None:
            kinematics.settings_changed.connect(self._update_kinematics_status)
            setup.editor.document().modificationChanged.connect(self._update_kinematics_status)
        self.sp_ev = QtWidgets.QSpinBox(minimum=1, maximum=2000000000, value=100000, singleStep=10000)
        self.sp_ev.setGroupSeparatorShown(True)
        self.sp_seed = QtWidgets.QSpinBox(minimum=0, maximum=2147483647, value=0)
        self.sp_seed.setToolTip("0 = a new seed every run")
        for sp in (self.sp_ev, self.sp_seed):
            sp.setMinimumWidth(160)
        self.ed_out = QtWidgets.QLineEdit("transfer.root")
        self.chk_dwba = QtWidgets.QCheckBox("DWBA")
        self.chk_dwba.setToolTip("off: isotropic thetaCM; \"weight\" numbers set the reaction ratios, the level\n"
                                 "xsec x SF the level ratios. On: the levels of config.jsonc with a DWBA channel take\n"
                                 "its thetaCM distribution and cross-section; the reaction ratios follow the cross-sections")
        self.ed_dwba = QtWidgets.QLineEdit("DWBA.root")
        self.ed_dwba.setToolTip("relative to the config's folder.\n"
                                ".root: from `Solaris dwba` (ExtractXSec) or ExtractXSecFromText.\n"
                                ".txt: a cross-section table, converted with ExtractXSecFromText before the run:\n"
                                "   # reaction: 32Si(d,p)33Si\n   angle  Ex=0.000  Ex=1.010 ...\n"
                                "   0      12.3      4.56 ...        (dsigma/dOmega [mb/sr], one row per angle)\n"
                                "One reaction per .txt file.")
        b_dwba = QtWidgets.QPushButton("…")
        b_dwba.setMaximumWidth(30)
        b_dwba.clicked.connect(self._browse_dwba)
        self.chk_cal = QtWidgets.QCheckBox("Run DWBA first")
        self.chk_cal.setToolTip("before the simulation, run `Solaris dwba` on the DWBA tab's input (its angles;\n"
                                "extract: xsec) and use the .root it makes. A hand-edited .in: ptolemy runs on it.\n"
                                "Skipped when the .root is newer than the DWBA input and the .in (or the edited .in).")
        self.chk_cal.toggled.connect(self._cal_toggled)
        self.lbl_dwba = QtWidgets.QLabel()
        self.lbl_dwba.setWordWrap(True)
        self.lbl_dwba.setVisible(False)
        self.btn_run = QtWidgets.QPushButton("Run simulation")
        self.btn_run.clicked.connect(self.run)
        self.btn_stop = QtWidgets.QPushButton("Stop", enabled=False)
        self.prog = QtWidgets.QProgressBar()
        self.proc = ProcessLog()
        self.proc.line.connect(self._line)
        self.proc.done.connect(self._done)
        self.btn_stop.clicked.connect(self.proc.stop)
        self.mode = None
        self.out_path = None
        self._use = False
        self._run_path = None
        self._run_cfg = None
        self._run_text = None
        self._run_source = None
        self._run_choice = None

        form = QtWidgets.QFormLayout()
        form.addRow("config", self.lbl_cfg)
        form.addRow("", self.lbl_kinematics)
        form.addRow("events", self.sp_ev)
        form.addRow("seed", self.sp_seed)
        form.addRow("output", self.ed_out)
        drow = QtWidgets.QHBoxLayout()
        drow.addWidget(self.chk_dwba)
        drow.addWidget(self.ed_dwba, 1)
        drow.addWidget(b_dwba)
        drow.addWidget(self.chk_cal)
        form.addRow("θCM weights", drow)
        form.addRow("", self.lbl_dwba)
        btns = QtWidgets.QHBoxLayout()
        btns.addWidget(self.btn_run)
        btns.addWidget(self.btn_stop)
        btns.addWidget(self.prog, 1)
        left = QtWidgets.QWidget()
        ll = QtWidgets.QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        ll.addLayout(form)
        ll.addLayout(btns)
        ll.addWidget(self.proc, 1)

        self.checker = CheckerEditor()
        split = QtWidgets.QSplitter()
        split.addWidget(left)
        split.addWidget(self.checker)
        split.setStretchFactor(0, 1)          # run controls 1/3, plot settings 2/3
        split.setStretchFactor(1, 2)
        split.setSizes([450, 900])
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(split)

    def set_config(self, cfg, raw):
        self.lbl_cfg.setText(str(self.setup.path))
        self._update_kinematics_status()
        if raw and isinstance(raw.get("simulation"), dict):
            s = raw["simulation"]
            for key, sp in (("events", self.sp_ev), ("seed", self.sp_seed)):
                v = s.get(key)
                if isinstance(v, int) and v != sp.property("fromConfig"):   # keep what you typed until the config changes
                    sp.setProperty("fromConfig", v)
                    sp.setValue(v)

    def set_path(self, cfg_path):
        self.lbl_cfg.setText(str(cfg_path))
        self._update_kinematics_status()
        self.checker.load(Path(cfg_path).parent / "simChecker.jsonc")

    def _kinematics_differ(self):
        kin = self.kinematics
        if kin is None or kin.design is None:
            return False
        try:
            raw = jsonc.loads(self.setup.path.read_text(encoding="utf-8"), str(self.setup.path))
        except (OSError, jsonc.Error):
            return True
        if not isinstance(raw, dict):
            return True
        # Events/seed and plot-only controls are not Kinematics changes.
        design = {key: value for key, value in kin.design.items() if key != "simulation"}
        saved = {key: value for key, value in raw.items() if key != "simulation"}
        if saved != design:
            return True
        comparison = copy.deepcopy(raw)
        if "simulation" in kin.design:
            comparison["simulation"] = kin.design["simulation"]
        return kin.changes_without(comparison)

    def _update_kinematics_status(self, *_):
        differs = self._kinematics_differ()
        self.lbl_kinematics.setText(
            '<span style="color:#b5520f">Kinematics settings differ from the saved configuration. '
            'Run simulation will ask which settings to use.</span>' if differs else "")
        self.lbl_kinematics.setVisible(differs)

    def showEvent(self, ev):
        super().showEvent(ev)
        self._update_kinematics_status()

    def _choose_kinematics(self):
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle("Simulation configuration")
        box.setText(f"Kinematics settings differ from the saved {self.setup.path.name}.")
        box.setInformativeText(
            "Run saved file ignores Kinematics and unsaved Setup changes. "
            "Kinematics choices apply the working design to the current Setup editor "
            "(including its other unsaved settings). Run Kinematics leaves the editor and file unchanged; "
            "Update config and run saves the combined settings first.")
        disk = box.addButton("Run saved file", QtWidgets.QMessageBox.ButtonRole.ActionRole)
        memory = box.addButton("Run Kinematics", QtWidgets.QMessageBox.ButtonRole.ActionRole)
        save = box.addButton("Update config and run", QtWidgets.QMessageBox.ButtonRole.AcceptRole)
        cancel = box.addButton(QtWidgets.QMessageBox.StandardButton.Cancel)
        box.setDefaultButton(cancel)
        box.exec()
        return {disk: "disk", memory: "kinematics", save: "kinematics-save"}.get(box.clickedButton())

    def use_dwba(self, path):
        try:
            rel = os.path.relpath(path, (self._run_source or self.setup.path).parent)
        except ValueError:
            rel = str(path)
        self.ed_dwba.setText(rel)
        self.chk_dwba.setChecked(True)

    def _browse_dwba(self):
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "θCM distributions", str(self.setup.path.parent),
                                                     "DWBA (*.root *.txt);;All (*)")
        if f:
            self.use_dwba(f)

    def _busy(self, mode):
        self.mode = mode
        self.btn_run.setEnabled(mode is None)
        self.btn_stop.setEnabled(mode is not None)

    def _cal_toggled(self, on):
        if on:
            self.chk_dwba.setChecked(True)
            d = self.dwba_tab
            if d.path is not None:
                self.use_dwba(d._root())
        self.ed_dwba.setEnabled(not on)

    def _dwba_state(self, html):
        """A note under the θCM row ("" hides it): e.g. why the DWBA option does not apply."""
        self.lbl_dwba.setText(html)
        self.lbl_dwba.setVisible(bool(html))

    def dwba_channels(self):
        """(channels, source label, stale note) of the θCM source, or raises ValueError with a message."""
        import nucdata
        mt = nucdata.MassTable()
        d = self.dwba_tab
        if self.chk_cal.isChecked():
            if d.path is None:
                raise ValueError("Run DWBA first: no DWBA input in the DWBA tab")
            if d.in_edited():
                return (dwbainput.channels_from_in(d.in_editor.toPlainText(), mt),
                        d.path.name + ".in (hand-edited, DWBA tab)", "")
            return dwbainput.channels_from_text(d.editor.toPlainText(), mt), d.path.name + " (DWBA tab, calculated first)", ""
        f = Path(self.ed_dwba.text().strip() or "DWBA.root")
        f = f if f.is_absolute() else self.setup.path.parent / f
        if not f.is_file():
            raise ValueError(f"θCM weights: {f} not found (tick \"Run DWBA first\" to make it)")
        if f.suffix.lower() == ".txt":
            return dwbainput.channels_from_table(f), f.name, ""
        chans = dwbainput.channels_from_root(f, mt)
        stale = ""
        src = f.with_suffix("") if f.suffix == ".root" else None
        if src is not None and src.is_file():
            if not dwbainput.same_channels(chans, dwbainput.channels_from_text(src.read_text(errors="replace"), mt)):
                stale = (f"{f.name} is older than its input {src.name}: their channels differ. "
                         'Tick "Run DWBA first" to calculate it again.')
        return chans, f.name, stale

    def _choose_config(self):
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle("Simulation configuration")
        box.setText(f"{self.setup.path.name} has unsaved changes.")
        box.setInformativeText("Choose which configuration to run. Run from memory and Run saved file "
                               "leave the Setup editor and saved file unchanged.")
        save = box.addButton("Save and run", QtWidgets.QMessageBox.ButtonRole.AcceptRole)
        memory = box.addButton("Run from memory", QtWidgets.QMessageBox.ButtonRole.ActionRole)
        disk = box.addButton("Run saved file", QtWidgets.QMessageBox.ButtonRole.ActionRole)
        box.addButton(QtWidgets.QMessageBox.StandardButton.Cancel)
        box.setDefaultButton(save)
        box.exec()
        return {save: "save", memory: "memory", disk: "disk"}.get(box.clickedButton())

    def _prepare_config(self):
        self._release_config()
        self._update_kinematics_status()
        if self._kinematics_differ():
            choice = self._choose_kinematics()
        else:
            choice = self._choose_config() if unsaved(self.setup.editor, self.setup.path) else "save"
        if choice is None:
            return False
        overrides = {key: sp.value() for key, sp in (("events", self.sp_ev), ("seed", self.sp_seed))
                     if sp.property("fromConfig") is not None and sp.value() != sp.property("fromConfig")}
        source = self.setup.path
        from_kinematics = choice in ("kinematics", "kinematics-save")
        try:
            text = source.read_text(encoding="utf-8") if choice == "disk" else self.setup.editor.toPlainText()
            # Capture the selected design before validation notifies the connected tabs.
            if from_kinematics:
                text = self.kinematics.simulation_text(text, str(source))
            self.setup.validate()
            cfg = configcheck.load_text(text, str(source))
        except (OSError, ValueError, KeyError, IndexError) as e:
            QtWidgets.QMessageBox.warning(self, "Simulate", f"Cannot run the selected configuration:\n{e}")
            return False
        if choice == "kinematics-save":
            self.setup.editor.set_text_undoable(text)
            if not self.setup.save():
                return False
            self.setup.validate()
            self.kinematics.reset_design()
            choice = "save"
        elif choice == "kinematics":
            choice = "memory"
        elif choice == "save" and unsaved(self.setup.editor, source) and not self.setup.save():
            return False
        self._run_cfg, self._run_text = cfg, text
        self._run_source, self._run_choice = source, choice
        simulation = jsonc.loads(text, str(source)).get("simulation", {})
        self._run_options = {key: overrides.get(key, simulation.get(key, default))
                             for key, default in (("events", 100000), ("seed", 0))}
        return True

    def _release_config(self):
        if self._run_path is not None:
            try:
                self._run_path.unlink(missing_ok=True)
            except OSError as e:
                self.proc.append(f"Cannot remove temporary configuration {self._run_path}: {e}\n")
        self._run_path = None
        self._run_cfg = self._run_text = self._run_source = self._run_choice = None

    def run(self):
        if self.proc.running() or not self._prepare_config():
            return
        try:
            self._run_selected()
        finally:
            if self.mode is None:
                self._release_config()

    def _run_selected(self):
        self._dwba_state("")
        self.proc.log.clear()
        use_dwba = self.chk_dwba.isChecked()
        if use_dwba:
            d = self.dwba_tab
            if self.chk_cal.isChecked() and d.in_edited():
                # the hand-edited .in is what runs: the DWBA input and its channel table do not matter
                if not d.maybe_save_in(" (the simulation runs ptolemy on it)"):
                    return
                errs, _ = dwbainput.check_in(d.in_editor.toPlainText())
                if errs:
                    QtWidgets.QMessageBox.warning(self, "Simulate", f"{d.path.name}.in (hand-edited) cannot run:\n\n"
                                                  + "\n".join(errs))
                    return
            elif self.chk_cal.isChecked():
                if d.channels.n_bad:
                    QtWidgets.QMessageBox.warning(self, "Simulate", "DWBA tab: some channels have problems (red cells). "
                                                  "Fix them, or untick \"Run DWBA first\".")
                    return
                if d.channels.unwritten():
                    QtWidgets.QMessageBox.warning(self, "Simulate", "DWBA tab: the channel table has changes not written "
                                                  "to the DWBA file (Write to DWBA file).")
                    return
                if d.sp_min.value() >= d.sp_max.value():
                    QtWidgets.QMessageBox.warning(self, "Simulate", "DWBA tab: angle min must be below max")
                    return
            try:
                chans, source, stale = self.dwba_channels()
            except (ValueError, OSError, KeyError) as e:
                QtWidgets.QMessageBox.warning(self, "Simulate", str(e))
                return
            m = dwbainput.match(self._run_cfg, chans)
            if not m.usable:
                self._dwba_state('<span style="color:#ec4647">DWBA not applied: ' + _html(source) +
                                 " has no transfer channel for any enabled reaction. The run uses isotropic θCM and the "
                                 '"weight" numbers.</span>')
                use_dwba = False
            elif m.needs_decision() or stale:
                dlg = MatchDialog(m, self._run_cfg, source, stale, self)
                if not dlg.exec() or dlg.action == "cancel":
                    return
                if dlg.action == "add":
                    self.dwba_tab.channels.add_rows(dwbainput.missing_channels(m, self._run_cfg, None))
                    self.request_tab.emit(self.dwba_tab)
                    return
                if not self._apply(m, dlg.choices, dlg.action == "update"):
                    return
        self._go(use_dwba)

    request_tab = QtCore.pyqtSignal(object)        # show this tab (MainWindow)

    def _apply(self, m, choices, update):
        """Apply DWBA decisions to the selected config, respecting its save/run-only policy."""
        cfg = self._run_cfg
        ed = self.setup.editor
        try:
            text, rep = dwbainput.apply_config(self._run_text, str(self._run_source), m, cfg, choices, update)
            updated_cfg = configcheck.load_text(text, str(self._run_source))
        except jsonc.Error as e:
            QtWidgets.QMessageBox.warning(self, "Simulate", f"config.jsonc: {e}")
            return False
        if text != self._run_text:
            if self._run_choice == "disk":
                QtWidgets.QMessageBox.warning(self, "Simulate", "These DWBA decisions require configuration changes. "
                                              "Choose Run from memory or Save and run to apply them; "
                                              "Run saved file uses config.jsonc as it is.")
                return False
            if self._run_choice == "save":
                ed.set_text_undoable(text)
                if not self.setup.save():
                    return False
                self.setup.validate()
            self._run_text, self._run_cfg = text, updated_cfg
            where = "saved; Ctrl+Z in Setup, then Save, undoes" if self._run_choice == "save" else "this run only"
            self.proc.append(f"config.jsonc: {rep['ex']} Ex changed, {rep['levels']} level(s) and "
                             f"{len(rep['reactions'])} reaction(s) added ({where})\n")
        if dwbainput.dwba_edits_needed(m, choices):
            d = self.dwba_tab
            if self.chk_cal.isChecked() and d.in_edited():
                QtWidgets.QMessageBox.warning(self, "Simulate", f"These decisions change DWBA channels, but they come from "
                                              f"the hand-edited {d.path.name}.in, which SolSim does not edit. Change the "
                                              ".in in the DWBA tab yourself, or pick \"different state\" / keep the ELab.")
                return False
            if d.path is None:
                QtWidgets.QMessageBox.warning(self, "Simulate", "These decisions change the DWBA input, but the DWBA tab "
                                              "has none open.")
                return False
            if not self.chk_cal.isChecked():
                # the channels came from a .root: its input must be the DWBA tab's file to edit it
                f = Path(self.ed_dwba.text().strip())
                f = f if f.is_absolute() else self.setup.path.parent / f
                if f.resolve() != d._root().resolve():
                    QtWidgets.QMessageBox.warning(self, "Simulate", f"These decisions change the DWBA input of {f.name}, "
                                                  f"which is not the DWBA tab's file ({d.path.name}). Open it there first.")
                    return False
            new = dwbainput.apply_dwba(d.editor.toPlainText(), m, cfg, choices)
            if new != d.editor.toPlainText():
                d.editor.set_text_undoable(new)
                if not d.save():
                    return False
                d.channels.follow(new)
            if not self.chk_cal.isChecked():
                self.chk_cal.setChecked(True)
                self.proc.append("The DWBA input changed: \"Run DWBA first\" ticked, so it is calculated again.\n")
        return True

    def _go(self, use_dwba):
        """Start the run: the DWBA calculation first when ticked, then the simulation."""
        self._use = use_dwba
        if use_dwba and self.chk_cal.isChecked():
            d = self.dwba_tab
            if not d.save_if_needed():
                return
            edited = d.in_edited()
            fresh = self.dwba_fresh()
            if fresh:
                self.use_dwba(d._root())
                self.proc.append(f"{fresh}: not calculated again. θCM weights: {self.ed_dwba.text()}\n")
                self._sim()
                return
            self._busy("dwba")
            self.prog.setRange(0, 0)                  # busy; ptolemy gives no progress
            if edited:
                self.proc.append(f"{d.path.name}.in is hand-edited: ptolemy runs on it (no InFileCreator)\n")
                self.proc.start(solaris_cmd("dwba", d._output(".in"), "--extract", "xsec"), d.path.parent)
            else:
                self.proc.start(solaris_cmd("dwba", d.path, "--angles", d.sp_min.value(), d.sp_max.value(), d.sp_step.value(),
                                            "--extract", "xsec"), d.path.parent)
            return
        self._sim()

    def dwba_fresh(self):
        """Why the DWBA tab's .root needs no new calculation ("" when it does): it is newer than its
        sources. Sources: the hand-edited .in; else the DWBA input and the .in, whose angles must also be
        the DWBA tab's."""
        d = self.dwba_tab
        root, inf = d._root(), d._output(".in")
        if not root.is_file():
            return ""
        t = root.stat().st_mtime
        if d.in_edited():
            srcs = [inf]
        else:
            srcs = [d.path, inf]
            ang = dwbainput.in_angles(inf.read_text(errors="replace")) if inf.is_file() else None
            want = (d.sp_min.value(), d.sp_max.value(), d.sp_step.value())
            if ang is None or any(abs(a - b) > 1e-6 for a, b in zip(ang, want)):
                return ""
        if not all(s.is_file() and s.stat().st_mtime < t for s in srcs):
            return ""
        return f"{root.name} is newer than " + " and ".join(s.name for s in srcs)

    def _sim(self):
        try:
            cfgp = self._run_source
            text = self._run_text
            events = self._run_options["events"]
            if jsonc.loads(text, str(cfgp)).get("simulation", {}).get("events") != events:
                # The events override goes into this run's own snapshot: no CLI temporary file (audit A6).
                text = configedit.set_value(text, str(cfgp), ["simulation", "events"], str(events), add=True)
            if cfgp.read_text(encoding="utf-8") != text:
                # Only run-only edits, an events override or disk changes during DWBA need a snapshot.
                self._run_path = fileio.temp_file(cfgp.parent, ".solsim-run-", ".jsonc", text)
                cfgp = self._run_path
        except (OSError, jsonc.Error) as e:
            self._busy(None)
            self._release_config()
            QtWidgets.QMessageBox.warning(self, "Simulate", f"Cannot prepare the run configuration:\n{e}")
            return
        kind = "run-only snapshot" if self._run_path is not None else "saved file"
        self.proc.append(f"Configuration: {self._run_source} ({self._run_choice}; {kind})\n")
        out = Path(self.ed_out.text().strip() or "transfer.root")
        self.out_path = out if out.is_absolute() else cfgp.parent / out
        args = ["sim", cfgp, "--out", self.out_path, "--seed", self._run_options["seed"]]
        if self._use:
            args += ["--dwba", self.ed_dwba.text().strip() or "DWBA.root"]
        self._busy("sim")
        self.prog.setRange(0, 100)
        self.prog.setValue(0)
        self.proc.start(solaris_cmd(*args), cfgp.parent)

    def _line(self, ln):
        m = re.search(r"\[\s*(\d+)%\]", ln)
        if m and self.mode == "sim":
            self.prog.setValue(int(m.group(1)))

    def _done(self, code):
        mode = self.mode
        self._busy(None)
        self.prog.setRange(0, 100)
        if mode == "dwba":
            self.prog.setValue(100 if code == 0 else 0)
            root = self.dwba_tab._root()
            self.dwba_tab._done(code)            # refresh its plot and buttons
            if code == 0 and root.is_file():
                self.use_dwba(root)
                self.proc.append(f"θCM weights: {self.ed_dwba.text()}; now the simulation\n")
                self._sim()
            else:
                self.proc.append("The DWBA calculation failed; the simulation does not run.\n")
                self._release_config()
        else:
            self._release_config()
            if code == 0 and self.out_path and self.out_path.is_file():
                self.prog.setValue(100)
                self.finished_ok.emit(self.out_path)


# ================================================================= DWBA tab
def read_xsec_txt(path):
    """DWBA.Xsec.txt -> (reaction labels, column names, angles, [sigma columns])."""
    labels, header, rows = [], None, []
    for ln in Path(path).read_text(errors="replace").splitlines():
        s = ln.strip()
        if not s:
            continue
        if s.startswith("#"):
            labels.append(s[1:].strip())
        elif header is None:
            header = s.split()
        else:
            try:
                rows.append([float(x) for x in s.split()])
            except ValueError:
                pass
    a = np.array(rows) if rows else np.zeros((0, 1))
    return labels, header or [], a[:, 0] if len(a) else np.array([]), [a[:, k] for k in range(1, a.shape[1])] if len(a) else []


# DWBA channel lines, their checks and matching with config.jsonc: dwbainput.py
from dwbainput import (CH_COLS, POT_CODES, _POT_GUESS, potential_refs, is_channel_line, parse_channel,  # noqa: E402,F401
                       format_channel, channels_of, write_channels, check_channel, spin_mismatch)
import dwbainput  # noqa: E402


class IaeaChannelsDialog(QtWidgets.QDialog):
    """Pick IAEA levels of a reaction's heavy recoil and make DWBA channels of them. Each level shows
    the spin-pi and orbital the channel would get (orbital: a shell-model guess); levels that already
    have a channel of that reaction are shown but cannot be picked. .chosen: the channel dicts to add."""

    COLS = ["", "Ex [MeV]", "IAEA Jπ", "spin-π", "orbital", "note"]

    def __init__(self, table, reactions, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Add IAEA levels as DWBA channels")
        self.resize(720, 520)
        self.ct = table
        self.chosen = []
        self.cands = []                  # (channel dict, pickable)
        self._worker = None
        self.cmb_rx = QtWidgets.QComboBox(editable=True)
        self.cmb_rx.addItems(reactions)
        self.cmb_rx.setMinimumWidth(170)
        self.cmb_rx.setToolTip("levels of the heavy recoil (the last nucleus) of this reaction")
        self.cmb_flt = QtWidgets.QComboBox()
        self.cmb_flt.addItems(["all", "known", "+", "-", "+all", "-all"])
        self.cmb_flt.setToolTip("all: every level; known: firm Jπ; + / -: firm parity; +all / -all: firm or tentative parity")
        self.sp_max = QtWidgets.QDoubleSpinBox(minimum=0, maximum=50, value=5, decimals=2, singleStep=0.5, suffix=" MeV")
        self.btn_load = QtWidgets.QPushButton("Load")
        self.btn_load.setToolTip("IAEA LiveChart levels, from the cache (iaea/ next to the config) when there")
        self.btn_load.clicked.connect(self.load)
        top = QtWidgets.QHBoxLayout()
        for w in [QtWidgets.QLabel("reaction"), self.cmb_rx, QtWidgets.QLabel("filter"), self.cmb_flt,
                  QtWidgets.QLabel("Ex ≤"), self.sp_max, self.btn_load]:
            top.addWidget(w)
        top.addStretch(1)
        self.info = QtWidgets.QLabel(wordWrap=True)
        self.table = QtWidgets.QTableWidget(0, len(self.COLS))
        self.table.setHorizontalHeaderLabels(self.COLS)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemChanged.connect(lambda _: self._count())
        note = QtWidgets.QLabel('<span style="color:#666666">The orbital is a guess (lowest l that the spins and '
                                'parities allow, node from the shell filling); check it, and fill the cells that '
                                'stay red, in the channel table. gs-spin, ELab and potentials come from a channel '
                                'of the same reaction, else from config.jsonc.</span>', wordWrap=True)
        b_all = QtWidgets.QPushButton("Check all")
        b_all.clicked.connect(lambda: self._check_all(True))
        b_none = QtWidgets.QPushButton("Check none")
        b_none.clicked.connect(lambda: self._check_all(False))
        self.btn_add = QtWidgets.QPushButton("Add checked", enabled=False)
        self.btn_add.setDefault(True)
        self.btn_add.clicked.connect(self._accept)
        b_cancel = QtWidgets.QPushButton("Cancel")
        b_cancel.clicked.connect(self.reject)
        bot = QtWidgets.QHBoxLayout()
        for w in [b_all, b_none]:
            bot.addWidget(w)
        bot.addStretch(1)
        bot.addWidget(self.btn_add)
        bot.addWidget(b_cancel)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addLayout(top)
        lay.addWidget(self.info)
        lay.addWidget(self.table, 1)
        lay.addWidget(note)
        lay.addLayout(bot)
        if reactions:
            QtCore.QTimer.singleShot(0, self.load)

    def done(self, result):
        self._closed = True
        if self._worker is not None:
            self._worker.cancel()
        super().done(result)

    def load(self):
        if self._worker is not None or getattr(self, "_closed", False):
            return
        import nucdata
        rx = self.cmb_rx.currentText().strip()
        m = dwbainput._RX.fullmatch(rx)
        mt = self.ct._mt()
        az = [mt.lookup(x) for x in m.groups()] if m else []
        if not m or any(a is None for a in az):
            self.info.setText('<span style="color:#ec4647">a reaction like 32Si(d,p)33Si</span>')
            return
        (At, Zt), _, _, (A, Z) = az
        flt, mx = self.cmb_flt.currentText(), self.sp_max.value()
        setup = getattr(self.ct.tab, "setup", None)
        cache = nucdata.cache_dir(str(setup.path) if setup and setup.path else None)
        self.btn_load.setEnabled(False)
        self.info.setText(f"loading the levels of {mt.name(A, Z)} …")

        def job():
            info = {}
            lv = nucdata.iaea_levels(A, Z, mt, cache=cache, info=info)
            if QtCore.QThread.currentThread().isInterruptionRequested():
                return None
            try:                                       # target gs Jpi: for gs-spin and the parity of the guess
                tl = nucdata.iaea_levels(At, Zt, mt, cache=cache)
                gs = min(tl, key=lambda L: L.Ex).jp if tl else ""
            except nucdata.IAEAError:
                gs = ""
            thr = nucdata.particle_threshold(A, Z, mt)
            return rx, nucdata.filter_levels(lv, flt, mx), gs, thr, info

        self._worker = Worker(job, self)
        self._worker.finished_with.connect(self._loaded)
        self._worker.start()

    def _loaded(self, res, err):
        self.btn_load.setEnabled(True)
        if err is not None:
            self.info.setText(f'<span style="color:#ec4647">{err}</span>')
            return
        rx, levels, gs, thr, info = res
        mt = self.ct._mt()
        template = self.ct.template(rx)
        chans = dwbainput.channels_from_levels(rx, levels, template, mt, gs)
        have = [float(c["Ex [MeV]"]) for c in self.ct.rows if c["reaction"] == rx and _num(c["Ex [MeV]"]) is not None]
        self.cands = []
        t = self.table
        t.blockSignals(True)
        t.setRowCount(len(levels))
        for r, (L, ch) in enumerate(zip(levels, chans)):
            dup = any(abs(L.Ex - e) <= dwbainput.TOL for e in have)
            self.cands.append((ch, not dup))
            notes = ch["comment"].replace("IAEA", "").strip(", ")
            notes = ", ".join(x for x in [("already a channel" if dup else ""), ("unbound" if L.Ex >= thr else ""), notes] if x)
            vals = ["", f"{L.Ex:.3f}", L.jp or "—", ch["spin-π (Ex)"], ch["orbital"], notes]
            for c, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                if c == 0:
                    it.setFlags(Qt.ItemFlag.ItemIsUserCheckable | (Qt.ItemFlag.ItemIsEnabled if not dup else Qt.ItemFlag.NoItemFlags))
                    it.setCheckState(Qt.CheckState.Checked if not dup else Qt.CheckState.Unchecked)
                if dup:
                    it.setForeground(QtGui.QColor(NEUTRAL))
                elif c in (3, 4) and not v:
                    it.setBackground(QtGui.QColor("#fde2e2"))
                t.setItem(r, c, it)
        t.resizeColumnsToContents()
        t.blockSignals(False)
        where = "fetched from IAEA, cached in" if info.get("fetched") else "from the cache"
        if gs:
            gs_txt = f"target gs {gs}"
        elif any(c["orbital"] for c in chans):
            gs_txt = "target gs Jπ not available: 0+ taken (even-even)"
        else:
            gs_txt = "target gs Jπ unknown: orbitals not guessed"
        self.info.setText(f"{mt.name(*mt.lookup(rx.split(')')[-1]))}: {len(levels)} level(s) pass the filter "
                          f"({where} {info.get('path')}); {gs_txt}; particle threshold {thr:.3f} MeV")
        self._count()

    def _check_all(self, on):
        for r in range(self.table.rowCount()):
            it = self.table.item(r, 0)
            if it.flags() & Qt.ItemFlag.ItemIsEnabled:
                it.setCheckState(Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)

    def _picked(self):
        return [self.cands[r][0] for r in range(self.table.rowCount())
                if self.cands[r][1] and self.table.item(r, 0).checkState() == Qt.CheckState.Checked]

    def _count(self):
        n = len(self._picked())
        self.btn_add.setEnabled(n > 0)
        self.btn_add.setText(f"Add {n} channel(s)" if n else "Add checked")

    def _accept(self):
        self.chosen = self._picked()
        self.accept()


def _num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


class ChannelTable(QtWidgets.QWidget):
    """The channels of the DWBA input as a table; "Write to DWBA file" puts them into the editor and saves."""
    written = QtCore.pyqtSignal()

    def __init__(self, dwba_tab, parent=None):
        super().__init__(parent)
        self.tab = dwba_tab
        self.refs = potential_refs()
        self.mt = None
        self.rows = []                 # list of channel dicts
        self.synced = []               # the channels of the editor text the table last followed
        self.n_bad = 0
        bar = QtWidgets.QHBoxLayout()
        b_add = QtWidgets.QPushButton("Add Channel")
        b_add.setToolTip("a new row: a copy of the selected (or last) channel, or one made from the config's first\n"
                         "enabled reaction and beam energy")
        b_add.clicked.connect(self.add)
        b_iaea = QtWidgets.QPushButton("Add IAEA levels…")
        b_iaea.setToolTip("channels for IAEA levels of a reaction's heavy recoil: pick the levels; spin-π from IAEA,\n"
                          "the orbital guessed from the spins and parities, the rest from a channel of that reaction")
        b_iaea.clicked.connect(self.add_iaea)
        b_del = QtWidgets.QPushButton("Remove")
        b_del.clicked.connect(self.remove)
        b_reset = QtWidgets.QPushButton("Reset to file")
        b_reset.setToolTip("the channels of the DWBA text again (drops edits not written)")
        b_reset.clicked.connect(self.reset)
        self.btn_write = QtWidgets.QPushButton("Write to DWBA file")
        self.btn_write.setToolTip("replace the channel lines of the DWBA input by these rows (comments and the header\n"
                                  "stay) and save it; Ctrl+Z in the editor (then Save) takes it back")
        self.btn_write.clicked.connect(self.write)
        self.status = QtWidgets.QLabel()
        for w in [b_add, b_iaea, b_del, b_reset, self.btn_write]:
            bar.addWidget(w)
        bar.addWidget(self.status, 1)
        self.table = QtWidgets.QTableWidget(0, len(CH_COLS))
        self.table.setHorizontalHeaderLabels(CH_COLS)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.itemChanged.connect(self._edited)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addLayout(bar)
        lay.addWidget(self.table, 1)

    # ---- model <-> table
    def _pot_combo(self, r, key):
        cb = QtWidgets.QComboBox()
        cb.addItem("", "")
        for c, ref in self.refs.items():
            short = re.split(r"\s+\(?\d{4}", ref)[0].strip()          # authors, without year and ranges
            cb.addItem(f"{c}  {short}"[:30], c)
            cb.setItemData(cb.count() - 1, ref, Qt.ItemDataRole.ToolTipRole)
        i = cb.findData(self.rows[r][key])
        cb.setCurrentIndex(max(i, 0))
        cb.currentIndexChanged.connect(lambda _, cb=cb, r=r, key=key: self._set(r, key, cb.currentData()))
        return cb

    def fill(self):
        if self.mt is None:
            import nucdata
            self.mt = nucdata.MassTable()
        t = self.table
        t.blockSignals(True)
        t.clearContents()
        t.setRowCount(len(self.rows))
        n_bad = 0
        for r, ch in enumerate(self.rows):
            bad = check_channel(ch, self.mt)
            n_bad += bool(bad)
            for c, key in enumerate(CH_COLS):
                if key in ("in potential", "out potential"):
                    t.setCellWidget(r, c, self._pot_combo(r, key))
                    it = QtWidgets.QTableWidgetItem("")
                else:
                    it = QtWidgets.QTableWidgetItem(ch[key])
                if key in bad:
                    it.setBackground(QtGui.QColor("#fde2e2"))
                    it.setToolTip(bad[key])
                t.setItem(r, c, it)
        t.resizeColumnsToContents()
        for key in ("in potential", "out potential"):
            t.setColumnWidth(CH_COLS.index(key), 210)
        t.blockSignals(False)
        self.n_bad = n_bad
        self._status()

    def _set(self, r, key, value):
        if 0 <= r < len(self.rows) and self.rows[r][key] != value:
            self.rows[r][key] = value
            self.fill()

    def _edited(self, item):
        key = CH_COLS[item.column()]
        if key in ("in potential", "out potential"):
            return
        self._set(item.row(), key, item.text().strip().replace(" ", ""))

    def _status(self):
        differs = [format_channel(c) for c in self.rows] != [format_channel(c) for c in self.synced]
        if self.n_bad:
            self.status.setText(f'<span style="color:#ec4647">{self.n_bad} channel(s) with problems (red cells; '
                                f'the tooltip says why)</span>')
        elif differs:
            self.status.setText('<span style="color:#b5520f">channels changed, not in the DWBA file yet</span>')
        elif self.tab.editor.document().isModified():
            self.status.setText('<span style="color:#008a17">channels = the editor</span> '
                                '<span style="color:#b5520f">(not saved)</span>')
        else:
            self.status.setText('<span style="color:#008a17">✔ channels = DWBA file</span>')
        self.btn_write.setEnabled(differs and not self.n_bad)
        self.btn_write.setText("Write to DWBA file" + (" *" if differs else ""))

    # ---- following the editor
    def follow(self, text):
        """The editor text changed (loaded, typed, written): follow it unless the table has edits not written."""
        new = channels_of(text)
        if self.synced is not None and [format_channel(c) for c in self.rows] != [format_channel(c) for c in self.synced]:
            self.synced = new
            self._status()
            return
        self.rows = [dict(c) for c in new]
        self.synced = new
        self.fill()

    def reset(self):
        self.rows = [dict(c) for c in channels_of(self.tab.editor.toPlainText())]
        self.synced = [dict(c) for c in self.rows]
        self.fill()

    # ---- edits
    def _mt(self):
        if self.mt is None:
            import nucdata
            self.mt = nucdata.MassTable()
        return self.mt

    def _cfg(self):
        return self.tab.setup.cfg if getattr(self.tab, "setup", None) else None

    def _new_channel(self, R=None):
        """A channel made from config reaction R (default: the first enabled one) and the beam energy."""
        ch = {k: "" for k in CH_COLS}
        ch.update({"gs-spin": "0", "orbital": "0d5/2", "spin-π (Ex)": "5/2+", "Ex [MeV]": "0.000", "comment": ""})
        cfg = self._cfg()
        if R is None and cfg:
            R = next((R for R in cfg.reactions if R.enabled), None)
        if R is not None:
            mt = self._mt()
            light, target = mt.name(R.lightA, R.lightZ), mt.name(cfg.targetA, cfg.targetZ)
            ch["reaction"] = R.name
            ch["ELab"] = f"{cfg.beam_E_MeVu:g}MeV/u"
            ch["in potential"] = _POT_GUESS.get(target, "")
            ch["out potential"] = _POT_GUESS.get(light, "")
        return ch

    def template(self, reaction):
        """Defaults for a new channel of `reaction`: its last channel in the table, else the config
        reaction of that name, else the last channel; spin, orbital and Ex left for the caller."""
        same = [c for c in self.rows if c["reaction"] == reaction]
        cfg = self._cfg()
        R = next((R for R in cfg.channels if R.name == reaction), None) if cfg else None
        if same:
            t = dict(same[-1])
        elif R is not None:
            t = self._new_channel(R)
            t["gs-spin"] = ""
        else:
            t = dict(self.rows[-1]) if self.rows else self._new_channel()
            t["gs-spin"] = ""
        t.update({"reaction": reaction, "orbital": t["orbital"] if re.fullmatch(r"\d+L=\d+", t["orbital"]) else "",
                  "spin-π (Ex)": "", "Ex [MeV]": "", "comment": ""})
        return t

    def add_iaea(self):
        """'Add IAEA levels…': the reactions offered are those of the table, then the config's (transfer first)."""
        names = []
        for c in self.rows:
            if c["reaction"] and c["reaction"] not in names:
                names.append(c["reaction"])
        cfg = self._cfg()
        # every (reaction, beam) of the config; an isomeric beam's channel ("32Si[1.5](d,p)...") is not a
        # Ptolemy reaction: its levels take the ground-state beam's DWBA in the simulation
        for R in (cfg.channels if cfg else []):
            if R.name not in names and R.beam_label == R.beam_name:
                names.append(R.name)
        sel = sorted({ix.row() for ix in self.table.selectedIndexes()})
        if sel and self.rows[sel[-1]]["reaction"] in names:                  # the selected row's reaction first
            names.insert(0, names.pop(names.index(self.rows[sel[-1]]["reaction"])))
        else:
            names.sort(key=lambda n: not dwbainput._is_transfer(n))
        dlg = IaeaChannelsDialog(self, names, self)
        if dlg.exec() and dlg.chosen:
            self.add_rows(sorted(dlg.chosen, key=lambda c: float(c["Ex [MeV]"])))
            self.status.setText(self.status.text() + f'  <span style="color:#666666">({len(dlg.chosen)} IAEA channel(s) '
                                                     f'added: check the orbitals, then Write)</span>')

    def add(self):
        sel = sorted({ix.row() for ix in self.table.selectedIndexes()})
        if self.rows:
            ch = dict(self.rows[sel[-1] if sel else -1])
            ch["comment"] = ""
        else:
            ch = self._new_channel()
        self.rows.insert((sel[-1] + 1) if sel else len(self.rows), ch)
        self.fill()
        r = (sel[-1] + 1) if sel else len(self.rows) - 1
        self.table.setCurrentCell(r, CH_COLS.index("Ex [MeV]"))

    def add_rows(self, chs):
        """Append channel dicts (e.g. the config levels without a channel); empty cells show red until filled."""
        n0 = len(self.rows)
        self.rows += [dict(c) for c in chs]
        self.fill()
        if chs:
            self.table.setCurrentCell(n0, CH_COLS.index("gs-spin"))

    def unwritten(self):
        return [format_channel(c) for c in self.rows] != [format_channel(c) for c in (self.synced or [])]

    def remove(self):
        for r in sorted({ix.row() for ix in self.table.selectedIndexes()}, reverse=True):
            if 0 <= r < len(self.rows):
                self.rows.pop(r)
        self.fill()

    def write(self):
        if self.n_bad or self.tab.path is None:
            return
        ed = self.tab.editor
        new = write_channels(ed.toPlainText(), self.rows)
        self.synced = [dict(c) for c in self.rows]          # what the text is about to hold
        if new != ed.toPlainText():
            ed.set_text_undoable(new)
        if not self.tab.save():
            return
        self.follow(ed.toPlainText())
        self.written.emit()


class FileViewer(QtWidgets.QDialog):
    """A read-only window on a text file (the DWBA .in / .out / .Xsec.txt), with find; it reloads itself
    when the file changes on disk (after a run)."""

    def __init__(self, path, parent=None):
        super().__init__(parent)
        self.path = Path(path)
        self.setWindowTitle(self.path.name)
        self.resize(900, 700)
        self.text = QtWidgets.QPlainTextEdit(readOnly=True)
        self.text.setLineWrapMode(QtWidgets.QPlainTextEdit.LineWrapMode.NoWrap)
        f = QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont)
        self.text.setFont(f)
        self.lbl = QtWidgets.QLabel()
        self.ed_find = QtWidgets.QLineEdit(placeholderText="find (Enter: next, Shift+Enter: previous)")
        self.ed_find.returnPressed.connect(lambda: self.find(back=bool(QtWidgets.QApplication.keyboardModifiers()
                                                                          & Qt.KeyboardModifier.ShiftModifier)))
        b_reload = QtWidgets.QPushButton("Reload")
        b_reload.clicked.connect(self.reload)
        b_end = QtWidgets.QPushButton("End")
        b_end.setToolTip("jump to the end (ptolemy writes its errors and the CPU time there)")
        b_end.clicked.connect(lambda: self.text.moveCursor(QtGui.QTextCursor.MoveOperation.End))
        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(self.lbl, 1)
        bar.addWidget(self.ed_find)
        bar.addWidget(b_end)
        bar.addWidget(b_reload)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addLayout(bar)
        lay.addWidget(self.text, 1)
        QtGui.QShortcut(QtGui.QKeySequence.StandardKey.Find, self, activated=self.ed_find.setFocus)
        self.watch = QtCore.QFileSystemWatcher(self)
        self.watch.fileChanged.connect(lambda _: QtCore.QTimer.singleShot(300, self.reload))
        self.mtime = None
        self.reload()

    def reload(self):
        p = self.path
        if not p.is_file():
            self.lbl.setText(f'<span style="color:#ec4647">{_html(str(p))} not found</span>')
            self.text.setPlainText("")
            return
        st = p.stat()
        if self.mtime == st.st_mtime and self.text.toPlainText():
            return
        self.mtime = st.st_mtime
        bar = self.text.verticalScrollBar()
        pos = bar.value()
        self.text.setPlainText(p.read_text(errors="replace"))
        bar.setValue(pos)
        when = QtCore.QDateTime.fromSecsSinceEpoch(int(st.st_mtime)).toString("yyyy-MM-dd hh:mm:ss")
        self.lbl.setText(f"{_html(str(p))}  ({st.st_size / 1024:.0f} kB, {when})")
        if str(p) not in self.watch.files():
            self.watch.addPath(str(p))

    def find(self, back=False):
        s = self.ed_find.text()
        if not s:
            return
        flag = QtGui.QTextDocument.FindFlag.FindBackward if back else QtGui.QTextDocument.FindFlag(0)
        if not self.text.find(s, flag):                          # wrap around
            self.text.moveCursor(QtGui.QTextCursor.MoveOperation.End if back else QtGui.QTextCursor.MoveOperation.Start)
            if not self.text.find(s, flag):
                self.lbl.setText(f'<span style="color:#ec4647">"{_html(s)}" not found</span>')


class PtolemyHighlighter(QtGui.QSyntaxHighlighter):
    """ptolemy input: block title lines ($====…) bold, $ comments grey, the REACTION / CHANNEL lines blue."""

    def __init__(self, doc):
        super().__init__(doc)
        self.f_title = QtGui.QTextCharFormat()
        self.f_title.setForeground(QtGui.QColor("#1757ac"))
        self.f_title.setFontWeight(QtGui.QFont.Weight.Bold)
        self.f_com = QtGui.QTextCharFormat()
        self.f_com.setForeground(QtGui.QColor(TEXT2))
        self.f_key = QtGui.QTextCharFormat()
        self.f_key.setForeground(QtGui.QColor("#257de0"))

    def highlightBlock(self, text):
        if text.startswith(dwbainput.IN_TITLE):
            self.setFormat(0, len(text), self.f_title)
            return
        if re.match(r"\s*(REACTION:|CHANNEL\s)", text):
            self.setFormat(0, len(text), self.f_key)
        i = text.find("$")
        if i >= 0:
            self.setFormat(i, len(text) - i, self.f_com)


class DwbaTab(QtWidgets.QWidget):
    use_in_sim = QtCore.pyqtSignal(object)
    OUTPUTS = [(".out", "ptolemy's output"),
               (".Xsec.txt", "the cross-sections ExtractXSec wrote (angle, one column per channel)")]

    def __init__(self, parent=None):
        super().__init__(parent)
        self.path = None
        bar = QtWidgets.QHBoxLayout()
        for text, fn in [("Open…", self.open), ("Save", self.save), ("Save as…", self.save_as)]:
            b = QtWidgets.QPushButton(text)
            b.clicked.connect(fn)
            bar.addWidget(b)
        bar.addSpacing(16)
        self.btn_view = {}
        self.viewers = {}
        for ext, tip in self.OUTPUTS:
            b = QtWidgets.QPushButton(f"View {ext}")
            b.setToolTip(f"<file>{ext}: {tip} (read-only window; reloads after a run)")
            b.clicked.connect(lambda _, ext=ext: self.view(ext))
            bar.addWidget(b)
            self.btn_view[ext] = b
        self.lbl = QtWidgets.QLabel()
        bar.addStretch(1)
        bar.addWidget(self.lbl)
        self.editor = CodeEditor()
        self.hl = HashCommentHighlighter(self.editor.document())

        # the ptolemy input <file>.in: its own sub-tab, editable; hand edits are protected (dwbainput.in_state)
        self.in_editor = CodeEditor()
        self.in_editor.setLineWrapMode(QtWidgets.QPlainTextEdit.LineWrapMode.NoWrap)
        self.in_hl = PtolemyHighlighter(self.in_editor.document())
        b_in_save = QtWidgets.QPushButton("Save")
        b_in_save.setToolTip("save the .in (Ctrl+S here); a change from InFileCreator's output makes it hand-edited")
        b_in_save.clicked.connect(self.save_in)
        b_in_reload = QtWidgets.QPushButton("Reload")
        b_in_reload.setToolTip("the .in from disk again (drops unsaved edits)")
        b_in_reload.clicked.connect(lambda: self.load_in(force=True))
        self.lbl_in = QtWidgets.QLabel()
        self.lbl_in.setWordWrap(True)
        in_bar = QtWidgets.QHBoxLayout()
        in_bar.addWidget(b_in_save)
        in_bar.addWidget(b_in_reload)
        in_bar.addWidget(self.lbl_in, 1)
        in_page = QtWidgets.QWidget()
        il = QtWidgets.QVBoxLayout(in_page)
        il.setContentsMargins(0, 0, 0, 0)
        il.addLayout(in_bar)
        il.addWidget(self.in_editor, 1)
        QtGui.QShortcut(QtGui.QKeySequence.StandardKey.Save, self.in_editor, activated=self.save_in,
                        context=Qt.ShortcutContext.WidgetShortcut)
        self.in_editor.document().modificationChanged.connect(lambda _: self._in_status())
        self.in_timer = QtCore.QTimer(self, singleShot=True, interval=400)
        self.in_timer.timeout.connect(self._in_status)
        self.in_editor.textChanged.connect(self.in_timer.start)
        self.ed_tabs = QtWidgets.QTabWidget()
        self.ed_tabs.addTab(self.editor, "DWBA")
        self.ed_tabs.addTab(in_page, "DWBA.in")

        self.sp_min = QtWidgets.QDoubleSpinBox(minimum=0, maximum=180, value=0, suffix="°")
        self.sp_max = QtWidgets.QDoubleSpinBox(minimum=0, maximum=180, value=180, suffix="°")
        self.sp_step = QtWidgets.QDoubleSpinBox(minimum=0.1, maximum=30, value=1, suffix="°")
        self.cmb_ex = QtWidgets.QComboBox()
        self.cmb_ex.addItems(["xsec", "ratio", "rutherford"])
        self.btn_run = QtWidgets.QPushButton("Run DWBA")
        self.btn_run.setToolTip("InFileCreator (writes the .in from the DWBA input) -> ptolemy -> ExtractXSec;\n"
                                "asks first when the .in is hand-edited")
        self.btn_run.clicked.connect(self.run)
        self.btn_run_in = QtWidgets.QPushButton("Run ptolemy on .in", enabled=False)
        self.btn_run_in.setToolTip("ptolemy -> ExtractXSec on the .in as it is (DWBA.in sub-tab; saved first); no\n"
                                   "InFileCreator, so hand edits stay. The angles are the .in's own (anglemin= lines).")
        self.btn_run_in.clicked.connect(self.run_in)
        self.btn_extract = QtWidgets.QPushButton("Extract Xsec", enabled=False)
        self.btn_extract.setToolTip("only ExtractXSec: .Xsec.txt and .root again from the existing .out with this\n"
                                    "extract choice (xsec / ratio / rutherford); ptolemy is not run again")
        self.btn_extract.clicked.connect(self.extract)
        self.btn_stop = QtWidgets.QPushButton("Stop", enabled=False)
        self.btn_use = QtWidgets.QPushButton("Use in simulation", enabled=False)
        self.btn_use.clicked.connect(lambda: self.use_in_sim.emit(self._root()))
        self.chk_log = QtWidgets.QCheckBox("log y", checked=True)
        self.chk_log.toggled.connect(self.plot_xsec)
        ctl = QtWidgets.QHBoxLayout()
        for w in [QtWidgets.QLabel("angles"), self.sp_min, self.sp_max, QtWidgets.QLabel("step"), self.sp_step,
                  QtWidgets.QLabel(" extract"), self.cmb_ex, self.btn_run, self.btn_run_in, self.btn_extract, self.btn_stop,
                  self.btn_use, self.chk_log]:
            ctl.addWidget(w)
        ctl.addStretch(1)
        self.proc = ProcessLog()
        self.btn_stop.clicked.connect(self.proc.stop)
        self.proc.done.connect(self._done)
        self.plot = PlotPanel(figsize=(7, 4))

        right = QtWidgets.QSplitter(Qt.Orientation.Vertical)
        right.addWidget(self.plot)
        right.addWidget(self.proc)
        right.setStretchFactor(0, 3)
        right.setStretchFactor(1, 1)
        split = QtWidgets.QSplitter()
        split.addWidget(self.ed_tabs)
        split.addWidget(right)
        split.setStretchFactor(0, 1)
        split.setStretchFactor(1, 1)
        split.setSizes([1000, 1000])            # editor : plot = 1 : 1 (scaled to the real width)
        self.ed_tabs.setMinimumWidth(200)
        right.setMinimumWidth(200)
        self.split_bottom = split
        self.setup = None                       # SetupTab (defaults of a new channel), set by MainWindow
        self.channels = ChannelTable(self)
        self.ch_timer = QtCore.QTimer(self, singleShot=True, interval=400)
        self.ch_timer.timeout.connect(lambda: self.channels.follow(self.editor.toPlainText()))
        self.editor.textChanged.connect(self.ch_timer.start)
        self.editor.document().modificationChanged.connect(lambda _: (self.channels._status(), self._in_status()))
        vsplit = QtWidgets.QSplitter(Qt.Orientation.Vertical)
        vsplit.addWidget(self.channels)
        vsplit.addWidget(split)
        vsplit.setStretchFactor(0, 1)
        vsplit.setStretchFactor(1, 2)
        vsplit.setSizes([300, 550])
        self.channels.table.setMinimumHeight(120)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addLayout(bar)
        lay.addLayout(ctl)
        lay.addWidget(vsplit, 1)

    def _root(self):
        return self.path.with_name(self.path.name + ".root")

    def _output(self, ext):
        return self.path.with_name(self.path.name + ext) if self.path else None

    def _files_state(self):
        """View buttons, Run ptolemy on .in and Extract Xsec follow which files exist."""
        for ext, b in self.btn_view.items():
            f = self._output(ext)
            b.setEnabled(bool(f and f.is_file()))
        idle = not self.proc.running()
        out, inf = self._output(".out"), self._output(".in")
        self.btn_extract.setEnabled(bool(out and out.is_file()) and idle)
        self.btn_run_in.setEnabled(bool(inf and (inf.is_file() or self.in_editor.toPlainText().strip())) and idle)
        self.btn_run.setEnabled(idle)

    def _busy(self):
        for b in (self.btn_run, self.btn_run_in, self.btn_extract):
            b.setEnabled(False)
        self.btn_stop.setEnabled(True)
        self.proc.log.clear()

    # ---- the ptolemy input <file>.in
    def in_state(self):
        """"none" / "generated" / "edited" for the .in, counting unsaved edits in its sub-tab."""
        if self.path is None:
            return "none"
        if self.in_editor.document().isModified():
            return dwbainput.in_state(self.path, self.in_editor.toPlainText())
        return dwbainput.in_state(self.path)

    def in_edited(self):
        return self.in_state() == "edited"

    def load_in(self, force=False):
        """The .in into its sub-tab (after load and after runs); unsaved edits are kept unless force."""
        if self.path is None:
            return
        if self.in_editor.document().isModified() and not force:
            self._in_status()
            return
        f = self._output(".in")
        text = f.read_text(errors="replace") if f.is_file() else ""
        if text != self.in_editor.toPlainText():
            bar = self.in_editor.verticalScrollBar()
            pos = bar.value()
            self.in_editor.setPlainText(text)
            bar.setValue(pos)
        self.in_editor.document().setModified(False)
        self._in_status()

    def save_in(self):
        if self.path is None:
            return False
        f = self._output(".in")
        try:
            fileio.replace_text(f, self.in_editor.toPlainText())
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, "SolSim", f"Cannot write {f}:\n{e.strerror}")
            return False
        self.in_editor.document().setModified(False)
        self._in_status()
        self._files_state()
        return True

    def maybe_save_in(self, why=""):
        """Unsaved .in edits: Save / Discard (reload from disk) / Cancel. True to go on."""
        if self.path is None or not self.in_editor.document().isModified():
            return True
        r = QtWidgets.QMessageBox.question(
            self, "SolSim", f"{self.path.name}.in has unsaved edits{why}. Save them?",
            QtWidgets.QMessageBox.StandardButton.Save | QtWidgets.QMessageBox.StandardButton.Discard
            | QtWidgets.QMessageBox.StandardButton.Cancel)
        if r == QtWidgets.QMessageBox.StandardButton.Save:
            return self.save_in()
        if r == QtWidgets.QMessageBox.StandardButton.Discard:
            self.load_in(force=True)
            return True
        return False

    def _in_status(self):
        if self.path is None:
            return
        name = self.path.name + ".in"
        st = self.in_state()
        mod = self.in_editor.document().isModified()
        text = self.in_editor.toPlainText()
        if st == "none" and not text.strip():
            note = '<span style="color:#666666">not made yet: Run DWBA writes it (InFileCreator)</span>'
        elif st == "edited":
            note = ('<span style="color:#b5520f">✎ hand-edited: Run DWBA asks before InFileCreator overwrites it; '
                    '"Run ptolemy on .in" keeps it</span>')
        else:
            note = '<span style="color:#008a17">= InFileCreator output</span>'
        if mod:
            note += ' <span style="color:#b5520f">(not saved)</span>'
        errs, warns = dwbainput.check_in(text) if text.strip() else ([], [])
        if errs:
            note += f'<br><span style="color:#ec4647">{_html(errs[0])}' + (f" (+{len(errs) - 1} more)" if len(errs) > 1 else "") + "</span>"
        elif warns:
            note += f'<br><span style="color:#b5520f">{_html(warns[0])}</span>'
        ang = dwbainput.in_angles(text)
        if ang:
            note += f'  <span style="color:#666666">angles {ang[0]:g}–{ang[1]:g}° step {ang[2]:g} (from the .in)</span>'
        self.lbl_in.setText(note)
        self.ed_tabs.setTabText(1, name + (" ✎" if st == "edited" else "") + (" *" if mod else ""))
        self.ed_tabs.setTabText(0, self.path.name + (" *" if self.editor.document().isModified() else ""))

    def run_in(self):
        """ptolemy -> ExtractXSec on the .in as it is (no InFileCreator)."""
        if self.proc.running() or self.path is None:
            return
        if self.in_editor.document().isModified() and not self.save_in():
            return
        errs, _ = dwbainput.check_in(self.in_editor.toPlainText())
        if errs:
            QtWidgets.QMessageBox.warning(self, "DWBA", f"{self.path.name}.in cannot run:\n\n" + "\n".join(errs))
            return
        self._busy()
        self.proc.start(solaris_cmd("dwba", self._output(".in"), "--extract", self.cmb_ex.currentText()), self.path.parent)

    def ask_overwrite_in(self):
        """The .in is hand-edited: "overwrite" (InFileCreator), "in" (run the edited .in) or None (cancel)."""
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle("DWBA")
        box.setIcon(QtWidgets.QMessageBox.Icon.Question)
        box.setText(f"{self.path.name}.in is hand-edited.")
        box.setInformativeText("InFileCreator would overwrite it with what the DWBA input says. "
                               "Run ptolemy on the edited .in instead?")
        b_in = box.addButton("Run ptolemy on the edited .in", QtWidgets.QMessageBox.ButtonRole.AcceptRole)
        b_ow = box.addButton("Overwrite with InFileCreator", QtWidgets.QMessageBox.ButtonRole.DestructiveRole)
        box.addButton(QtWidgets.QMessageBox.StandardButton.Cancel)
        box.setDefaultButton(b_in)
        box.exec()
        return {b_in: "in", b_ow: "overwrite"}.get(box.clickedButton())

    def save_if_needed(self):
        """Save the DWBA input only when it changed (or is new), so its time stamp stays meaningful."""
        if self.path is not None and (self.editor.document().isModified() or not self.path.is_file()):
            return self.save()
        return True

    def view(self, ext):
        f = self._output(ext)
        if f is None:
            return
        v = self.viewers.get(ext)
        if v is None or v.path != f:
            if v is not None:
                v.close()
            v = self.viewers[ext] = FileViewer(f, self)
        else:
            v.reload()
        v.show()
        v.raise_()
        v.activateWindow()

    def extract(self):
        """Only ExtractXSec on the existing .out (another extract choice, no ptolemy run)."""
        if self.proc.running() or self.path is None:
            return
        self._busy()
        self.proc.start(solaris_cmd("dwba", self.path, "--steps", "extract", "--extract", self.cmb_ex.currentText()),
                        self.path.parent)

    def load(self, path):
        path = Path(path)
        text = path.read_text(errors="replace") if path.is_file() else ""
        self.path = path.resolve()
        self.editor.setPlainText(text)
        self.editor.document().setModified(False)
        self.lbl.setText(str(self.path) + ("" if path.is_file() else "  (new)"))
        self.btn_use.setEnabled(self._root().is_file())
        self.channels.synced = None
        self.channels.rows = []
        self.channels.follow(text)
        self.load_in(force=True)
        self._files_state()
        self.plot_xsec()

    def open(self):
        if not self.maybe_save():
            return
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Open DWBA input", str(self.path.parent if self.path else REPO))
        if f:
            self.load(f)

    def maybe_save(self):
        if not self.maybe_save_in():
            return False
        if not unsaved(self.editor, self.path):
            return True
        r = QtWidgets.QMessageBox.question(
            self, "SolSim", f"{self.path.name} has unsaved changes. Save them?",
            QtWidgets.QMessageBox.StandardButton.Save | QtWidgets.QMessageBox.StandardButton.Discard
            | QtWidgets.QMessageBox.StandardButton.Cancel)
        if r == QtWidgets.QMessageBox.StandardButton.Save:
            return self.save()
        return r == QtWidgets.QMessageBox.StandardButton.Discard

    def save(self):
        try:
            fileio.replace_text(self.path, self.editor.toPlainText())
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, "SolSim", f"Cannot write {self.path}:\n{e.strerror}")
            return False
        self.editor.document().setModified(False)
        self.lbl.setText(str(self.path))
        self._in_status()
        return True

    def save_as(self):
        if not self.maybe_save_in(" (the .in of the old name)"):
            return
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save DWBA input as", str(self.path))
        if f:
            old, self.path = self.path, Path(f).resolve()
            if not self.save():
                self.path = old
                return
            self.load_in(force=True)
            self._files_state()
            self.plot_xsec()

    def run(self):
        """Run DWBA: the whole chain; a hand-edited .in is not overwritten without asking."""
        if self.proc.running() or not self.save_if_needed():
            return
        if self.sp_min.value() >= self.sp_max.value():
            QtWidgets.QMessageBox.warning(self, "DWBA", "angle min must be below max")
            return
        overwrite = False
        if self.in_edited():
            ans = self.ask_overwrite_in()
            if ans is None:
                return
            if ans == "in":
                self.run_in()
                return
            overwrite = True
            self.in_editor.document().setModified(False)        # its unsaved edits go too
        self._busy()
        self.proc.start(solaris_cmd("dwba", self.path, "--angles", self.sp_min.value(), self.sp_max.value(),
                                    self.sp_step.value(), "--extract", self.cmb_ex.currentText(),
                                    *(["--overwrite-in"] if overwrite else [])), self.path.parent)

    def _done(self, code):
        self.btn_stop.setEnabled(False)
        self.btn_use.setEnabled(code == 0 and self._root().is_file())
        self.load_in()
        self._files_state()
        for v in self.viewers.values():
            v.reload()
        self.plot_xsec()

    def plot_xsec(self):
        fig = self.plot.fig
        fig.clear()
        ax = fig.add_subplot()
        txt = self.path.with_name(self.path.name + ".Xsec.txt") if self.path else None
        if not txt or not txt.is_file():
            ax.text(0.5, 0.5, "no .Xsec.txt yet: Run DWBA", ha="center", va="center", color=TEXT2, transform=ax.transAxes)
            ax.set_axis_off()
            self.plot.canvas.draw_idle()
            return
        labels, header, ang, cols = read_xsec_txt(txt)
        n = len(cols)
        for k, y in enumerate(cols):
            name = labels[k] if k < len(labels) else (header[k + 1] if k + 1 < len(header) else f"col {k + 1}")
            y = np.where(y > 0, y, np.nan) if self.chk_log.isChecked() else y
            ax.plot(ang, y, color=series_color(k, n), label=name)
        if self.chk_log.isChecked():
            ax.set_yscale("log")
        ax.set_xlabel("θCM [deg]")
        unit = {"xsec": "dσ/dΩ [mb/sr]", "ratio": "σ / σ_Rutherford", "rutherford": "σ_Rutherford [mb/sr]"}
        ax.set_ylabel(unit.get(self.cmb_ex.currentText(), "σ"))
        ax.set_title(txt.name)
        if n <= len(SERIES):
            ax.legend(loc="best")
        self.plot.remember_view()
        self.plot.canvas.draw_idle()


# ================================================================= Sim Result tab
import resultdata
from resultdata import (GateError, ResultReadError, gate_branches, eval_gate, PAD_BRANCHES,
                        EXCAL_VARIANTS, HIT_NO_ENERGY, fit_gauss, fit_levels, fwhm_text)


class SimResultTab(QtWidgets.QWidget):
    """transfer.root drawn pad by pad as simChecker.jsonc says: one channel at a time (the combo box), or
    every channel together when "allChannels" is true (then pExCal is drawn as pQCal)."""

    def __init__(self, setup, checker, parent=None):
        super().__init__(parent)
        self.setup = setup
        self.checker = checker              # CheckerEditor
        self.chk = None                     # last valid SimCheckerConfig
        self.path = None
        self._file = None
        self.tree = None
        self.branches = set()
        self.data = None
        self.dirty = False
        self._worker = None
        self._generation = 0
        self._cache = resultdata.ResultCache()
        self._aggregate = None
        self.chunk_threshold = 100_000
        self.chunk_step_size = "4 MB"
        self._pending_reduction = None
        self._reduce_timer = QtCore.QTimer(self)
        self._reduce_timer.setSingleShot(True)
        self._reduce_timer.timeout.connect(self._start_reduction)
        self._large = False
        bar = QtWidgets.QHBoxLayout()
        b_open = QtWidgets.QPushButton("Open…")
        b_open.clicked.connect(self.open)
        b_reload = QtWidgets.QPushButton("Reload")
        b_reload.clicked.connect(lambda: self.path and self.load(self.path))
        self.cmb = QtWidgets.QComboBox()
        self.cmb.currentIndexChanged.connect(self.redraw)
        self.lbl_cmb = QtWidgets.QLabel("  reaction")
        self.lbl = QtWidgets.QLabel()
        self.lbl_gate = QtWidgets.QLabel()
        self.lbl_gate.setToolTip("edit the pads, the gate and the ranges in simChecker.jsonc (Simulate tab)")
        for w in [b_open, b_reload, self.lbl_cmb, self.cmb]:
            bar.addWidget(w)
        bar.addWidget(self.lbl_gate, 1)
        self.plot = PlotPanel(figsize=(12, 7))
        self.info = QtWidgets.QPlainTextEdit(readOnly=True)
        self.info.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont))
        self.info.setMaximumHeight(110)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addLayout(bar)
        lay.addWidget(self.lbl)
        lay.addWidget(self.plot, 1)
        lay.addWidget(self.info)
        checker.changed.connect(self.set_checker)
        self.set_checker(checker.cfg)

    # ---- inputs
    def set_checker(self, c):
        if c is None:
            self.lbl_gate.setText('  <span style="color:#ec4647">simChecker.jsonc has errors (Simulate tab); '
                                  'showing the last valid settings</span>')
            return
        self._invalidate_work()
        self.chk = c
        every = getattr(c, "allChannels", False)
        self.lbl_cmb.setVisible(not every)
        self.cmb.setVisible(not every)
        self.lbl_gate.setText(("  all channels, " if every else "  ")
                              + f"gate: <code>{_html(c.gate)}</code>   (simChecker.jsonc, Simulate tab)")
        self.dirty = True
        if self.isVisible():
            self.redraw()

    def showEvent(self, ev):
        super().showEvent(ev)
        if self.dirty:
            self.redraw()

    def open(self):
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Open simulation output", str(self.setup.path.parent), "ROOT (*.root)")
        if f:
            self.load(f)

    def _invalidate_work(self):
        self._reduce_timer.stop()
        self._pending_reduction = None
        self._generation += 1
        if self._worker is not None:
            self._worker.cancel()
            self._worker = None
        self._aggregate = None

    def _clear_result(self):
        self._invalidate_work()
        self._cache.clear()
        if self._file is not None:
            self._file.close()
            self._file = None
        self.tree = None
        self.branches = set()
        self.data = None
        self.cfg = None
        self.reactions, self.hit_meaning, self.levels = {}, {}, {}
        self.inR = self.sel = None
        self.pad_errors = []
        self.dirty = False
        self.cmb.blockSignals(True)
        self.cmb.clear()
        self.cmb.blockSignals(False)
        self.lbl.clear()
        self.info.clear()
        self.plot.fig.clear()
        self.plot.remember_view()
        self.plot.toolbar.update()
        self.plot.canvas.draw_idle()

    def _result_error(self, error):
        self._clear_result()
        message = f"Cannot display {self.path}:\n{error}\nRegenerate the simulation output or reload it."
        self.lbl.setText(f"{self.path} — result unavailable")
        self.info.setPlainText(message)

    def load(self, path):
        import uproot
        cur = self.cmb.currentData()
        self._clear_result()
        self.path = path = Path(path).resolve()
        try:
            self._file_identity = resultdata.file_identity(path)
            self._file = f = uproot.open(path, array_cache=None)
            self.tree = f["tree"]
            self.branches = set(self.tree.keys())
            missing = {"hit", "rID", "ExID"} - self.branches
            if missing:
                raise ResultReadError("Missing required branches: " + ", ".join(sorted(missing)))
            self._large = self.tree.num_entries > self.chunk_threshold
            self.data = {} if self._large else self.tree.arrays(["hit", "rID", "ExID"], library="np")

            def lines(name):
                return [str(x).rstrip("\n") for x in f[name].member("fLines")] if name in f else []
            self.reactions = {}
            for ln in lines("ListOfReactions"):
                m = re.match(r"\s*(\d+)\s*\|\s*(.*?)\s*(@.*)?$", ln)
                if m:
                    self.reactions[int(m.group(1))] = re.sub(r"\^\{(\w+)\}", r"\1", m.group(2))
            self.hit_meaning = {}
            for ln in lines("hitMeaning"):
                m = re.match(r"\s*(-?\d+)\s*=\s*(.*)", ln)
                if m:
                    self.hit_meaning[int(m.group(1))] = m.group(2).strip()
            # levels per reaction: ExID_ReactID_List and AllExList, row by row (ExID counts within a reaction)
            self.levels = {}
            for a, b in zip(lines("ExID_ReactID_List")[1:], lines("AllExList")[1:]):
                try:
                    r, ex = int(a.split()[1]), float(b.split()[0])
                except (IndexError, ValueError):
                    continue
                self.levels.setdefault(r, []).append(ex)
            try:   # the config that made the file
                self.cfg = configcheck.load_text("\n".join(lines("config")), f"{path.name}:config")
            except Exception:
                self.cfg = None
        except Exception as e:
            self._result_error(e)
            return
        self.lbl.setText(f"{self.path}   ({self.tree.num_entries:,} events)"
                         + ("" if self.cfg else "   — its config could not be read: no detector geometry"))
        self.cmb.blockSignals(True)
        self.cmb.clear()
        for k, name in sorted(self.reactions.items()):
            self.cmb.addItem(f"{k}: {name}", k)
        i = self.cmb.findData(cur)
        self.cmb.setCurrentIndex(i if i >= 0 else 0)
        self.cmb.blockSignals(False)
        self.dirty = True
        if self.isVisible():
            self.redraw()

    def get(self, name):
        """Branch as a numpy array (read on first use), or None if the tree has no such branch."""
        if name not in self.branches:
            return None
        if self._large:
            raise ResultReadError("Large results must use chunked reduction")
        if name not in self.data:
            try:
                self.data.update(self.tree.arrays([name], library="np"))
            except Exception as e:
                raise ResultReadError(f'Cannot read branch "{name}": {e}') from e
        return self.data[name]

    # ---- drawing
    def redraw(self):
        self._invalidate_work()
        if self.data is None or self.chk is None or self.cmb.currentIndex() < 0:
            return
        self.dirty = False
        self.plot.fig.clear()
        r = self._reaction()
        c = copy.deepcopy(self.chk)
        metadata = dict(config=copy.deepcopy(self.cfg), levels=copy.deepcopy(self.levels),
                        reactions=dict(self.reactions))
        try:
            key = resultdata.result_key(self.path, r, c, **metadata)
            if key[:-1] != self._file_identity:
                self.load(self.path)
                if self.data is not None and not self.isVisible():
                    self.redraw()
                return
            cached = self._cache.get(key)
            if cached is not None:
                self._render_result(cached)
                return
            if not self._large:
                self.data = resultdata.read_union(self.tree, c)
                inR = (self.data["rID"] == r) if r != resultdata.ALL else np.ones(len(self.data["rID"]), dtype=bool)
                self.inR = inR
                self.sel = np.zeros(len(inR), dtype=bool)
                self.sel[inR] = eval_gate(c.gate, {k: v[inR] for k, v in self.data.items()})
                result = resultdata.aggregate_arrays(self.data, r, c, **metadata,
                                                     context_builder=lambda _: self._context(r))
                self._cache.put(key, result)
                self._render_result(result)
                return
        except Exception as e:
            self._reduction_error(e)
            return
        self._pending_reduction = (key, self._generation, self.path, r, c, metadata)
        self.info.setPlainText("Reading result in bounded chunks…")
        self.plot.canvas.draw_idle()
        self._start_reduction()

    def _reaction(self):
        """The channel (rID) the combo box shows, or resultdata.ALL with "allChannels"."""
        return resultdata.ALL if getattr(self.chk, "allChannels", False) else self.cmb.currentData()

    def _start_reduction(self):
        if self._pending_reduction is None:
            return
        if any(w.owner is self for w in Worker.active):
            self._reduce_timer.start(10)
            return
        key, generation, path, r, c, metadata = self._pending_reduction
        self._pending_reduction = None
        if getattr(self.window(), "_closing", False):
            return
        step_size = self.chunk_step_size
        worker = Worker(lambda: resultdata.aggregate_file(
            path, r, c, **metadata, step_size=step_size, cancelled=lambda: worker.cancelled), self)
        self._worker = worker
        worker.request_key = key
        worker.generation = generation
        worker.finished_with.connect(self._reduced)
        worker.start()

    @QtCore.pyqtSlot(object, object)
    def _reduced(self, result, error):
        worker = self.sender()
        if worker is not self._worker or worker.generation != self._generation:
            return
        try:
            key = resultdata.result_key(self.path, self._reaction(), self.chk,
                                        config=self.cfg, levels=self.levels, reactions=self.reactions)
            if key != worker.request_key:
                return
        except OSError:
            return
        if error is not None:
            self._reduction_error(error)
            return
        self._cache.put(key, result)
        self._render_result(result)

    def _reduction_error(self, error):
        if isinstance(error, GateError):
            self.info.setPlainText(f"gate in simChecker.jsonc: {error}")
            self.plot.remember_view()
            self.plot.canvas.draw_idle()
        elif not isinstance(error, resultdata.Cancelled):
            self._result_error(error)

    def _render_result(self, result):
        self._aggregate = result
        ctx, c, fig = result.context, self.chk, self.plot.fig
        fig.clear()
        canvas = resultdata.pad_names(c)
        rows, cols = len(canvas), len(canvas[0])
        self.pad_errors = []
        for i in range(rows):
            for j in range(cols):
                ax = fig.add_subplot(rows, cols, i * cols + j + 1)
                name = canvas[i][j]
                self._drawing_pad = name
                try:
                    if name in result.errors:
                        raise ValueError(result.errors[name])
                    self._pad(ax, name, ctx)
                except Exception as e:
                    self.pad_errors.append(f"{name}: {e!r}")
                    ax.clear()
                    ax.set_axis_off()
                    ax.text(0.5, 0.5, f"{name}: {e}", ha="center", va="center", color="#ec4647", fontsize=8,
                            wrap=True, transform=ax.transAxes)
        self.plot.remember_view()
        self.plot.canvas.draw_idle()
        n_r, n_g = result.reaction_count, result.selected_count
        codes, counts = result.hit_codes, result.hit_counts
        order = np.argsort(-counts)
        self.info.setPlainText(
            f"{ctx['name']}: {n_r:,} events, gated {n_g:,} ({100 * n_g / max(n_r, 1):.2f} %)    "
            f"z {ctx['z'][0]:.0f}..{ctx['z'][1]:.0f} mm, e 0..{ctx['eMax']:g} MeV, thetaCM 0..{ctx['thMax']:g} deg"
            + ("" if c.thetaCMMax_deg else " (auto)") + "\nhit codes: "
            + "   ".join(f"{int(codes[k])}: {counts[k]:,} ({self.hit_meaning.get(int(codes[k]), 'hit' if codes[k] == 1 else '?')})"
                         for k in order[:6]))

    def _context(self, r):
        """Small-file compatibility path; large-file ranges are reduced in the worker."""
        ranges = {}
        for branch in ("z", "thetaCM"):
            if branch == "thetaCM" and self.chk.thetaCMMax_deg:
                continue
            values = self.get(branch)
            bounds = resultdata.extrema(values[self.sel]) if values is not None else None
            if bounds is not None:
                ranges[branch] = bounds
        return resultdata.context(self.cfg, self.chk, r, self.levels, self.reactions, ranges)

    def _missing(self, ax, names):
        ax.set_axis_off()
        ax.text(0.5, 0.5, "not in this file: " + ", ".join(names), ha="center", va="center", color=TEXT2,
                fontsize=8, transform=ax.transAxes)

    def _h2(self, ax, title, xl, yl):
        h = self._aggregate.histograms[self._drawing_pad]["main"]
        if h.counts.any():
            ax.pcolormesh(*h.edges, np.ma.masked_less(h.counts.T, 1), cmap=BLUES, norm=LogNorm())
        ax.set_xlim(h.edges[0][0], h.edges[0][-1])
        ax.set_ylim(h.edges[1][0], h.edges[1][-1])
        ax.set_title(title)
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)

    def _pad(self, ax, name, ctx):
        need = [b for b in PAD_BRANCHES.get(name, []) if b not in ("ExCal_E", "ExCal_XY", "ExCal_EXY")]
        miss = [b for b in need if b not in self.branches]
        if miss and name != "pBeamXY":
            return self._missing(ax, miss)
        hist = self._aggregate.histograms.get(name, {})
        z, eMax, thMax = ctx["z"], ctx["eMax"], ctx["thMax"]
        ro = ctx["recOut"]
        if name == "pEZ":
            names = ", ".join(f"{A.name} @ {A.firstPos:g} mm" for A in ctx["arrays"])
            self._h2(ax, f"e–z [gated] {names}", "z [mm]", "e [MeV]")
            chans = [ch for ch in ctx["channels"] if ch["R"] is not None]
            if self.chk.kinematicLines and chans:
                # the levels' e-z curves, as the EZCurve graphs SimTransfer saves (one per array reached);
                # with every channel drawn, one colour per channel
                for k, ch in enumerate(chans):
                    K = kinematics.Kinematics(self.cfg, ch["R"])
                    color = series_color(k, len(chans)) if ctx["all"] else SERIES[7]
                    label = ch["name"] if ctx["all"] else None
                    for A in ch["arrays"]:
                        for Ex in ch["levels"]:
                            zz, ee = K.ez_curve(Ex, A.perp, n=100)
                            ax.plot(zz, ee, color=color, lw=0.9, label=label)
                            label = None
                if ctx["all"]:
                    ax.legend(fontsize=7, loc="upper right")
                ax.set_xlim(z)
                ax.set_ylim(0, eMax)
        elif name in ("pRecoilXY", "pRecoilXY1", "pRecoilXY2"):
            k = name[len("pRecoilXY"):]
            if k:   # extra recoil plane k (extraRecoil.pos_mm[k-1])
                ex = ctx["recPosExtra"]
                at = f" @ {ex[int(k) - 1]:.0f} mm" if int(k) <= len(ex) else " (no such plane in config)"
            else:
                at = f" @ {ctx['recPos']:.0f} mm"
            self._h2(ax, f"recoil{('-' + k) if k else ''} x–y [gated]{at}", "x [mm]", "y [mm]")
            if not k:
                for rad in (ctx["recIn"], ro):
                    ax.add_patch(matplotlib.patches.Circle((0, 0), rad, fill=False, ec=NEUTRAL, lw=1))
            ax.set_aspect("equal", adjustable="box")
        elif name == "pThetaCM":
            if ctx["all"]:      # one curve per channel, all its levels
                series = [(("ch", ch["index"]), ch["name"]) for ch in ctx["channels"]]
            else:
                series = [(h, f"Ex = {Ex:g} MeV") for h, Ex in enumerate(ctx["levels"])]
            for k, (h, label) in enumerate(series):
                ax.stairs(hist[h].counts, hist[h].edges[0], color=series_color(k, len(series)), lw=1.3,
                          label=label)
            ax.set_xlim(0, thMax)
            ax.set_title("θCM [gated]")
            ax.set_xlabel("θCM [deg]")
            ax.set_ylabel("count")
            if 1 < len(series) <= len(SERIES):
                ax.legend(fontsize=7)
        elif name in ("pExCal", "pQCal"):
            qcal = name == "pQCal"      # Q = Q0(channel) - ExCal: one axis for every channel
            if qcal:
                lo, hi = resultdata.q_range(self.chk, ctx)
                fit_lv = ctx["qLevels"]
            else:
                lo, hi = resultdata.ex_range(self.chk, ctx)
                fit_lv = ctx["levels"] or []
            opts = self.chk.pExCal_option
            do_fit = "fit" in opts
            base = "QCal" if qcal else "ExCal"

            def draw(branch, color, label):
                h = hist[branch]
                if do_fit and fit_lv:
                    fits = h.fits
                    # a legend line per peak list stays readable up to ~8 peaks (all channels can have dozens)
                    label += (fwhm_text(fits) if len(fits) <= 8 else
                              f", {sum(f is not None for f in fits)} of {len(fits)} peaks fitted")
                    for f in fits:
                        if f is not None:
                            xx = np.linspace(f[0] - 3 * f[1], f[0] + 3 * f[1], 120)
                            ax.plot(xx, f[2] * np.exp(-0.5 * ((xx - f[0]) / f[1]) ** 2), color=color, lw=0.9, ls="--")
                ax.stairs(h.counts, h.edges[0], color=color, lw=1.2, label=label)

            draw("ExCal", SERIES[0], f"{base} (nominal, analysis)")
            notes = []
            for k, o in enumerate(("E", "XY", "EXY")):
                if o not in opts:
                    continue
                what, _ = EXCAL_VARIANTS[o]
                if "ExCal_" + o not in self.branches:
                    notes.append(f"ExCal_{o}: not valid")
                    continue
                draw("ExCal_" + o, SERIES[k + 1], f"{base}_{o} ({what})")
            if opts:
                ax.legend(fontsize=9, loc="upper right", title="\n".join(notes) or None,
                          title_fontsize=9)
                ax.set_ylim(top=ax.get_ylim()[1] * 1.6)   # headroom for the legend
            ax.set_xlim(lo, hi)
            ax.set_title("calculated Q value, Q0 − ExCal [gated]" if qcal else "calculated Ex [gated]")
            ax.set_xlabel("Q [MeV]" if qcal else "Ex [MeV]")
            ax.set_ylabel(f"count / {(hi - lo) / 400 * 1000:.1f} keV")
            if qcal:    # each channel's ground state, Q0
                for ch in ctx["channels"]:
                    q0 = ctx["Q0"].get(ch["index"])
                    if q0 is not None and lo < q0 < hi:
                        ax.axvline(q0, color=NEUTRAL, lw=0.8, ls=":")
                        ax.text(q0, 0.97, f" {ch['name']}", transform=ax.get_xaxis_transform(), va="top",
                                rotation=90, fontsize=7, color=TEXT2)
            for label, S in ([] if qcal else separation_energies(ctx["heavy"])):
                if lo < S < hi:
                    ax.axvline(S, color=NEUTRAL, lw=1, ls="--")
                    ax.text(S, 0.95, f" {label}", transform=ax.get_xaxis_transform(), va="top", fontsize=8, color=TEXT2)
        elif name == "pArrayXY":
            self._h2(ax, "array x–y [gated]", "x [mm]", "y [mm]")
            ax.set_aspect("equal", adjustable="box")
        elif name == "pInfo":
            ax.set_axis_off()
            gate = self.chk.gate
            parts = [p.strip() for p in gate.split("&&")] if len(gate) > 30 else [gate]
            text = [ctx["name"], "B field " + ("out of plane" if ctx["B"] > 0 else "into plane") + f" ({ctx['B']:g} T)",
                    "", "gate:"] + ["   " + p + (" &&" if k < len(parts) - 1 else "") for k, p in enumerate(parts)]
            if ctx["all"]:
                per = self._aggregate.channel_counts
                text += ["", "channel: events, gated"] + [
                    f"{ch['index']:2d} {ch['name']}: {per.get(ch['index'], [0, 0])[0]:,}, "
                    f"{per.get(ch['index'], [0, 0])[1]:,}" for ch in ctx["channels"]]
            ax.text(0.02, 0.95, "\n".join(text), va="top", family="monospace",
                    fontsize=9 if len(text) < 14 else 7, transform=ax.transAxes)
        elif name == "pTDiffZ":
            self._h2(ax, "t(array) − t(recoil) vs z [gated]", "z [mm]", "Δt [ns]")
        elif name == "pRecoilRThetaCM":
            self._h2(ax, "recoil r vs θCM [gated]", "θCM [deg]", "recoil r [mm]")
        elif name == "pRecoilRZ":
            self._h2(ax, "recoil r vs z [gated]", "z [mm]", "recoil r [mm]")
        elif name == "pRecoilRTR":
            self._h2(ax, "recoil r vs recoil E [gated]",
                     "recoil E [MeV]", "recoil r [mm]")
        elif name == "pThetaCM_Z":
            self._h2(ax, "θCM vs z [gated]", "z [mm]", "θCM [deg]")
        elif name == "pBeamXY":
            if "beamX" not in self.branches:
                ax.set_axis_off()
                ax.text(0.05, 0.5, "beam on axis, no spot\n(beam x_mm, y_mm, *_sigma_mm = 0)", fontsize=9,
                        color=TEXT2, transform=ax.transAxes)
            else:
                self._h2(ax, "reaction vertex (beam spot) [gated]", "x [mm]", "y [mm]")
                ax.set_aspect("equal", adjustable="box")
        elif name == "pExCalBudget":
            labels = {"ExCal": "nominal (analysis)", "ExCal_E": "true beam E", "ExCal_XY": "true vertex",
                      "ExCal_EXY": "true E + vertex"}
            k = 0
            for b, lab in labels.items():
                if b not in self.branches:
                    continue
                h = hist[b]
                ax.stairs(h.counts, h.edges[0], color=SERIES[k], lw=1.3,
                          label=f"{lab}: σ = {h.sigma * 1000:.0f} keV")
                k += 1
            ax.set_title("Ex resolution budget [gated]")
            ax.set_xlabel("Ex_rec − Ex [MeV]")
            ax.set_ylabel("count")
            ax.legend(fontsize=7)
        elif name == "pHitID":
            # every event of the reaction (not gated: the gate usually asks for hit == 1), log y; the
            # meanings come from the file's hitMeaning (HELIOS::AcceptanceCodeToMsg), -404 from SimTransfer
            codes, counts = self._aggregate.hit_codes, self._aggregate.hit_counts
            meaning = dict(self.hit_meaning)
            meaning.setdefault(HIT_NO_ENERGY, "no kinetic energy (kinematically forbidden)")
            order = sorted(range(len(codes)), key=lambda k: -int(codes[k]))      # 1, 0, -1, ... -404
            xs = np.arange(len(order))
            ax.bar(xs, [counts[k] for k in order], color=SERIES[0], width=0.7)
            ax.set_yscale("log")
            ax.set_xticks(xs, [str(int(codes[k])) for k in order], fontsize=7)
            ax.set_title("hit codes [all events]")
            ax.set_ylabel("count")
            tot = max(int(np.sum(counts)) if len(counts) else 0, 1)
            ax.text(0.98, 0.97, "\n".join(f"{int(codes[k])}: {meaning.get(int(codes[k]), '?')} ({100 * counts[k] / tot:.1f} %)"
                                          for k in order), transform=ax.transAxes, ha="right", va="top", fontsize=6,
                    color=TEXT2)
        else:   # pEmpty
            ax.set_axis_off()


def separation_energies(heavy):
    """[(label, MeV)] Sn, Sp, S2n, Sa of the heavy recoil (nucdata.separation_energies, as ClassIsotope.h)."""
    if not heavy:
        return []
    import nucdata
    S = nucdata.separation_energies(*heavy)
    return [(k, S[k]) for k in ("Sn", "Sp", "S2n", "Sa") if k in S]


# ================================================================= Levels tab
def spread_labels(ys, gap, lo):
    """Label heights near ys (sorted), at least gap apart and not below lo (PtolemyGUI's ExWindow idea)."""
    out = list(ys)
    for _ in range(4 * len(out) + 10):
        moved = False
        for k in range(1, len(out)):
            d = out[k] - out[k - 1]
            if d < gap - 1e-12:
                out[k - 1] -= (gap - d) / 2
                out[k] += (gap - d) / 2
                moved = True
        if out and out[0] < lo:
            shift = lo - out[0]
            out = [y + shift for y in out]
        if not moved:
            break
    return out


class LevelsTab(QtWidgets.QWidget):
    """IAEA level schemes, like PtolemyGUI's Ex window: one column per nucleus (any number side by side),
    one line per level, "Ex, Jπ" labels spread so they do not overlap, Sn / Sp / Sα of that nucleus, and
    its name in big type underneath. Settings on the left, the plot on the right."""
    S_COLORS = {"Sn": SERIES[1], "Sp": SERIES[0], "Sa": SERIES[6]}

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setup = None                    # SetupTab, set by MainWindow (where the IAEA cache is)
        self.iaea = {}                       # (A, Z) -> [nucdata.Level] (all of them), or [] after an error
        self.errors = {}                     # (A, Z) -> message
        self.sources = {}                    # (A, Z) -> "cache" / "fetched"
        self._worker = None
        self._last_draw = 0.0
        self.auto = True                     # the list follows the config's heavy recoils until you edit it

        self.lst = QtWidgets.QListWidget()
        self.lst.setToolTip("the nuclei drawn, left to right; drag to reorder")
        self.lst.setDragDropMode(QtWidgets.QAbstractItemView.DragDropMode.InternalMove)
        self.lst.model().rowsMoved.connect(lambda *_: self._edited())
        self.ed_nuc = QtWidgets.QLineEdit()
        self.ed_nuc.setPlaceholderText("e.g. 33Si")
        self.ed_nuc.returnPressed.connect(self.add)
        b_add = QtWidgets.QPushButton("Add")
        b_add.clicked.connect(self.add)
        b_del = QtWidgets.QPushButton("Remove")
        b_del.clicked.connect(self.remove)
        b_cfg = QtWidgets.QPushButton("Heavy recoils of config.jsonc")
        b_cfg.setToolTip("the list = the heavy recoil of every enabled reaction, with every beam")
        b_cfg.clicked.connect(self.from_config)
        self.sp_max = QtWidgets.QDoubleSpinBox(minimum=0.5, maximum=40, value=6.0, singleStep=0.5, suffix=" MeV")
        self.cmb_flt = QtWidgets.QComboBox()
        self.cmb_flt.addItems(["all", "known", "+all", "-all", "+", "-"])
        self.cmb_flt.setToolTip("all; known (firm Jπ); +all / -all (that parity, also tentative); + / - (firm Jπ, that parity)")
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        self.status.setAlignment(Qt.AlignmentFlag.AlignTop)
        self.status.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)

        add_row = QtWidgets.QHBoxLayout()
        add_row.addWidget(self.ed_nuc, 1)
        add_row.addWidget(b_add)
        g_nuc = QtWidgets.QGroupBox("Nuclei")
        gl = QtWidgets.QVBoxLayout(g_nuc)
        gl.addLayout(add_row)
        gl.addWidget(self.lst, 1)
        r2 = QtWidgets.QHBoxLayout()
        r2.addWidget(b_del)
        r2.addWidget(b_cfg)
        gl.addLayout(r2)
        g_set = QtWidgets.QGroupBox("IAEA levels")
        form = QtWidgets.QFormLayout(g_set)
        form.addRow("Ex ≤", self.sp_max)
        form.addRow("filter", self.cmb_flt)
        note = QtWidgets.QLabel("From the cache (iaea/ next to the config) first; the network only for a nucleus "
                                "not cached yet.")
        note.setWordWrap(True)
        note.setStyleSheet(f"color: {TEXT2}")
        form.addRow(note)
        left = QtWidgets.QWidget()
        ll = QtWidgets.QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        ll.addWidget(g_nuc, 2)
        ll.addWidget(g_set)
        ll.addWidget(self.status, 1)
        self.plot = PlotPanel(figsize=(8, 7))
        split = QtWidgets.QSplitter()
        split.addWidget(left)
        split.addWidget(self.plot)
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        split.setSizes([300, 1100])
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(split)

        self.timer = QtCore.QTimer(self, singleShot=True, interval=250)
        self.timer.timeout.connect(self.redraw)
        for sig in (self.sp_max.valueChanged, self.cmb_flt.currentIndexChanged):
            sig.connect(lambda *_: self.timer.start())
        self.plot.canvas.mpl_connect("resize_event", lambda ev: self.timer.start())
        self.dirty = True
        self.cfg = None

    # ---- the list of nuclei
    def nuclei(self):
        """[(A, Z)] in list order."""
        return [tuple(self.lst.item(i).data(Qt.ItemDataRole.UserRole)) for i in range(self.lst.count())]

    def _put(self, az):
        import nucdata
        if az in self.errors:                    # failed before (e.g. offline): try again
            self.errors.pop(az)
            self.iaea.pop(az, None)
        if az in self.nuclei():
            return False
        it = QtWidgets.QListWidgetItem(nucdata.MassTable().name(*az))
        it.setData(Qt.ItemDataRole.UserRole, list(az))
        self.lst.addItem(it)
        return True

    def add(self):
        import nucdata
        mt = nucdata.MassTable()
        name = self.ed_nuc.text().strip()
        az = mt.lookup(name) if name else None
        if not az or not mt.has(*az):
            self.status.setText(f'<span style="color:#ec4647">{_html(name or "(empty)")}: not in the mass table</span>')
            return
        self._put(tuple(az))
        self.ed_nuc.clear()
        self._edited()

    def remove(self):
        for it in self.lst.selectedItems():
            self.lst.takeItem(self.lst.row(it))
        self._edited()

    def _edited(self):
        self.auto = False
        self.dirty = True
        self.timer.start()

    def from_config(self):
        self.auto = True
        self.lst.clear()
        for R in (self.cfg.channels if self.cfg else []):          # every beam's heavy recoils
            if R.enabled:
                self._put((R.heavyA, R.heavyZ))
        mx = max([lv[0] for R in (self.cfg.reactions if self.cfg else []) if R.enabled for lv in R.levels] + [0.0])
        if mx + 1 > self.sp_max.value():
            self.sp_max.setValue(min(40.0, float(np.ceil(mx + 1))))
        self.dirty = True
        self.timer.start()

    def set_config(self, cfg):
        if cfg is None:
            return
        self.cfg = cfg
        if self.auto:
            self.from_config()

    def showEvent(self, ev):
        super().showEvent(ev)
        if self.dirty:
            self.timer.start()

    # ---- IAEA, one nucleus at a time in a thread
    def _load_next(self):
        if self._worker is not None or getattr(self.window(), "_closing", False):
            return
        todo = [az for az in self.nuclei() if az not in self.iaea]
        if not todo:
            return
        az = todo[0]
        import nucdata
        src = str(self.setup.path) if (self.setup and self.setup.path) else None

        def job():
            info = {}
            lv = nucdata.iaea_levels(az[0], az[1], nucdata.MassTable(), cache=nucdata.cache_dir(src), info=info)
            return lv, info

        self._worker = Worker(job, self)
        self._worker.finished_with.connect(lambda res, err: self._loaded(az, res, err))
        self._worker.start()

    def _loaded(self, az, res, err):
        self._worker = None
        if err is not None:
            self.iaea[az] = []
            self.errors[az] = str(err)
        else:
            self.iaea[az] = res[0]
            self.sources[az] = "fetched from IAEA" if res[1].get("fetched") else "cache"
        # more to load and drawn less than 0.5 s ago (cache hits come back at once): load on, draw at the end
        if any(n not in self.iaea for n in self.nuclei()) and time.monotonic() - self._last_draw < 0.5:
            self._load_next()
            return
        self.redraw()

    # ---- drawing
    def redraw(self):
        if not self.isVisible():                 # nothing is loaded or drawn until the tab is shown
            self.dirty = True
            return
        self.dirty = False
        self._last_draw = time.monotonic()
        import nucdata
        mt = nucdata.MassTable()
        fig = self.plot.fig
        fig.clear()
        ax = fig.add_subplot()
        nuc = self.nuclei()
        if not nuc:
            ax.text(0.5, 0.5, "add a nucleus on the left (e.g. 33Si)", ha="center", va="center", color=TEXT2,
                    transform=ax.transAxes)
            ax.set_axis_off()
            self.plot.canvas.draw_idle()
            self.status.setText("")
            return
        self._load_next()
        mx = self.sp_max.value()
        lo, hi = -0.13 * mx, mx * 1.03                   # room for the big name underneath
        ax.set_ylim(lo, hi)
        SW, W, G = 0.55, 1.0, 1.15                       # S labels | level lines | Ex, Jπ labels
        pitch = SW + W + G
        ax.set_xlim(-0.05, len(nuc) * pitch)
        fig.canvas.draw()                                 # the axes size, for the label spacing
        hpx = max(ax.get_window_extent().height, 50)
        fs = 9 if len(nuc) <= 3 else 8
        gap = (fs * 1.35) / hpx * (hi - lo)
        lines = []
        for c, az in enumerate(nuc):
            x0 = c * pitch + SW
            A, Z = az
            name = mt.name(A, Z)
            sym = re.sub(r"^\d+", "", name)
            ax.text(x0 + W / 2, lo + 0.035 * (hi - lo), f"$^{{{A}}}${sym}", ha="center", va="bottom",
                    fontsize=2.5 * 10, color="#222222")
            S = nucdata.separation_energies(A, Z, mt)
            for k, color in self.S_COLORS.items():
                if k in S and 0 <= S[k] <= hi:
                    ax.plot([x0 - SW + 0.05, x0 + W], [S[k], S[k]], color=color, lw=1.0, ls="--")
                    ax.text(x0 - SW + 0.05, S[k], f"{k.replace('Sa', 'Sα')} {S[k]:.3f}", color=color,
                            fontsize=fs - 1, va="bottom")
            if az not in self.iaea:
                ax.text(x0 + W / 2, mx / 2, "loading…", ha="center", color=TEXT2)
                lines.append(f"<b>{name}</b>: loading IAEA levels…")
                continue
            if az in self.errors:
                ax.text(x0 + W / 2, mx / 2, "no IAEA levels", ha="center", color="#ec4647")
                lines.append(f'<b>{name}</b>: <span style="color:#ec4647">{_html(self.errors[az])}</span>')
                continue
            lv = sorted((L.Ex, L.jp or "") for L in nucdata.filter_levels(self.iaea[az], self.cmb_flt.currentText(), mx))
            ys = spread_labels([e for e, _ in lv], gap, 0.0 - gap / 2)
            for (e, jp), y in zip(lv, ys):
                ax.plot([x0, x0 + W], [e, e], color="#222222", lw=1.2, solid_capstyle="butt")
                ax.plot([x0 + W, x0 + W + 0.08, x0 + W + 0.16], [e, y, y], color=NEUTRAL, lw=0.7)
                ax.text(x0 + W + 0.18, y, f"{e:.3f}" + (f", {jp}" if jp else ""), va="center", fontsize=fs, color="#222222")
            bea = mt.bea.get(az)                          # keV per nucleon (mass table)
            be = (f"BE = {bea * az[0] / 1000:.3f} MeV ({bea / 1000:.4f} MeV/A)" if bea is not None else "BE = ?")
            lines.append(f"<b>{name}</b>: Z = {az[1]}, {be}; {len(lv)} of {len(self.iaea[az])} level(s) "
                         f"({self.sources.get(az, '')}); "
                         + ", ".join(f"{k.replace('Sa', 'Sα')} = {v:.3f}" for k, v in S.items()) + " MeV")
        ax.set_ylabel("Ex [MeV]")
        ax.set_xticks([])
        ax.grid(False)
        for sp in ("top", "right", "bottom"):
            ax.spines[sp].set_visible(False)
        ax.spines["left"].set_bounds(0, hi)
        ax.set_yticks([t for t in ax.get_yticks() if 0 <= t <= hi])
        self.status.setText("<br>".join(lines))
        self.plot.remember_view()
        self.plot.canvas.draw_idle()


# ================================================================= main window
class BeamYieldTab(QtWidgets.QWidget):
    """Beam current converter (enA / pnA / pps) and yield / beam-time estimate (as the former WebSimHelper miscCal page)."""
    PPS_PER_PNA = 6.24150907e9                    # particles per second in 1 pnA
    NA = 6.02214076e23
    U_MEV = 931.49410242                          # atomic mass unit [MeV]
    ME_MEV = 0.51099895

    def __init__(self, parent=None):
        super().__init__(parent)
        self.cfg = None

        def num(value, tip, lo=0.0, hi=1e30):
            e = QtWidgets.QLineEdit(f"{value:g}")
            e.setToolTip(tip)
            v = QtGui.QDoubleValidator(lo, hi, 12, e)
            v.setNotation(QtGui.QDoubleValidator.Notation.ScientificNotation)
            e.setValidator(v)
            e.setMaximumWidth(140)
            return e

        # ---- beam current
        self.ed_q = num(10, "charge state of the beam ions", 1, 200)
        self.ed_att = num(1, "attenuation factor (pps after the attenuator = pps / attenuation)", 1e-12)
        self.ed_enA = num(10, "electrical current [enA]; Enter converts")
        self.ed_pnA = num(1, "particle current [pnA] = enA / charge state; Enter converts")
        self.ed_pps = num(6.2415e9, "particles per second = pnA x 6.2415e9; Enter converts")
        self.lbl_att = QtWidgets.QLabel()
        self.ed_enA.editingFinished.connect(lambda: self.convert("enA"))
        self.ed_pnA.editingFinished.connect(lambda: self.convert("pnA"))
        self.ed_pps.editingFinished.connect(lambda: self.convert("pps"))
        self.ed_q.editingFinished.connect(lambda: self.convert("enA"))
        self.ed_att.editingFinished.connect(lambda: self.convert("enA"))
        gb = QtWidgets.QGroupBox("Beam current")
        f = QtWidgets.QFormLayout(gb)
        f.addRow("charge state", self.ed_q)
        f.addRow("attenuation", self.ed_att)
        f.addRow("enA", self.ed_enA)
        f.addRow("pnA", self.ed_pnA)
        f.addRow("pps", self.ed_pps)
        f.addRow("pps after attenuation", self.lbl_att)

        # ---- yield
        self.ed_xs = num(10, "integrated cross-section of the state [mb] (e.g. the DWBA tab's total xsec)")
        self.ed_bpps = num(1e5, "beam intensity on target [pps]")
        b_pps = QtWidgets.QPushButton("← from beam current")
        b_pps.setToolTip("the attenuated pps of the beam current box")
        b_pps.clicked.connect(self._pps_from_beam)
        self.ed_thk = num(100, "target thickness [µg/cm²]")
        self.ed_mol = num(16.0, "molar mass of the target material [g/mol] (CD2: 16.03)")
        self.ed_nper = num(2, "target nuclei per molecule (CD2 for (d,p): 2)")
        self.ed_sf = num(1, "spectroscopic factor (scales the DWBA cross-section)")
        self.ed_eff = num(100, "detection efficiency [%]: the fraction of the reaction's events that hit the array "
                               "(Sim Result: pHitID, code 1)", 0, 100)
        self.ed_cnt = num(100, "counts wanted in the peak")
        b_cfg = QtWidgets.QPushButton("Target from config")
        b_cfg.setToolTip("thickness = density x thickness_cm, molar mass of the compound, and the number of target\n"
                         "isotopes in it, from config.jsonc (Setup tab)")
        b_cfg.clicked.connect(self.from_config)
        self.lbl_n = QtWidgets.QLabel()
        self.lbl_y = QtWidgets.QLabel()
        self.lbl_err = QtWidgets.QLabel()
        self.lbl_t = QtWidgets.QLabel()
        for e in (self.ed_xs, self.ed_bpps, self.ed_thk, self.ed_mol, self.ed_nper, self.ed_sf, self.ed_eff, self.ed_cnt):
            e.editingFinished.connect(self.compute_yield)
        gy = QtWidgets.QGroupBox("Yield and beam time")
        g = QtWidgets.QFormLayout(gy)
        g.addRow("cross-section [mb]", self.ed_xs)
        h = QtWidgets.QHBoxLayout()
        h.addWidget(self.ed_bpps)
        h.addWidget(b_pps)
        h.addStretch(1)
        g.addRow("beam [pps]", h)
        h2 = QtWidgets.QHBoxLayout()
        h2.addWidget(self.ed_thk)
        h2.addWidget(b_cfg)
        h2.addStretch(1)
        g.addRow("target thickness [µg/cm²]", h2)
        g.addRow("molar mass [g/mol]", self.ed_mol)
        g.addRow("target nuclei / molecule", self.ed_nper)
        g.addRow("target nuclei [1/cm²]", self.lbl_n)
        g.addRow("yield [1/s]", self.lbl_y)
        g.addRow("spectroscopic factor", self.ed_sf)
        g.addRow("detection efficiency [%]", self.ed_eff)
        g.addRow("counts wanted", self.ed_cnt)
        g.addRow("statistical error [%]", self.lbl_err)
        g.addRow("beam time", self.lbl_t)

        lay = QtWidgets.QHBoxLayout(self)
        col = QtWidgets.QVBoxLayout()
        col.addWidget(gb)
        col.addStretch(1)
        lay.addLayout(col)
        col2 = QtWidgets.QVBoxLayout()
        col2.addWidget(gy)
        col2.addStretch(1)
        lay.addLayout(col2)
        lay.addStretch(1)
        self.convert("enA")
        self.compute_yield()

    @staticmethod
    def _v(e, default=0.0):
        try:
            return float(e.text())
        except ValueError:
            return default

    def convert(self, src):
        q = max(self._v(self.ed_q, 1), 1e-12)
        if src == "enA":
            pnA = self._v(self.ed_enA) / q
        elif src == "pnA":
            pnA = self._v(self.ed_pnA)
        else:
            pnA = self._v(self.ed_pps) / self.PPS_PER_PNA
        pps = pnA * self.PPS_PER_PNA
        if src != "enA":
            self.ed_enA.setText(f"{pnA * q:.6g}")
        if src != "pnA":
            self.ed_pnA.setText(f"{pnA:.6g}")
        if src != "pps":
            self.ed_pps.setText(f"{pps:.4e}")
        self.att_pps = pps / max(self._v(self.ed_att, 1), 1e-12)
        self.lbl_att.setText(f"<b>{self.att_pps:.3e}</b>")

    def _pps_from_beam(self):
        self.ed_bpps.setText(f"{self.att_pps:.4e}")
        self.compute_yield()

    def yield_values(self):
        """(target nuclei / cm2, yield / s, statistical error %, beam time s) from the boxes."""
        n_t = self._v(self.ed_thk) * 1e-6 * self.NA * self._v(self.ed_nper) / max(self._v(self.ed_mol), 1e-12)
        y = self._v(self.ed_xs) * 1e-27 * self._v(self.ed_bpps) * n_t
        cnt = self._v(self.ed_cnt)
        err = 100 / math.sqrt(cnt) if cnt > 0 else float("nan")
        rate = y * self._v(self.ed_sf) * self._v(self.ed_eff) / 100
        t = cnt / rate if rate > 0 else float("inf")
        return n_t, y, err, t

    def compute_yield(self):
        n_t, y, err, t = self.yield_values()
        self.lbl_n.setText(f"{n_t:.3e}")
        self.lbl_y.setText(f"{y:.4g}  ({y * 3600:.4g} / h, {y * 86400:.4g} / day)")
        self.lbl_err.setText(f"{err:.3g}")
        if not math.isfinite(t):
            self.lbl_t.setText('<b style="color:#ec4647">no yield</b>')
        else:
            self.lbl_t.setText(f"<b>{t / 86400:.4g} days</b>  ({t / 3600:.4g} h)")

    def set_config(self, cfg):
        self.cfg = cfg

    def from_config(self):
        """Target thickness, molar mass and target nuclei per molecule from the config."""
        c = self.cfg
        if c is None:
            QtWidgets.QMessageBox.warning(self, "Beam & yield", "config.jsonc (Setup tab) has errors")
            return
        import nucdata
        mt = nucdata.MassTable()
        mol = 0.0
        for name, A, Z, n in c.material:
            m = mt.mass(A, Z)
            mol += n * ((m + Z * self.ME_MEV) / self.U_MEV if m is not None else A)   # atomic mass [u]
        n_t = sum(n for name, A, Z, n in c.material if (A, Z) == (c.targetA, c.targetZ))
        self.ed_thk.setText(f"{c.density_gcm3 * c.thickness_cm * 1e6:.4g}")
        self.ed_mol.setText(f"{mol:.4f}")
        self.ed_nper.setText(f"{n_t:g}")
        self.compute_yield()


ELUM_CRITERIA = """
<h3>Criteria currently applied</h3>
<ul>
<li><b>Transfer-particle protection:</b> Elum must intercept none of the sampled covered light particles
or heavy recoils before their detectors. Even a tiny intercepted fraction rejects a position.
This protects the transfer measurement; rejection does not mean elastic particles cannot reach Elum.
This obstruction check is separate from the elastic maxLoops gate.</li>
<li><b>Elastic acceptance:</b> a position must have nonzero accepted Rutherford cross section for the
configured target isotope below the displayed θCM gate. Only hits within maxLoops are counted.
Adjust <b>maxLoops</b> in the Elum controls, then find positions again. Sub-one-turn hits are included;
there is no one-turn minimum. Config refresh or detector-type changes reset this control to the
configured value for matching types, otherwise 3. This is a what-if setting, not a config-file edit;
Send to Elastic carries it to that tab.</li>
<li><b>Bore and blocker:</b> elastic particles reaching the bore wall before Elum are rejected, even if
an orbit would later return inside the bore. Disk/S1 blocker interception is also checked.</li>
<li><b>Placement:</b> the detector and its blocker must fit in the usable magnet length. Disk/S1 checks
also reject overlap with the downstream array, proximity to the recoil detector, and a blocker behind
the target. Stub z is its upstream edge; its full length is considered.</li>
</ul>
<h3>Reading the display</h3>
<p>Separate θCM bands are listed separately. The table uses the selected optimized field and beam
energy, and the configured target isotope. Selecting a position draws representative d and ¹²C
trajectories when those isotopes are in the target material, at the minimum and maximum sampled
accepted turn counts below the θCM gate. Legends show actual fractional turns; dotted paths are minima
and dash-dot paths are maxima. These are examples, not the full trajectory envelope. Magnet shading spans the usable z length and
r = 0 to the bore radius; the dashed upper edge is the bore wall. The vertical scale follows the
transfer trajectories and, when Elum is selected, its elastic trajectories, with enough extent to
keep the recoil detector and selected Elum visible. The bore wall does not set the scale and may
be outside the view.</p>
<h3>Limitations and additional experimental considerations</h3>
<ul>
<li><b>Other detectors:</b> elastic acceptance and overlays do not account for interception by the
arrays or recoil detector before Elum. Transfer protection does not perform this reverse check.</li>
<li><b>Sampling and tolerances:</b> zero interception is based on sampled θCM and azimuth values.
Narrow features can be missed. Recheck candidate positions with finer sampling and position variations;
prefer positions well inside an allowed interval.</li>
<li><b>Measured signal:</b> the table shows incident energy, not deposited energy. Silicon thickness,
incidence angle, punch-through, dead layers, and electronics thresholds affect detection and are not
position-selection criteria.</li>
<li><b>Beam and target:</b> acceptance uses an on-axis nominal beam. Beam size, divergence, target
energy loss, thickness, and straggling can shift or broaden the actual acceptance.</li>
<li><b>Composition and rates:</b> the table evaluates the configured target isotope, not all compound
constituents together; overlays currently support only d and ¹²C. Backgrounds, beam intensity, target
areal density, detector rate limits, and departures from Rutherford scattering need separate assessment.</li>
<li><b>Mechanical clearance:</b> active geometry checks do not represent the complete detector assembly.
Mounts, frames, cables, beam clearance, and installation tolerances need separate checks.</li>
</ul>
"""


OPTIMIZE_EXPLAIN = """
<p>The search controls have two tabs: <b>Array + RDT</b> for the setup search, reaction levels,
selected geometry and recoil telescope, and <b>ELUM</b> for Elum positions, maxLoops and Criteria.
Select an optimized setup first; both tabs share it and the plots on the right.
Switching tabs preserves settings and results.</p>
<h3>What is optimized</h3>
<p>The field |B|, the beam energy (unless fixed), the position of each array (its edge nearest the target) and the
position of the recoil detector. The field sign, the detectors themselves and the target stay as in config.jsonc.</p>

<h3>When a θCM counts</h3>
<p>For each picked level of each enabled reaction, θCM is stepped (0.5° in the search, 0.05° for the selected setup).
No Monte Carlo: the nominal beam on the axis, the reaction at the target centre. A θCM is <b>covered</b> when both</p>
<ul>
<li>the <b>light particle</b> hits a detector of its array on its first turn. The detectors are flat, so the hit is
the z interval between reaching the detector's edge and its centre line (distance from the axis); it counts if
that interval meets a detector's z span;</li>
<li>the <b>heavy recoil</b> hits the recoil detector: its distance from the axis there, 2ρ|sin(πz/z0)|, is between
innerR and outerR. It is largest (2ρ) at z0/2, so small θCM (small ρ) need the detector near z0/2 and a small
inner radius;</li>
<li>with the recoil detector <b>after</b> the downstream array, the heavy must also stay closer to the axis than that
array's detectors all along it (otherwise it would hit the array).</li>
</ul>

<h3>The score</h3>
<p>Score of a level = Σ w(θCM)·ΔθCM over the covered θCM, in weighted degrees. The weight (the combo):</p>
<ul>
<li><b>exponential</b> exp(−θCM/{exp:g}°): 1 at 0°, 0.37 at {exp:g}°, 0.05 at 90°; strongly favours forward θCM;</li>
<li><b>forward</b> (1 + cos θCM)/2: 1 at 0°, 0.5 at 90°, 0 at 180°;</li>
<li><b>flat</b>: 1, the covered span in degrees.</li>
</ul>
<p>Score of an array = the mean over the reactions reaching it of the mean over their picked levels (each reaction
counts the same, however many levels are picked). Cross sections are not used.</p>

<h3>Layout rules</h3>
<ul>
<li>upstream array – target – recoil detector, and the downstream array either before or after the recoil
detector (both are searched);</li>
<li>every detector at least <i>min gap</i> from the target and the recoil detector not inside the downstream array;</li>
<li>everything from the far end of the upstream array to the farthest detector within the <i>usable length</i>
(centred on the magnet).</li>
</ul>

<h3>The search</h3>
<ol>
<li><b>Global search</b>: every (B, E) of the grid; for each, every array position and recoil position in
<i>position step</i> mm. The best setups of each (B, E) are kept.</li>
<li><b>Two arrays</b> ("both"): the two scores are traded off. The front holds the setups that no other beats
in both scores; the upper-left plot shows it and you click the one you want (the largest sum is selected first).
<br><b>One array</b> (or "only upstream" / "only downstream", the other array ignored as if disabled):
the best score of each (B, E) is plotted against the field; the best one is selected, any dot can be clicked.</li>
<li><b>Refinement</b> of the selected setup: a coordinate search in finer and finer steps (B, E and positions,
within the search ranges), a move taken when the score improves (two arrays: neither score drops and the sum
grows). A clicked dot of the one-array plot keeps its B and E; only the positions are refined.</li>
</ol>

<h3>After a setup is selected</h3>
<ul>
<li><b>ΔE–E</b>: of the ΔE and E thicknesses listed, the heavy recoils must punch through ΔE, and ΔE ≈ E is
preferred;</li>
<li><b>Elum</b>: positions (z, in the z step; the stub at its fixed distance from the axis) where the elum stops
none of the covered light particles and heavy recoils before their detectors and does not collide with a
detector; the beam's elastic scattering on the target is listed for each, with a fixed θCM &lt; 40°
acceptance gate. Click <b>Criteria</b> in the Elum section for the current <b>maxLoops</b> turn limit,
bore radius, acceptance rules, and model limitations.
Elastic hits after the turn limit or after their first bore-wall collision are excluded, even if the orbit
would later return inside the bore. The shaded magnet region spans the usable z length and r = 0 to the
configured bore radius; its dashed upper edge marks the wall.
Only hits below the angle gate contribute to the angle/energy ranges and integrated cross section;
positions with no gated acceptance are omitted. Separate accepted θCM bands are listed separately (angles
in the gaps do not hit). For a stub, z is its upstream edge, not a single hit plane; the acceptance uses
its full length. The layout draws the disk from the axis to its radius and S1 from its inner to outer
radius, rather than a full-height position marker. Selecting an Elum row also overlays elastic d and ¹²C
trajectories when those isotopes are in the target material. Both minimum- and maximum-turn sampled hits
below θCM 40° are shown, ending at actual Elum hits (dots), labeled with angles and fractional turns.
The maxLoops control adjusts the upper turn gate; sub-one-turn hits are allowed. A channel with no
accepted hit is indicated in the legend. These elastic paths, like the acceptance scan, do not include
interception by the arrays or recoil detector. The numbers use the selected optimized field and beam energy. Changing detector type or
stub distance or maxLoops clears the old results; rerun the position scan. Send to Elastic copies the geometry and
selects the target-isotope channel; write the optimized setup first to compare at the same field and energy.
Blocking checks still protect all covered particles: even a tiny intercepted fraction rejects a position.
This is Elum blocking transfer particles on their way to the arrays or recoil detector, not those detectors
blocking elastic deuterons or ¹²C on their way to Elum. An excluded position can therefore still have
elastic acceptance below 40°.</li>
</ul>
<p>Nothing is written until <i>Write to config.jsonc</i>; <i>Show in Kinematics tab</i> only changes that tab's
working copy. Each covered level's θCM for the r-z plot is set to its minimum covered angle in the
bottom coverage plot. Uncovered or unselected levels keep their current r-z angles.</p>
"""

ELUM_DEFAULTS = {   # per-type geometry of the what-if elum when its type differs from the config's (= ClassConfig.h defaults)
    "disk": dict(radius=math.sqrt(400 / math.pi), blockerInnerR=0.0, blockerOuterR=15.0, blockerGap=10.0, thickness=500.0),
    "S1": dict(innerR=24.0, outerR=48.0, rings=16, sectors=16, blockerInnerR=15.0, blockerOuterR=60.0, blockerGap=10.0,
               thickness=530.0),
    "stub": dict(perpDist=100.0, phi=0.0, length=50.0, width=10.0, thickness=80.0, pos=10.0),
}


def target_nuclei(cfg, per_molecule):
    """Nuclei per cm2 of one target isotope that appears per_molecule times in the target material of cfg."""
    import nucdata
    mt = nucdata.MassTable()
    mol = 0.0
    for name, A, Z, n in cfg.material:
        m = mt.mass(A, Z)
        mol += n * ((m + Z * BeamYieldTab.ME_MEV) / BeamYieldTab.U_MEV if m is not None else A)   # atomic mass [u]
    return cfg.density_gcm3 * cfg.thickness_cm * BeamYieldTab.NA * per_molecule / mol if mol > 0 else float("nan")


class ElasticTab(QtWidgets.QWidget):
    """Elastic scattering A(a,a)A of the beam on the target nuclei, seen by the elum (greatPlan.md S8): the
    kinematics (E_a vs theta_a with an inset upper thetaCM axis, E_A vs theta_A, theta_A vs theta_a),
    the thetaCM range that reaches a what-if elum
    (type, position, blocker gap, distance, Si thickness; starts from the config, "Write to config.jsonc"
    puts it back), the energy deposited in it, the Rutherford cross-section it sees, the luminosity from it,
    and a table of the same for a list of elum positions (click a row to move the elum there). No Monte Carlo:
    nominal beam on axis (elum.scan / elum.seen); arrays and the recoil detector are not included.
    SimTransfer does not simulate the elum."""

    Z_LIST = "50, 100, 150, 200, 250, 300, 400, 500, 700, 1000"
    TABLE_COLS = ["z [mm]", "θCM [deg]", "integrated σ [mb]", "E_a [MeV]", "turns", "rate [1/s]"]

    def __init__(self, parent=None):
        super().__init__(parent)
        self.cfg = None
        self.setup = None
        self.channels = []
        self.result = None
        self._cur_type, self._by_type = "disk", {}     # type -> {"pos": mm, "thk": um} last set for it
        self._si = {}                                   # (A, Z) -> elum.RangeTable in Si (pycatima), or None
        self._scan_cache = None               # (cfg, {key: (channel, compute() result)}): see _cached_scan
        self.dirty = True                     # computed when shown (the scans take a moment)
        self.timer = QtCore.QTimer(self, singleShot=True, interval=150)
        self.timer.timeout.connect(self.redraw)

        self.cmb = QtWidgets.QComboBox()
        self.cmb.setToolTip("the elastic channel: the beam on one nucleus of the target material")
        self.cmb.currentIndexChanged.connect(self._later)
        self.note = QtWidgets.QLabel()
        self.note.setWordWrap(True)

        # ---- what-if elum
        def dspin(lo, hi, step, dec, suffix, tip):
            w = QtWidgets.QDoubleSpinBox()
            w.setRange(lo, hi)
            w.setSingleStep(step)
            w.setDecimals(dec)
            w.setSuffix(suffix)
            w.setToolTip(tip)
            w.setKeyboardTracking(False)
            w.valueChanged.connect(self._later)
            return w
        self.cmb_type = QtWidgets.QComboBox()
        self.cmb_type.addItems(["disk", "S1", "stub"])
        self.cmb_type.currentIndexChanged.connect(self._type_changed)
        self.sp_pos = dspin(0.1, 5000, 10, 1, " mm", "disk / S1: z of the detector; stub: z of its upstream end")
        self.sp_gap = dspin(0, 1000, 1, 1, " mm", "blocker in front of the detector, at z = pos - gap")
        self.sp_perp = dspin(1, 2000, 5, 1, " mm", "stub: distance from the axis")
        self.sp_phi = dspin(-180, 180, 5, 1, " deg", "stub: azimuth")
        self.sp_loops = QtWidgets.QSpinBox()
        self.sp_loops.setRange(1, 1000)
        self.sp_loops.setToolTip("a hit after more turns than this is not counted (as the arrays)")
        self.sp_loops.valueChanged.connect(self._later)
        self.sp_thk = dspin(1, 5000, 10, 0, " µm", "Si thickness: the energy deposited (\"deposited energy\")")
        self.chk_dep = QtWidgets.QCheckBox("deposited energy")
        self.chk_dep.setChecked(True)
        self.chk_dep.setToolTip("upper-left plot: also the energy the light particle deposits in the Si (all of it "
                                "when it stops; less when it punches through). Stopping powers: pycatima")
        self.chk_dep.toggled.connect(self._later)
        b_reset = QtWidgets.QPushButton("Reset to config")
        b_reset.setToolTip("the elum of config.jsonc (Setup tab)")
        b_reset.clicked.connect(self.reset_geometry)
        self.b_write = QtWidgets.QPushButton("Write to config.jsonc")
        self.b_write.setToolTip("this elum into config.jsonc (enabled; saved; Ctrl+Z in Setup, then Save, undoes)")
        self.b_write.clicked.connect(self.write_config)
        ge = QtWidgets.QGroupBox("elum (what-if until written to the config)")
        fe = QtWidgets.QFormLayout(ge)
        fe.addRow("type", self.cmb_type)
        fe.addRow("pos", self.sp_pos)
        self.row_gap = ("blocker gap", self.sp_gap)
        fe.addRow(*self.row_gap)
        fe.addRow("distance", self.sp_perp)
        fe.addRow("φ", self.sp_phi)
        fe.addRow("max turns", self.sp_loops)
        hthk = QtWidgets.QHBoxLayout()
        hthk.addWidget(self.sp_thk)
        hthk.addWidget(self.chk_dep)
        fe.addRow("thickness", hthk)
        hb = QtWidgets.QHBoxLayout()
        hb.addWidget(b_reset)
        hb.addWidget(self.b_write)
        fe.addRow(hb)
        self.form_elum = fe

        # ---- luminosity
        def num(value, tip):
            e = QtWidgets.QLineEdit(f"{value:g}")
            e.setToolTip(tip)
            v = QtGui.QDoubleValidator(0, 1e30, 12, e)
            v.setNotation(QtGui.QDoubleValidator.Notation.ScientificNotation)
            e.setValidator(v)
            e.editingFinished.connect(self._lumi)
            e.setMaximumWidth(120)
            return e
        self.ed_pps = num(1e5, "beam intensity on target [pps], all beams together; a channel uses its beam's share, fraction / sum of fractions (Beam & Yield tab converts from enA / pnA)")
        self.ed_meas = num(0, "elum count rate measured [1/s]: gives the beam intensity and the luminosity")
        self.lbl_nt, self.lbl_sig, self.lbl_L, self.lbl_rate, self.lbl_inf = (QtWidgets.QLabel() for _ in range(5))
        gl = QtWidgets.QGroupBox("Luminosity")
        fl = QtWidgets.QFormLayout(gl)
        fl.addRow("target nuclei [1/cm²]", self.lbl_nt)
        fl.addRow("integrated σ [mb]", self.lbl_sig)
        fl.addRow("beam [pps]", self.ed_pps)
        fl.addRow("luminosity [1/(cm² s)]", self.lbl_L)
        fl.addRow("elum rate [1/s]", self.lbl_rate)
        fl.addRow("measured elum rate [1/s]", self.ed_meas)
        fl.addRow("→ beam [pps], luminosity", self.lbl_inf)

        # ---- elum z table
        self.ed_z = QtWidgets.QLineEdit(self.Z_LIST)
        self.ed_z.setToolTip("elum positions [mm] for the table (disk / S1: detector z; stub: upstream end)")
        self.ed_z.editingFinished.connect(self._fill_table)
        self.table = QtWidgets.QTableWidget(0, len(self.TABLE_COLS))
        self.table.setHorizontalHeaderLabels(self.TABLE_COLS)
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setToolTip("the elum at each position, other settings as above; click a row to move the elum there")
        self.table.cellClicked.connect(self._row_clicked)
        gt = QtWidgets.QGroupBox("elum position table")
        vt = QtWidgets.QVBoxLayout(gt)
        ht = QtWidgets.QHBoxLayout()
        ht.addWidget(QtWidgets.QLabel("z [mm]:"))
        ht.addWidget(self.ed_z, 1)
        vt.addLayout(ht)
        vt.addWidget(self.table, 1)

        self.plot = PlotPanel(figsize=(10, 7))

        left = QtWidgets.QVBoxLayout()
        top = QtWidgets.QHBoxLayout()
        top.addWidget(QtWidgets.QLabel("channel"))
        top.addWidget(self.cmb, 1)
        left.addLayout(top)
        left.addWidget(self.note)
        left.addWidget(ge)
        left.addWidget(gl)
        left.addWidget(gt, 1)
        lw = QtWidgets.QWidget()
        lw.setLayout(left)
        lw.setMinimumWidth(560)
        lw.setMaximumWidth(640)
        lay = QtWidgets.QHBoxLayout(self)
        lay.addWidget(lw)
        lay.addWidget(self.plot, 1)

    # ---- config and geometry
    def set_config(self, cfg):
        first = self.cfg is None
        self.cfg = cfg
        cur = self.cmb.currentText()
        self.cmb.blockSignals(True)
        self.cmb.clear()
        self.channels = configcheck.elastic_channels(cfg) if cfg else []
        for R in self.channels:
            self.cmb.addItem(R.name)
        i = self.cmb.findText(cur)
        self.cmb.setCurrentIndex(i if i >= 0 else 0)
        self.cmb.blockSignals(False)
        if first or not self._edited():
            self.reset_geometry()
        self._later()

    def _edited(self):
        """True when the what-if elum differs from the config's."""
        return getattr(self, "_geo_cfg", None) is not None and self._geo_cfg != self._controls()

    def _controls(self):
        return (self.cmb_type.currentText(), self.sp_pos.value(), self.sp_gap.value(), self.sp_perp.value(),
                self.sp_phi.value(), self.sp_loops.value(), self.sp_thk.value())

    def reset_geometry(self):
        if self.cfg is None:
            return
        g = self.cfg.elum
        ws = (self.cmb_type, self.sp_pos, self.sp_gap, self.sp_perp, self.sp_phi, self.sp_loops, self.sp_thk)
        for w in ws:
            w.blockSignals(True)
        self.cmb_type.setCurrentText(g.type)
        self.sp_pos.setValue(g.pos if g.pos > 0 else (10.0 if g.type == "stub" else 300.0))
        self.sp_gap.setValue(g.blockerGap if g.type != "stub" else ELUM_DEFAULTS["disk"]["blockerGap"])
        self.sp_perp.setValue(g.perpDist if g.type == "stub" else ELUM_DEFAULTS["stub"]["perpDist"])
        self.sp_phi.setValue(g.phi if g.type == "stub" else 0.0)
        self.sp_loops.setValue(g.maxLoops)
        self.sp_thk.setValue(g.thickness if g.thickness > 0 else ELUM_DEFAULTS[g.type]["thickness"])
        for w in ws:
            w.blockSignals(False)
        self._geo_cfg = self._controls()
        self._cur_type = g.type
        self._by_type = {g.type: {"pos": self.sp_pos.value(), "thk": self.sp_thk.value()}}
        self._show_rows()
        self._later()

    def _type_changed(self):
        """Each type keeps its own position and thickness: the last ones set for it, else the config's (its
        type), else the type's defaults. (Before, going disk -> stub left the stub at the disk's z.)"""
        t = self.cmb_type.currentText()
        self._by_type[self._cur_type] = {"pos": self.sp_pos.value(), "thk": self.sp_thk.value()}
        self._cur_type = t
        if t in self._by_type:
            pos, thk = self._by_type[t]["pos"], self._by_type[t]["thk"]
        elif self.cfg is not None and t == self.cfg.elum.type:
            pos = self.cfg.elum.pos if self.cfg.elum.pos > 0 else ELUM_DEFAULTS[t].get("pos", 300.0)
            thk = self.cfg.elum.thickness
        else:
            pos, thk = ELUM_DEFAULTS[t].get("pos", 300.0), ELUM_DEFAULTS[t]["thickness"]
        for w, v in ((self.sp_pos, pos), (self.sp_thk, thk)):
            w.blockSignals(True)
            w.setValue(v)
            w.blockSignals(False)
        self._show_rows()
        self._later()

    def _show_rows(self):
        stub = self.cmb_type.currentText() == "stub"
        for w, show in ((self.sp_gap, not stub), (self.sp_perp, stub), (self.sp_phi, stub)):
            self.form_elum.setRowVisible(w, show)

    def geometry(self, pos=None):
        """configcheck.ElumGeo of the what-if elum (pos: another position for the table)."""
        t = self.cmb_type.currentText()
        g = copy.copy(self.cfg.elum) if self.cfg.elum.type == t else configcheck.ElumGeo()
        if self.cfg.elum.type != t:
            g.type = t
            for k, v in ELUM_DEFAULTS[t].items():
                setattr(g, k, v)
        g.enabled = True
        g.pos = self.sp_pos.value() if pos is None else pos
        g.maxLoops = self.sp_loops.value()
        g.thickness = self.sp_thk.value()
        if t == "stub":
            g.perpDist, g.phi = self.sp_perp.value(), self.sp_phi.value()
        else:
            g.blockerGap = self.sp_gap.value()
        return g

    def _later(self):
        if self.isVisible():
            self.timer.start()
        else:
            self.dirty = True

    def showEvent(self, ev):
        super().showEvent(ev)
        if self.dirty:
            self.timer.start(0)

    def _sign(self):
        return 1 if self.cfg.B_T > 0 else -1

    def compute(self, R, g, nphi=None, step=None):
        K = kinematics.Kinematics(self.cfg, R)
        s = elum.scan(K, g, self.cfg.bore_mm, self._sign(), step=step, nphi=nphi)
        return K, s, elum.seen(K, s, R.beamZ, R.targetZ)

    SCAN_CACHE = 64     # scans kept: the drawn one and the position table's, for a few settings

    def _cached_scan(self, R, g, nphi=None):
        """compute(R, g, nphi), reused while config, channel and geometry are unchanged. The Si thickness
        and "deposited energy" only change the deposits, not which thetaCM reach the elum (audit P2).
        A new config object (every Setup change) empties the cache."""
        if self._scan_cache is None or self._scan_cache[0] is not self.cfg:
            self._scan_cache = (self.cfg, {})
        cache = self._scan_cache[1]
        key = (id(R), nphi, tuple(sorted((k, repr(v)) for k, v in vars(g).items() if k != "thickness")))
        hit = cache.get(key)
        if hit is not None and hit[0] is R:
            return hit[1]
        out = self.compute(R, g, nphi=nphi)
        if len(cache) >= self.SCAN_CACHE:
            cache.pop(next(iter(cache)))
        cache[key] = (R, out)
        return out

    # ---- drawing
    def redraw(self):
        self.dirty = False
        fig = self.plot.fig
        fig.clear()
        if self.cfg is None or not self.channels:
            self.note.setText("config.jsonc (Setup tab) has errors" if self.cfg is None else "no target nuclei")
            self.plot.canvas.draw_idle()
            return
        g0 = self.cfg.elum
        state = (f"enabled ({g0.type} @ {g0.pos:g} mm, {g0.thickness:g} µm)" if g0.enabled else "disabled")
        self.note.setText(f"config.jsonc: elum {state}." + (" The elum below differs from it." if self._edited() else ""))
        R = self.channels[max(self.cmb.currentIndex(), 0)]
        g = self.geometry()
        K, s, r = self._cached_scan(R, g)
        self.result = (R, g, K, s, r)
        H = K.heavy(0.0, s["th"])
        hit = s["frac"] > 0
        a, A = R.light_name, R.beam_label
        axs = fig.subplots(2, 2)
        ax1, ax2, ax3, ax4 = axs[0, 0], axs[0, 1], axs[1, 0], axs[1, 1]
        fwd = s["thLab"] < 90

        def curve(ax, x, y, xl, yl, title):
            ax.plot(x[fwd], y[fwd], color=NEUTRAL, lw=1.2, label="all θCM")
            if hit.any():
                ax.plot(np.where(hit, x, np.nan), np.where(hit, y, np.nan), color=SERIES[1], lw=3, marker="o", ms=4,
                        label="reaches the elum")
            ax.set_xlabel(xl)
            ax.set_ylabel(yl)
            ax.set_title(title)
            ax.grid(color=GRID)
        curve(ax1, s["thLab"], s["e"], f"θ$_{{lab}}$ of {a} [deg]", f"E of {a} [MeV]", f"{a}: E vs θ$_{{lab}}$")
        self.dep = None
        if self.chk_dep.isChecked() and hit.any():
            T = self.si_table(R.lightA, R.lightZ, float(np.nanmax(s["e"][hit])))
            if T is None:
                ax1.text(0.03, 0.04, "deposited energy: needs pycatima", transform=ax1.transAxes, fontsize=8)
            else:
                Elum_ = elum.Elum(g, self.cfg.bore_mm)
                ed = elum.deposits(T, Elum_.thickness_mgcm2(), np.where(hit, s["e"], np.nan), s["path"])
                self.dep = ed
                ax1.plot(s["thLab"], ed, color=SERIES[2], lw=2, ls="--",
                         label=f"deposited in {g.thickness:g} µm Si")
        ax1.set_xlim(0, 90)
        # Elastic recoil angles decrease with θCM; include the zero-energy endpoint by its limit.
        lab_angles = np.r_[0.0, s["thLab"][::-1], 90.0]
        cm_angles = np.r_[180.0, s["th"][::-1], 0.0]
        cm_axis = ax1.secondary_xaxis("top", functions=(
            lambda lab: np.interp(lab, lab_angles, cm_angles),
            lambda cm: np.interp(cm, cm_angles[::-1], lab_angles[::-1])))
        ax1.set_axisbelow(True)
        cm_axis.set_zorder(4)
        cm_axis.set_xticks(np.arange(0, 181, 30))
        cm_axis.set_xlabel("θ$_{CM}$ [deg]", fontsize=9)
        cm_axis.tick_params(axis="x", direction="in", pad=-16, labelsize=8)
        cm_axis.xaxis.set_label_coords(0.5, 0.88, transform=ax1.transAxes)
        for label in [cm_axis.xaxis.label, *cm_axis.get_xticklabels()]:
            label.set_bbox(dict(facecolor=ax1.get_facecolor(), edgecolor="none", pad=1))
        ax1.legend(fontsize=8, loc="lower left")
        curve(ax2, H["thetaLab"], H["e"], f"θ$_{{lab}}$ of {A} [deg]", f"E of {A} [MeV]", f"{A}: E vs θ$_{{lab}}$")
        curve(ax3, s["thLab"], H["thetaLab"], f"θ$_{{lab}}$ of {a} [deg]", f"θ$_{{lab}}$ of {A} [deg]", f"θ$_{{{A}}}$ vs θ$_{{{a}}}$")
        ax3.set_xlim(0, 90)
        # Rutherford, and the part the elum sees
        th = s["th"]
        rr = np.radians(th)
        Ecm = K.Etot - K.mA - K.ma
        Aruth = elum.rutherford_a(R.beamZ, R.targetZ, Ecm)
        dsig = Aruth / np.sin(rr / 2) ** 4
        top = min(180.0, max(60.0, 1.5 * r["th"][1])) if hit.any() else 90.0
        m = th <= top
        ax4.semilogy(th[m], dsig[m], color=NEUTRAL, lw=1.2, label="Rutherford")
        if hit.any():
            ax4.fill_between(th[m], 0, np.where(hit[m], dsig[m] * s["frac"][m], np.nan), color=SERIES[1], alpha=0.6,
                             step="mid", label="× fraction reaching the elum")
        ax4.set_xlim(0, top)
        ax4.set_ylim(max(dsig[m].min() * 0.5, 1e-6), dsig[m][th[m] > 1].max() * 2 if (th[m] > 1).any() else None)
        ax4.set_xlabel("θCM [deg]")
        ax4.set_ylabel("dσ/dΩ [mb/sr]")
        ax4.set_title(f"Rutherford, E$_{{cm}}$ = {Ecm:.2f} MeV")
        ax4.grid(color=GRID)
        ax4.legend(fontsize=8, loc="upper right")
        bands = r["bands"]
        if len(bands) > 4:
            bt = f"θCM {r['th'][0]:.1f}–{r['th'][1]:.1f}° ({len(bands)} bands)"
        else:
            bt = "θCM " + ", ".join(f"{lo:.1f}–{hi:.1f}°" if hi - lo > 0.15 else f"{lo:.1f}°" for lo, hi in bands)
        txt = (f"{bt}\nintegrated σ {r['sigma']:.4g} mb\nE {r['e'][0]:.2f}–{r['e'][1]:.2f} MeV" if hit.any()
               else "nothing reaches the elum")
        if self.dep is not None and np.isfinite(self.dep).any():
            txt += f"\nE$_{{dep}}$ {np.nanmin(self.dep):.2f}–{np.nanmax(self.dep):.2f} MeV"
        ax4.text(0.97, 0.6, txt, ha="right", va="top", transform=ax4.transAxes, fontsize=9)
        where = (f"stub @ z {g.pos:g}–{g.pos + g.length:g} mm, {g.perpDist:g} mm from the axis" if g.type == "stub"
                 else f"{g.type} @ {g.pos:g} mm, blocker at {g.blocker_pos():g} mm")
        fig.suptitle(f"{R.name}: elum {where}, ≤ {g.maxLoops} turns   (nominal beam on axis; arrays and recoil "
                     "detector not included)", fontsize=10)
        self.plot.remember_view()
        self.plot.canvas.draw_idle()
        self._lumi()
        self._fill_table()

    def si_table(self, A, Z, e_max):
        """Range table of (A, Z) in Si up to at least e_max [MeV] (cached; None without pycatima)."""
        T = self._si.get((A, Z), False)
        if T is False or (T is not None and T.lnE[-1] < math.log(e_max)):
            try:
                T = elum.RangeTable.silicon(A, Z, max(1.5 * e_max, 1.0))
            except ImportError:
                T = None
            self._si[(A, Z)] = T
        return T

    def config_edits(self, text, source):
        """config.jsonc text with the elum of this tab written in (enabled): type, pos_mm, maxLoops,
        thickness_um, and blockerGap_mm (disk, S1) or perpDist_mm, phi_deg (stub). A key that is absent stays
        absent while its value is the default; keys of another type are removed (the config refuses them)."""
        g = self.geometry()
        t = g.type
        keys = ["detectors", "elum"]
        if "elum" not in configedit._span_tree(jsonc.strip(text, source)).children["detectors"].children:
            text = configedit.set_value(text, source, keys, configedit.literal({"enabled": True, "type": t}), add=True)
        for k in {k for v in configcheck.ELUM_TYPE_KEYS.values() for k in v} - set(configcheck.ELUM_TYPE_KEYS[t]):
            text = configedit.delete_key(text, source, keys + [k])
        dflt = ELUM_DEFAULTS[t]
        vals = [("enabled", True, None), ("type", t, None), ("pos_mm", g.pos, dflt.get("pos")),
                ("maxLoops", g.maxLoops, 3), ("thickness_um", g.thickness, dflt["thickness"])]
        if t == "stub":
            vals += [("perpDist_mm", g.perpDist, dflt["perpDist"]), ("phi_deg", g.phi, dflt["phi"])]
        else:
            vals += [("blockerGap_mm", g.blockerGap, dflt["blockerGap"])]
        present = configedit._span_tree(jsonc.strip(text, source)).children["detectors"].children["elum"].children
        for k, v, d in vals:
            if k in present:
                text = configedit.set_value(text, source, keys + [k], configedit.literal(v))
            elif d is None or v != d:
                text = configedit.set_value(text, source, keys + [k], configedit.literal(v), add=True)
        return text

    def write_config(self):
        if self.setup is None or self.cfg is None:
            return
        if not self.setup.require_valid():
            return
        ed = self.setup.editor
        text = ed.toPlainText()
        try:
            new = self.config_edits(text, str(self.setup.path))
            configcheck.load_text(new, str(self.setup.path), allow_empty_levels=True)
        except (jsonc.Error, KeyError) as e:
            QtWidgets.QMessageBox.warning(self, "Write to config.jsonc", str(e))
            return
        if new != text:
            keep = {t: v for t, v in self._by_type.items() if t != self._cur_type}
            ed.set_text_undoable(new)
            self.setup.save()
            self._geo_cfg = None                # not "edited": set_config takes the new config's elum
            self.setup.validate()
            self._by_type.update({t: v for t, v in keep.items() if t != self._cur_type})   # the other types' settings stay

    def _nt(self):
        R = self.channels[max(self.cmb.currentIndex(), 0)]
        return target_nuclei(self.cfg, R.per_molecule)

    def _share(self):
        """The selected channel's beam share of the total beam (pps typed = all beams together)."""
        R = self.channels[max(self.cmb.currentIndex(), 0)]
        return R.beam_fraction / sum(b.fraction for b in self.cfg.beams)

    @staticmethod
    def _v(e):
        try:
            return float(e.text())
        except ValueError:
            return 0.0

    def _lumi(self):
        if self.result is None or self.cfg is None:
            return
        sig = self.result[4]["sigma"]
        share = self._share()
        nt, pps, meas = self._nt(), self._v(self.ed_pps) * share, self._v(self.ed_meas)
        self.lbl_nt.setText(f"{nt:.4e}")
        self.lbl_sig.setText(f"<b>{sig:.4g}</b>")
        self.lbl_L.setText(f"{pps * nt:.4e}")
        self.lbl_rate.setText(f"<b>{sig * 1e-27 * pps * nt:.4g}</b>")
        if meas > 0 and sig > 0:
            p = meas / (sig * 1e-27 * nt)                 # pps of this channel's beam
            self.lbl_inf.setText(f"<b>{p / share:.4e}</b> pps, {p * nt:.4e} /(cm² s)"
                                 + (f" (this beam: {p:.4e} pps)" if share < 1 else ""))
        else:
            self.lbl_inf.setText("—")
        if self.sender() is self.ed_pps:
            self._fill_table()                            # the rate column

    def table_rows(self):
        """[(z, thetaCM min, max, integrated sigma, E min, E max, mean turns, rate, number of thetaCM bands)] for the z list."""
        R = self.channels[max(self.cmb.currentIndex(), 0)]
        rows = []
        nt, pps = self._nt(), self._v(self.ed_pps) * self._share()
        for tok in re.split(r"[,\s]+", self.ed_z.text().strip()):
            try:
                z = float(tok)
            except ValueError:
                continue
            g = self.geometry(pos=z)
            if z <= 0 or (g.type != "stub" and g.blockerGap >= z):
                continue
            K, s, r = self._cached_scan(R, g, nphi=120 if g.type == "stub" else None)
            hit = s["frac"] > 0
            turns = float(np.nanmean(s["turns"][hit])) if hit.any() else float("nan")
            rows.append((z, r["th"][0], r["th"][1], r["sigma"], r["e"][0], r["e"][1], turns, r["sigma"] * 1e-27 * pps * nt,
                         len(r["bands"])))
        return rows

    def _fill_table(self):
        if self.cfg is None or not self.channels:
            return
        key = (self.cmb.currentIndex(), self.cmb_type.currentText(), self.sp_gap.value(), self.sp_perp.value(),
               self.sp_phi.value(), self.sp_loops.value(), self.ed_z.text(), self.ed_pps.text(), id(self.cfg))
        if key != getattr(self, "_table_key", None):      # the table does not depend on the current pos
            self._rows = self.table_rows()
            self._table_key = key
        rows = self._rows
        self.table.setRowCount(len(rows))
        cur = self.sp_pos.value()
        for i, (z, t1, t2, sig, e1, e2, tn, rate, nb) in enumerate(rows):
            reach = math.isfinite(t1)
            vals = [f"{z:g}", (f"{t1:.1f} – {t2:.1f}" + (f" ({nb} bands)" if nb > 1 else "")) if reach else "—", f"{sig:.4g}" if reach else "0",
                    f"{e1:.2f} – {e2:.2f}" if reach else "—", f"{tn:.2f}" if reach else "—", f"{rate:.4g}"]
            for j, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                it.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                if abs(z - cur) < 1e-9:
                    f = it.font()
                    f.setBold(True)
                    it.setFont(f)
                self.table.setItem(i, j, it)

    def _row_clicked(self, row, col):
        it = self.table.item(row, 0)
        if it:
            self.sp_pos.setValue(float(it.text()))


class RecoilTab(QtWidgets.QWidget):
    """The heavy recoils in the recoil detector's Si dE-E telescope (greatPlan.md S9): for every enabled
    reaction and level, dE vs E over the thetaCM that reach the detector (between innerR and outerR at its z),
    with the pycatima energy loss in the dE and E layers (path thickness / cos(thetaLab)) and, optionally,
    from the middle of the target out; and E vs the distance from the axis at the detector. To set the
    recoil cuts. Thicknesses start from the config ("dE_um", "E_um"); "Write to config.jsonc" puts them
    back. No Monte Carlo: nominal beam on axis (recoil.band)."""

    TABLE_COLS = ["reaction", "Ex [MeV]", "θCM [deg]", "θlab [deg]", "E in [MeV]", "ΔE [MeV]", "E [MeV]", "note"]

    def __init__(self, parent=None):
        super().__init__(parent)
        self.cfg = None
        self.setup = None
        self.tables = None
        self.bands = []                       # [(reaction index, R, Ex, band dict)]
        self._band_cache = None               # (cfg, tables, control values, bands): see _cached_bands
        self.dirty = True
        self.timer = QtCore.QTimer(self, singleShot=True, interval=150)
        self.timer.timeout.connect(self.redraw)

        def dspin(lo, hi, step, suffix, tip):
            w = QtWidgets.QDoubleSpinBox()
            w.setRange(lo, hi)
            w.setSingleStep(step)
            w.setDecimals(1)
            w.setSuffix(suffix)
            w.setToolTip(tip)
            w.setKeyboardTracking(False)
            w.valueChanged.connect(self._later)
            return w
        self.sp_dE = dspin(0.1, 5000, 5, " µm", "Si ΔE layer (config \"dE_um\")")
        self.sp_E = dspin(1, 20000, 50, " µm", "Si E layer (config \"E_um\")")
        self.chk_tgt = QtWidgets.QCheckBox("energy loss in the target (from its middle)")
        self.chk_tgt.setChecked(True)
        self.chk_tgt.setToolTip("half the target thickness / cos(θlab), pycatima, before the telescope")
        self.chk_tgt.toggled.connect(self._later)
        self.chk_el = QtWidgets.QCheckBox("elastically scattered beam")
        self.chk_el.setChecked(True)
        self.chk_el.setToolTip("the beam scattered elastically on each nucleus of the target material (dark lines)")
        self.chk_el.toggled.connect(self._later)
        self.cmb_x = QtWidgets.QComboBox()
        self.cmb_x.addItems(["E layer", "ΔE + E (total)"])
        self.cmb_x.setToolTip("x axis of the ΔE–E plot")
        self.cmb_x.currentIndexChanged.connect(self._later)
        b_reset = QtWidgets.QPushButton("Reset to config")
        b_reset.clicked.connect(self.reset_values)
        self.b_write = QtWidgets.QPushButton("Write to config.jsonc")
        self.b_write.setToolTip("the thicknesses into config.jsonc (saved; Ctrl+Z in Setup, then Save, undoes)")
        self.b_write.clicked.connect(self.write_config)
        self.gb = QtWidgets.QGroupBox("Si ΔE–E telescope")
        f = QtWidgets.QFormLayout(self.gb)
        f.addRow("ΔE", self.sp_dE)
        f.addRow("E", self.sp_E)
        f.addRow(self.chk_tgt)
        f.addRow(self.chk_el)
        f.addRow("x axis", self.cmb_x)
        hb = QtWidgets.QHBoxLayout()
        hb.addWidget(b_reset)
        hb.addWidget(self.b_write)
        f.addRow(hb)
        self.note = QtWidgets.QLabel()
        self.note.setWordWrap(True)

        self.table = QtWidgets.QTableWidget(0, len(self.TABLE_COLS))
        self.table.setHorizontalHeaderLabels(self.TABLE_COLS)
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setToolTip("ranges over the θCM that reach the recoil detector")

        self.plot = PlotPanel(figsize=(10, 7))
        left = QtWidgets.QVBoxLayout()
        left.addWidget(self.note)
        left.addWidget(self.gb)
        left.addWidget(self.table, 1)
        lw = QtWidgets.QWidget()
        lw.setLayout(left)
        lw.setMinimumWidth(560)
        lw.setMaximumWidth(680)
        lay = QtWidgets.QHBoxLayout(self)
        lay.addWidget(lw)
        lay.addWidget(self.plot, 1)

    # ---- config
    def set_config(self, cfg):
        first = self.cfg is None
        if cfg is not None and (self.cfg is None or cfg.material != self.cfg.material
                                or cfg.density_gcm3 != self.cfg.density_gcm3):
            self.tables = recoil.Tables(cfg)
        elif cfg is not None and self.tables is not None:
            self.tables.cfg = cfg
        self.cfg = cfg
        if cfg is not None and (first or not self._edited()):
            self.reset_values()
        self._later()

    def _controls(self):
        return (self.sp_dE.value(), self.sp_E.value())

    def _edited(self):
        return getattr(self, "_vals_cfg", None) is not None and self._vals_cfg != self._controls()

    def reset_values(self):
        if self.cfg is None:
            return
        for w, v in ((self.sp_dE, self.cfg.recoil_dE_um), (self.sp_E, self.cfg.recoil_E_um)):
            w.blockSignals(True)
            w.setValue(v)
            w.blockSignals(False)
        self._vals_cfg = self._controls()
        self._later()

    def config_edits(self, text, source):
        """config.jsonc text with the thicknesses written into detectors.recoil (added when absent)."""
        for k, v in (("dE_um", self.sp_dE.value()), ("E_um", self.sp_E.value())):
            v = int(v) if float(v).is_integer() else v
            text = configedit.set_value(text, source, ["detectors", "recoil", k], configedit.literal(v), add=True)
        return text

    def write_config(self):
        if self.setup is None or self.cfg is None:
            return
        ed = self.setup.editor
        text = ed.toPlainText()
        try:
            new = self.config_edits(text, str(self.setup.path))
            configcheck.load_text(new, str(self.setup.path), allow_empty_levels=True)
        except (jsonc.Error, KeyError) as e:
            QtWidgets.QMessageBox.warning(self, "Write to config.jsonc", str(e))
            return
        if new != text:
            if not self.setup.require_valid():
                return
            ed.set_text_undoable(new)
            self.setup.save()
            self._vals_cfg = None
            self.setup.validate()

    def _later(self):
        if self.isVisible():
            self.timer.start()
        else:
            self.dirty = True

    def showEvent(self, ev):
        super().showEvent(ev)
        if self.dirty:
            self.timer.start(0)

    # ---- compute and draw
    def compute(self):
        """recoil.band for every level of every enabled reaction, and (checkbox) for the beam scattered
        elastically on each target nucleus: [(key, R, Ex, band)], key = reaction index, or "el<k>" for the
        k-th elastic channel (configcheck.elastic_channels: heavy = the beam)."""
        out = []
        args = (self.tables, self.sp_dE.value(), self.sp_E.value(), self.chk_tgt.isChecked())
        for i, R in enumerate(self.cfg.channels):        # every (reaction, beam): the contaminant recoils too
            if not R.enabled:
                continue
            for L in R.levels:
                out.append((i, R, float(L[0]), recoil.band(self.cfg, R, float(L[0]), *args)))
        if self.chk_el.isChecked():
            for k, R in enumerate(configcheck.elastic_channels(self.cfg)):
                out.append((f"el{k}", R, 0.0, recoil.band(self.cfg, R, 0.0, *args)))
        return out

    def _cached_bands(self):
        """compute(), reused while its physical inputs are unchanged: the x-axis choice is display only
        (audit P2). A new config object (every Setup change) or new stopping tables always recompute."""
        key = (self.sp_dE.value(), self.sp_E.value(), self.chk_tgt.isChecked(), self.chk_el.isChecked())
        hit = self._band_cache
        if hit is not None and hit[0] is self.cfg and hit[1] is self.tables and hit[2] == key:
            return hit[3]
        bands = self.compute()
        self._band_cache = (self.cfg, self.tables, key, bands)
        return bands

    @staticmethod
    def label(key, R):
        return f"{R.name} elastic: scattered beam" if isinstance(key, str) else f"{R.name} → {R.name.split(')')[-1]}"

    def redraw(self):
        self.dirty = False
        fig = self.plot.fig
        fig.clear()
        self.bands = []
        if self.cfg is None:
            self.note.setText("config.jsonc (Setup tab) has errors")
            self.plot.canvas.draw_idle()
            return
        c = self.cfg
        self.gb.setTitle(f"Si ΔE–E telescope (recoil detector @ z = {c.recoil_pos:g} mm, "
                         f"r = {c.recoil_innerR:g}–{c.recoil_outerR:g} mm)")
        try:
            self.bands = self._cached_bands()
        except ImportError:
            self.note.setText('<span style="color:#ec4647">needs pycatima</span> (pip install pycatima)')
            self.plot.canvas.draw_idle()
            return
        edited = " The thicknesses below differ from it." if self._edited() else ""
        self.note.setText(f"config.jsonc: ΔE {c.recoil_dE_um:g} µm, E {c.recoil_E_um:g} µm.{edited}")
        ax1, ax2 = fig.subplots(1, 2, width_ratios=[3, 2])
        total = self.cmb_x.currentIndex() == 1
        styles = ["-", "--", ":", "-."]
        seen = set()
        for i, R, Ex, b in self.bands:
            elastic = isinstance(i, str)
            if elastic:                       # the scattered beam: one dark neutral, a line style per target nucleus
                col, ls = ELASTIC_INK, styles[int(i[2:]) % len(styles)]
            else:
                col = SERIES[i % len(SERIES)]
                lvl = [x[2] for x in self.bands if x[0] == i].index(Ex)     # level number within the reaction
                ls = styles[lvl % len(styles)]
            lab = None if i in seen else self.label(i, R)
            seen.add(i)
            good = b["code"] == recoil.STOP_E
            x = b["dE"] + b["E"] if total else b["E"]
            ax1.plot(np.where(good, x, np.nan), np.where(good, b["dE"], np.nan), color=col, lw=2, ls=ls, label=lab)
            if good.any() and not elastic:
                k = int(np.nanargmax(np.where(good, b["dE"], np.nan)))
                ax1.annotate(f"{Ex:g}", (x[k], b["dE"][k]), xytext=(3, 3), textcoords="offset points", fontsize=7,
                             color=TEXT2)
            ax2.plot(b["r"], b["e0"], color=col, lw=1.0, ls=ls, alpha=0.5)
            ax2.plot(np.where(b["hit"], b["r"], np.nan), np.where(b["hit"], b["e0"], np.nan), color=col, lw=2.5, ls=ls,
                     label=lab)
        ax1.set_xlabel("E + ΔE [MeV]" if total else "E (E layer) [MeV]")
        ax1.set_ylabel("ΔE [MeV]")
        ax1.set_title(f"ΔE–E: Si {self.sp_dE.value():g} µm + {self.sp_E.value():g} µm (heavy stopped in E; labels: Ex)")
        ax1.grid(color=GRID)
        if seen:
            ax1.legend(fontsize=8, loc="best")
        ax2.axvspan(c.recoil_innerR, c.recoil_outerR, color=NEUTRAL, alpha=0.15, lw=0, label="recoil detector")
        ax2.set_xlim(0, max(1.5 * c.recoil_outerR, 1))
        ax2.set_xlabel(f"distance from the axis at z = {c.recoil_pos:g} mm [mm]")
        ax2.set_ylabel("E at the vertex [MeV]")
        ax2.set_title("heavy recoil at the recoil detector")
        ax2.grid(color=GRID)
        ax2.legend(fontsize=8, loc="best")
        fig.suptitle("heavy recoils" + (" and the elastically scattered beam" if self.chk_el.isChecked() else "")
                     + ", nominal beam on axis" + (", energy loss from the middle of the target"
                                                             if self.chk_tgt.isChecked() else ""), fontsize=10)
        self.plot.remember_view()
        self.plot.canvas.draw_idle()
        self._fill_table()

    def table_rows(self):
        """[(reaction name, Ex, (thCM lo, hi), (thLab lo, hi), (E in lo, hi), (dE lo, hi), (E lo, hi), note)]."""
        rows = []
        for i, R, Ex, b in self.bands:
            h = b["hit"]
            nm = R.name + (" (elastic)" if isinstance(i, str) else "")
            if not h.any():
                rows.append((nm, Ex, None, None, None, None, None, recoil.CODE_MSG[recoil.MISS]))
                continue

            def rng(v):
                v = v[h & np.isfinite(v)]
                return (float(v.min()), float(v.max())) if len(v) else None
            codes = sorted(set(int(x) for x in b["code"][h]))
            note = "; ".join(recoil.CODE_MSG[k] for k in codes if k != recoil.STOP_E) or "ok"
            rows.append((nm, Ex, rng(b["th"]), rng(b["thLab"]), rng(b["e"]), rng(b["dE"]), rng(b["E"]), note))
        return rows

    def _fill_table(self):
        rows = self.table_rows()
        self.table.setRowCount(len(rows))
        for i, (name, Ex, th, tl, e, dE, E, note) in enumerate(rows):
            def f(r, d):
                return "—" if r is None else f"{r[0]:.{d}f} – {r[1]:.{d}f}"
            for j, v in enumerate([name, f"{Ex:g}", f(th, 1), f(tl, 2), f(e, 1), f(dE, 1), f(E, 1), note]):
                it = QtWidgets.QTableWidgetItem(v)
                if j < 7:
                    it.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                self.table.setItem(i, j, it)


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self, config):
        super().__init__()
        self.tabs = QtWidgets.QTabWidget()
        self.setup = SetupTab(config)
        self.kin = KinematicsTab()
        self.kin.setup = self.setup
        self.dwba = DwbaTab()
        self.dwba.setup = self.setup
        self.lev = LevelsTab()
        self.lev.setup = self.setup
        self.beam = BeamYieldTab()
        self.ela = ElasticTab()
        self.ela.setup = self.setup
        self.rec = RecoilTab()
        self.rec.setup = self.setup
        self.opt = OptimizeTab()
        self.opt.setup = self.setup
        self.opt.ela = self.ela
        self.opt.kin = self.kin
        self.opt.show_tab = self.tabs.setCurrentWidget
        self.sim = SimulateTab(self.setup, self.dwba, kinematics=self.kin)
        self.res = SimResultTab(self.setup, self.sim.checker)
        for w, name in [(self.setup, "Setup"), (self.opt, "Optimize"), (self.kin, "Kinematics"), (self.ela, "Elastic"),
                        (self.rec, "Recoil ΔE-E"), (self.lev, "Levels"),
                        (self.dwba, "DWBA"), (self.sim, "Simulate"), (self.res, "Sim Result"), (self.beam, "Beam && Yield")]:
            self.tabs.addTab(w, name)
        self.setCentralWidget(self.tabs)

        self.setup.config_changed.connect(self._config_changed)
        self.setup.path_changed.connect(self._path_changed)
        self.setup.editor.document().modificationChanged.connect(lambda _: (self._title(), self.kin._update_status()))
        self._closing = False
        self.sim.proc.done.connect(self._finish_close)
        self.dwba.proc.done.connect(self._finish_close)
        self.sim.finished_ok.connect(self._sim_done)
        self.sim.request_tab.connect(self.tabs.setCurrentWidget)
        self.dwba.use_in_sim.connect(self._use_dwba)
        self._path_changed(self.setup.path)
        self._config_changed(self.setup.cfg, self.setup.raw)
        self.resize(2000, 1000)

    def _title(self):
        mod = " *" if self.setup.editor.document().isModified() else ""
        self.setWindowTitle(f"SolSim — {self.setup.path}{mod}")

    def _config_changed(self, cfg, raw):
        self.kin.set_config(cfg)
        self.lev.set_config(cfg)
        self.beam.set_config(cfg)
        self.ela.set_config(cfg)
        self.rec.set_config(cfg)
        self.opt.set_config(cfg)
        self.sim.set_config(cfg, raw)

    def _path_changed(self, path):
        self._title()
        self.sim.set_path(path)
        d = Path(path).parent
        self.dwba.load(d / "DWBA" if (d / "DWBA").is_file() else REPO / "working" / "DWBA")
        if (d / "transfer.root").is_file() and self.res.path is None:
            self.res.load(d / "transfer.root")

    def _sim_done(self, out):
        self.res.load(out)
        self.tabs.setCurrentWidget(self.res)

    def _use_dwba(self, root):
        self.sim.use_dwba(root)
        self.tabs.setCurrentWidget(self.sim)

    def _finish_close(self, code=0):
        if self._closing and not (self.sim.proc.running() or self.dwba.proc.running() or background_busy(self)):
            QtCore.QTimer.singleShot(0, self.close)

    def closeEvent(self, ev):
        running = self.sim.proc.running() or self.dwba.proc.running() or background_busy(self)
        if self._closing:
            if running:
                ev.ignore()
            else:
                if hasattr(self, "_close_timer"):
                    self._close_timer.stop()
                self.res._clear_result()
                ev.accept()
            return
        if running:
            r = QtWidgets.QMessageBox.question(self, "SolSim", "A run is still going. Stop it and quit?")
            if r != QtWidgets.QMessageBox.StandardButton.Yes:
                ev.ignore()
                return
        if not (self.setup.maybe_save() and self.dwba.maybe_save() and self.sim.checker.maybe_save()):
            ev.ignore()
            return
        if self.sim.proc.running() or self.dwba.proc.running() or background_busy(self):
            self._closing = True
            self.tabs.setEnabled(False)
            for worker in tuple(Worker.active):
                if worker.window is self:
                    worker.cancel()
            opt = getattr(self, "opt", None)
            if opt is not None:
                opt._shutdown = True
                opt.stop()
            self.sim.proc.stop()
            self.dwba.proc.stop()
            self._close_timer = QtCore.QTimer(self, interval=50)
            self._close_timer.timeout.connect(self._finish_close)
            self._close_timer.start()
            ev.ignore()
            return
        self.res._clear_result()
        ev.accept()


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    import argparse
    ap = argparse.ArgumentParser(prog="solsim", description="SOLARIS simulation GUI")
    ap.add_argument("file", nargs="?", help="config.jsonc (default ./config.jsonc, then working/config.jsonc)")
    ap.add_argument("--screenshot", metavar="DIR", help=argparse.SUPPRESS)    # tests: save each tab as PNG, quit
    args = ap.parse_args(argv)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([sys.argv[0]])
    app.setApplicationName("SolSim")
    w = MainWindow(default_file(args.file, "config.jsonc"))
    w.show()
    if args.screenshot:
        out = Path(args.screenshot)
        out.mkdir(parents=True, exist_ok=True)
        for i in range(w.tabs.count()):
            w.tabs.setCurrentIndex(i)
            app.processEvents()
            w.grab().save(str(out / f"{i}_{w.tabs.tabText(i)}.png"))
        return 0
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
