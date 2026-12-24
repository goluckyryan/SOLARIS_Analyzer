"""`Solaris analysis`: the analysis control panel (greatPlan.md 7c, B15). PyQt6.

The panel only sets things up and runs commands; the physics stays in C++/ROOT:
  - DAQ (a line under the header): daq.jsonc as it is (read only) with the DAQ's state and when it was last
    listed; "Edit…" opens a dialog to set daqHost / daqRawDataPath (Test lists the DAQ with those values,
    Save writes only the two values, comments kept).
  - Runs: the runs in data_raw / root_data (files, size, minutes, start, DAQ comment, build state); pick one,
    a range or several (rows, or type "42-60,64"). With a daqHost the DAQ is listed too (on Refresh and every
    60 s, in the background; its expInfo.jsonc and RunTimeStamp.* pulled into data_raw): "on DAQ" = not
    downloaded yet, "incomplete" = the local copy is short. Download copies the runs picked
    (`Solaris download RUNS`); Build / Process / ... download what they need anyway.
  - Build: SolBuilder window, trace mode, threads, jobs, no download, force build  ->  `Solaris run RUNS ...`
    (force build also goes with Process / Batch: those build what is missing or out of date first)
  - Calibration (5.2), two sessions on the runs picked: "e gain" on alpha-source runs (source, peak
    threshold) -> `Solaris cali e RUNS ...`; "xf-xn, xf+xn=e, x-scale" on any runs -> `Solaris cali xf RUNS
    --e-tag <Monitor's e corr.>`. A session runs in the ROOT tab (review buttons show the calibrated
    histograms of its steps; redo one detector with other settings, skip it; Save writes its files, which the
    Monitor group then uses); with "batch (PNG)": PNGs in root_data/cali_<e|xf>_runXXX, nothing written.
  - Monitor: the corrections (e gain match tag or none, xf-xn, xf+xn = e, x-scale)
    ->  `Solaris monitor RUNS ...` (ROOT canvases),
    `--batch` (PNGs + mon_*.root). (The Online row, `--online` with "follow latest", is commented out for
    now: grep "[online off]"; `Solaris monitor --online` still works in a terminal.)
  - Run groups (7d): a table under the runs: name, runs (42, 40-45, !45), # runs and minutes, comment; a click
    picks the group (Runs field "@name"); the run table shows each run's groups.
  - Every button runs a `Solaris` command; the log shows the exact command line, so anything here can be
    done in a terminal, a script or the DAQ's end-of-run script.
  - The ROOT tab is ROOT's prompt: type raw(), excite(), ... (sent to ROOT's input); Stop sends .q.
  - The choices are saved in working/analysis.jsonc (B16), only the values change (comments stay).
"""
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
from pathlib import Path

from PyQt6 import QtCore, QtGui, QtWidgets

_HERE = Path(__file__).resolve().parent
for _p in (_HERE, _HERE.parent / "cleopatra"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import anaconf     # noqa: E402
import daqconf     # noqa: E402
import pipeline    # noqa: E402
import runspec     # noqa: E402

# terminal-style log: escape sequences (CSI ... letter, OSC ... BEL, charset selects) and a cut-off one at the end
ESC_SEQ = re.compile(r"\x1b\[([0-9;?]*)([A-Za-z])|\x1b\][^\x07]*\x07|\x1b[()][A-Za-z0-9]")
ESC_TAIL = re.compile(r"\x1b(\[[0-9;?]*|\][^\x07]*|[()])?$")
TERM_BG, TERM_FG, TERM_DIM = "#1e1e1e", "#d4d4d4", "#8a8a8a"
ANSI_COLORS = ["#5c5c5c", "#f14c4c", "#23d18b", "#e5e510", "#3b8eea", "#d670d6", "#29b8db", "#e5e5e5",   # 30-37
               "#767676", "#f14c4c", "#23d18b", "#f5f543", "#3b8eea", "#d670d6", "#29b8db", "#ffffff"]   # 90-97
SOLARIS_CLI = _HERE / "Solaris"
STATE_TEXT = {"built": "built", "outdated": "out of date", "notbuilt": "not built", "nosol": "root file only",
              "unknown": "?", "ondaq": "on DAQ", "incomplete": "incomplete"}
STATE_COLOR = {"built": "#2e7d32", "outdated": "#e65100", "notbuilt": "#757575", "nosol": "#1565c0",
               "unknown": "#757575", "ondaq": "#6a1b9a", "incomplete": "#c62828"}
DAQ_EVERY_S = 60                 # the DAQ is listed on Refresh and at most this often by the auto refresh
NEW_RUN = re.compile(r"\[online\] run (\d+) has started")
CALI_WROTE = re.compile(r"ClassCali: wrote (\S+)")
CALI_STEPS = (("e", "e gain"), ("xfxn", "xf-xn"), ("xfxne", "xf+xn = e"), ("x", "x-scale"))
CALI_FILES = {"e": "correction_e_<source>.dat", "xfxn": "correction_xf_xn.dat", "xfxne": "correction_xfxn_e.dat",
              "x": "correction_scaleX.dat"}
CALI_REDO_HINT = {"e": "threshold=0.02  sigma=3  peaks=1210 1480 1630  tol=0.005",
                  "xfxn": "minE=2  nsigma=2", "xfxne": "nsigma=2.5", "x": "peak=-0.9  threshold=0.3  width=0.04"}


def solaris_cmd(*args):
    return [sys.executable, str(SOLARIS_CLI)] + [str(a) for a in args]


def shown(args):
    """the command as a user would type it: Solaris ... (not the python path)"""
    a = list(args)
    if len(a) >= 2 and a[1] == str(SOLARIS_CLI):
        a = ["Solaris"] + a[2:]
    return " ".join(shlex.quote(x) for x in a)


FIXED_CORR = (("xfxnCorr", "xf-xn", "correction_xf_xn.dat"),
              ("xfxneCorr", "xf+xn = e", "correction_xfxn_e.dat"),
              ("xScaleCorr", "x-scale", "correction_scaleX.dat"))
FIXED_FLAG = {"xfxnCorr": "xfxn", "xfxneCorr": "xfxne", "xScaleCorr": "xscale"}
# the Hist. Settings tab: analysis.jsonc monitor.ranges, one row each (key, label, what)
RANGE_ROWS = (("rawE", "rawE", "e, xf, xn [ch]"), ("eCal", "eCal", "MeV, E-z"), ("rdtE", "rdtE", "recoil E (raw)"),
              ("rdtDE", "rdtDE", "recoil dE"), ("thetaCM", "thetaCM", "deg"),
              ("coinTime", "coinTime", "t_recoil - t_e [ns]"), ("ex", "ex", "Ex: bin keV, MeV"),
              ("q", "q", "Q = Q0 - Ex: bin keV, MeV"))
BAD_STYLE = "background: #ffcdd2"


def fmt_num(v):
    """a number as typed: 3000, -0.5, 0.025"""
    return f"{float(v):.10g}"


class NumEdit(QtWidgets.QLineEdit):
    """a number field showing the number as it is (no trailing zeros); value() = None when it is not one"""

    def __init__(self, width=70, parent=None):
        super().__init__(parent)
        self.setMaximumWidth(width)
        self.setAlignment(QtCore.Qt.AlignmentFlag.AlignRight)

    def value(self):
        try:
            v = float(self.text())
        except ValueError:
            return None
        return v if v == v and abs(v) != float("inf") else None

    def setValue(self, v):
        self.setText(fmt_num(v))

    def mark(self, ok):
        self.setStyleSheet("" if ok else BAD_STYLE)


GATE_BOX_W = 110                 # the Gates boxes, one column, one width


class PairEdit(QtWidgets.QLineEdit):
    """two numbers in one field, "min, max"; value() = [min, max] with min < max, or None"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setAlignment(QtCore.Qt.AlignmentFlag.AlignRight)
        self.setPlaceholderText("min, max")

    def value(self):
        parts = self.text().replace(",", " ").split()
        try:
            a, b = (float(p) for p in parts)
        except ValueError:                           # not two numbers
            return None
        return [a, b] if a < b else None

    def setValue(self, v):
        self.setText(", ".join(fmt_num(x) for x in v))

    def mark(self, ok):
        self.setStyleSheet("" if ok else BAD_STYLE)


def array_det_ids(work):
    """the array detIDs (the e slots mapped in working/Mapping.h), or None when it cannot be read"""
    try:
        code = (Path(work) / "Mapping.h").read_text()
    except OSError:
        return None
    code = re.sub(r"/\*.*?\*/", "", re.sub(r"//[^\n]*", "", code), flags=re.S)
    names = re.search(r"detTypeName[^=]*=\s*\{([^}]*)\}", code)
    maxes = re.search(r"detMaxID[^=]*=\s*\{([^}]*)\}", code)
    m = re.search(r"\bmap\s*=\s*\{", code)
    if not (names and maxes and m):
        return None
    names = re.findall(r'"([^"]*)"', names.group(1))
    maxes = [int(v) for v in re.findall(r"-?\d+", maxes.group(1))]
    if "e" not in names or len(names) != len(maxes):
        return None
    k = names.index("e")
    lo, hi = (0 if k == 0 else maxes[k - 1]), maxes[k]
    depth, i = 1, m.end()
    while i < len(code) and depth:
        depth += {"{": 1, "}": -1}.get(code[i], 0)
        i += 1
    return sorted({d - lo for d in (int(v) for v in re.findall(r"-?\d+", code[m.end():i - 1])) if lo <= d < hi})


def id_list_text(ids):
    """[0, 1, 2, 5] -> "0-2, 5\""""
    out, ids = [], sorted(ids)
    i = 0
    while i < len(ids):
        j = i
        while j + 1 < len(ids) and ids[j + 1] == ids[j] + 1:
            j += 1
        out.append(str(ids[i]) if i == j else f"{ids[i]}-{ids[j]}")
        i = j + 1
    return ", ".join(out)


def correction_tags(work, stem):
    """the <tag> of each working/correction_<stem>_<tag>.dat"""
    out = []
    for f in sorted(Path(work).glob(f"correction_{stem}_*.dat")):
        out.append(f.name[len(f"correction_{stem}_"):-4])
    return out


def cut_objects(work):
    """the recoil cut specs in working/*.root: "file.root:name" for each TCutG and TObjArray of TCutG (the
    TObjArray "cutList": "file.root")"""
    try:
        import uproot
    except ImportError:
        return []
    out = []
    for f in sorted(Path(work).glob("*.root")):
        try:
            r = uproot.open(f)
            names = r.classnames(recursive=False)
        except Exception:                            # noqa: BLE001  not a ROOT file we can read: skipped
            continue
        with r:
            for key, cls in names.items():
                name = key.split(";")[0]
                if cls == "TObjArray" and not _holds_cutg(r, key):
                    continue                         # other data (DWBA.root's TGraphs, transfer.root's TF1s)
                if cls in ("TCutG", "TObjArray"):
                    spec = f.name if name == "cutList" and cls == "TObjArray" else f"{f.name}:{name}"
                    if spec not in out:
                        out.append(spec)
    return out


def _holds_cutg(r, key):
    """a TObjArray of TCutG (a recoil cut list), from an open uproot file"""
    try:
        return any(x is not None and "TCutG" in type(x).__name__ for x in r[key])
    except Exception:                                # noqa: BLE001  unreadable: not offered
        return False


def same_cut(a, b):
    """two recoilCuts values naming the same cut ("x.root" = "x.root:cutList")"""
    norm = lambda v: v[:-len(":cutList")] if v and v.endswith(":cutList") else v   # noqa: E731
    return norm(a) == norm(b)


#================================================================ a command and its output
class CommandLog(QtWidgets.QWidget):
    """Runs one command at a time (QProcess, stdout+stderr merged) in its own process group, shows its
    output live. interactive: stdin stays open and a command line sends text to it (ROOT's prompt)."""
    line = QtCore.pyqtSignal(str)
    done = QtCore.pyqtSignal(int)

    def __init__(self, repo, interactive=False, parent=None):
        super().__init__(parent)
        self.repo = Path(repo)
        self.interactive = interactive
        self.log = QtWidgets.QPlainTextEdit(readOnly=True)
        self.log.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont))
        self.log.setMaximumBlockCount(20000)
        self.log.setStyleSheet(f"QPlainTextEdit {{ background: {TERM_BG}; color: {TERM_FG}; }}")
        self._fmt = self._plain_format()             # the colour state of the output (ANSI SGR)
        self._esc = ""                               # an escape sequence cut by a read
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.log)
        row = QtWidgets.QHBoxLayout()
        if interactive:
            self.input = QtWidgets.QLineEdit(placeholderText="ROOT command, e.g. raw()  excite()  ez()  rdt(true)  Plot()")
            self.input.returnPressed.connect(self.send_input)
            self.send = QtWidgets.QPushButton("Send")
            self.send.clicked.connect(self.send_input)
            row.addWidget(QtWidgets.QLabel("root >"))
            row.addWidget(self.input, 1)
            row.addWidget(self.send)
        else:
            row.addStretch(1)
        self.clear = QtWidgets.QPushButton("Clear")
        self.clear.clicked.connect(self.log.clear)
        self.stopBtn = QtWidgets.QPushButton("Stop")
        self.stopBtn.clicked.connect(self.stop)
        row.addWidget(self.clear)
        row.addWidget(self.stopBtn)
        lay.addLayout(row)
        self.proc = None
        self._buf = ""
        self._stopping = False
        self._killTimer = QtCore.QTimer(self, singleShot=True)
        self._killTimer.timeout.connect(self._kill_group)
        self._update_buttons()

    def running(self):
        return self.proc is not None and self.proc.state() != QtCore.QProcess.ProcessState.NotRunning

    def start(self, args, cwd=None):
        if self.running():
            return False
        if self.proc is not None:
            self.proc.deleteLater()
        self._buf = ""
        self._esc = ""
        self._fmt = self._plain_format()
        self._stopping = False
        self.proc = QtCore.QProcess(self)
        self.proc.setProcessChannelMode(QtCore.QProcess.ProcessChannelMode.MergedChannels)
        env = QtCore.QProcessEnvironment.systemEnvironment()
        env.insert("SOLARISANADIR", str(self.repo))
        env.remove("NO_COLOR")
        env.insert("SOLARIS_COLOR", "1")             # the Solaris CLI colours its output for this log too
        env.insert("PYTHONUNBUFFERED", "1")
        self.proc.setProcessEnvironment(env)
        self.proc.setWorkingDirectory(str(cwd or self.repo))
        self.proc.readyReadStandardOutput.connect(self._read)
        self.proc.finished.connect(self._finished)
        self.proc.errorOccurred.connect(self._error)
        self.append(f"$ {shown(args)}\n")
        # own process group (setsid before exec), so Stop can end ROOT and SolBuilder too
        wrap = ["-c", "import os, sys; os.setsid(); os.execvp(sys.argv[1], sys.argv[1:])", *map(str, args)]
        self.proc.start(sys.executable, wrap)
        self._update_buttons()
        return True

    def send_input(self, text=None):
        if text is None or isinstance(text, bool):
            text = self.input.text()
            self.input.clear()
        if not self.running():
            self.append("[nothing running: Process or Calibrate first]\n")
            return
        self.append(f"root > {text}\n")
        self.proc.write((text + "\n").encode())

    def stop(self):
        if not self.running() or self._stopping:
            return
        self._stopping = True
        if self.interactive:
            self.append("\n[stopping: .q]\n")
            self.proc.write(b".q\n")
            self._killTimer.start(4000)
        else:
            self.append("\n[stopping]\n")
            self._kill_group(signal.SIGTERM)
            self._killTimer.start(3000)

    def _kill_group(self, sig=signal.SIGKILL):
        if not self.running():
            return
        pid = int(self.proc.processId())
        try:
            os.killpg(pid, sig if isinstance(sig, int) else signal.SIGKILL)
        except (ProcessLookupError, PermissionError, OSError):
            self.proc.kill()

    @staticmethod
    def _plain_format():
        f = QtGui.QTextCharFormat()
        f.setForeground(QtGui.QColor(TERM_FG))
        return f

    def _sgr(self, params):
        """apply an ANSI SGR (ESC[...m) to the current format"""
        codes = [int(c) if c.isdigit() else 0 for c in params.split(";")] if params else [0]
        i = 0
        while i < len(codes):
            c = codes[i]
            if c == 0:
                self._fmt = self._plain_format()
            elif c == 1:
                self._fmt.setFontWeight(QtGui.QFont.Weight.Bold)
            elif c == 2:
                self._fmt.setForeground(QtGui.QColor(TERM_DIM))
            elif c == 22:
                self._fmt.setFontWeight(QtGui.QFont.Weight.Normal)
            elif c == 3:
                self._fmt.setFontItalic(True)
            elif c == 23:
                self._fmt.setFontItalic(False)
            elif c == 4:
                self._fmt.setFontUnderline(True)
            elif c == 24:
                self._fmt.setFontUnderline(False)
            elif 30 <= c <= 37 or 90 <= c <= 97:
                self._fmt.setForeground(QtGui.QColor(ANSI_COLORS[c - 30 if c < 90 else c - 82]))
            elif c == 39:
                self._fmt.setForeground(QtGui.QColor(TERM_FG))
            elif 40 <= c <= 47 or 100 <= c <= 107:
                self._fmt.setBackground(QtGui.QColor(ANSI_COLORS[c - 40 if c < 100 else c - 92]))
            elif c == 49:
                self._fmt.clearBackground()
            elif c in (38, 48) and i + 2 < len(codes) and codes[i + 1] == 5:      # 256 colours: the basic 16
                n = codes[i + 2]
                if n < 16:
                    col = QtGui.QColor(ANSI_COLORS[n])
                    self._fmt.setForeground(col) if c == 38 else self._fmt.setBackground(col)
                i += 2
            i += 1

    def _insert(self, text, fmt):
        cur = self.log.textCursor()
        cur.movePosition(QtGui.QTextCursor.MoveOperation.End)
        cur.insertText(text, fmt)
        self.log.setTextCursor(cur)
        self.log.ensureCursorVisible()

    def append(self, text):
        """the panel's own lines (the command, [exit ..]): dim, outside the output's colours"""
        f = self._plain_format()
        f.setForeground(QtGui.QColor(TERM_DIM if not text.startswith("$ ") else "#29b8db"))
        self._insert(text, f)

    def _read(self):
        raw = self._esc + bytes(self.proc.readAllStandardOutput()).decode(errors="replace")
        m = ESC_TAIL.search(raw)
        self._esc, raw = (raw[m.start():], raw[:m.start()]) if m else ("", raw)
        raw = raw.replace("\r\n", "\n").replace("\r", "\n")
        pos = 0
        for m in ESC_SEQ.finditer(raw):
            if m.start() > pos:
                self._insert(raw[pos:m.start()], self._fmt)
            if m.group(2) == "m":
                self._sgr(m.group(1))
            pos = m.end()
        if pos < len(raw):
            self._insert(raw[pos:], self._fmt)
        text = ESC_SEQ.sub("", raw)
        self._buf += text
        *lines, self._buf = self._buf.split("\n")
        for ln in lines:
            self.line.emit(ln)

    def _finished(self, code, status):
        self._killTimer.stop()
        self._read()
        if self._buf:
            self.line.emit(self._buf)
            self._buf = ""
        ok = status == QtCore.QProcess.ExitStatus.NormalExit
        self.append(f"[exit {code if ok else 'stopped'}]\n\n")
        self._update_buttons()
        self.done.emit(code if ok else -1)

    def _error(self, err):
        if err == QtCore.QProcess.ProcessError.FailedToStart:
            self.append(f"[could not start: {self.proc.errorString()}]\n")
            self._update_buttons()
            self.done.emit(-1)

    def _update_buttons(self):
        r = self.running()
        self.stopBtn.setEnabled(r)
        if self.interactive:
            self.send.setEnabled(r)


#================================================================ the run table, filled in a thread
class TableWorker(QtCore.QThread):
    """the run table off the GUI thread. daq: None = list the DAQ now (ssh), else the last daq_status() to reuse"""
    ready = QtCore.pyqtSignal(list, str, object)

    def __init__(self, repo, window, trace, daq=None, parent=None):
        super().__init__(parent)
        self.repo, self.window, self.trace, self.daq = Path(repo), window, trace, daq

    def run(self):
        daq = self.daq
        try:
            if daq is None:
                daq = pipeline.daq_status(self.repo)
            remote = daq["runs"] if daq.get("state") == "ok" else None
            exe = self.repo / "armory" / "SolBuilder"
            name = pipeline.experiment(self.repo)
            rows = pipeline.run_table(self.repo, exe, name, self.window, self.trace, remote) if exe.is_file() else \
                [dict(r, state="unknown" if r["state"] not in ("ondaq", "incomplete") else r["state"],
                      why=r["why"] or "SolBuilder not built (Build makes it)")
                 for r in pipeline.run_table(self.repo, Path("/nonexistent"), name, self.window, self.trace, remote)]
            self.ready.emit(rows, "", daq)
        except Exception as e:                       # noqa: BLE001  shown in the panel
            self.ready.emit([], str(e), daq)


#================================================================ daq.jsonc
def cut_object_name(name):
    """the object a new cut NAME is saved as: 17N -> cut_17N (as rdtcut.cut_name, which imports matplotlib)"""
    return "cut_" + (re.sub(r"[^A-Za-z0-9.]+", "_", name).strip("_").replace(".", "p") or "x")


class NewCutDialog(QtWidgets.QDialog):
    """+ New recoil cut: the name, the file in working/ (its object cut_<name>), the runs to draw on"""

    def __init__(self, panel):
        super().__init__(panel)
        self.panel = panel
        self.setWindowTitle("New recoil cut")
        self.setMinimumWidth(460)
        lay = QtWidgets.QFormLayout(self)
        self.nameEdit = QtWidgets.QLineEdit(placeholderText="any, e.g. 17N_tight")
        self.fileBox = QtWidgets.QComboBox()
        self.fileBox.setEditable(True)
        self._specs = set(cut_objects(panel.work))
        self._cutFiles = {sp.split(":")[0] for sp in self._specs}       # files holding cuts (not DWBA.root, ...)
        self.fileBox.addItems(sorted(self._cutFiles | {"rdtCuts.root"}))
        self.fileBox.setCurrentText("rdtCuts.root")
        self.fileBox.setToolTip("the files in working/ that hold recoil cuts, or type a new name (made when saved)")
        self.savedAs = QtWidgets.QLabel()
        self.savedAs.setStyleSheet("color: gray")
        self.runsEdit = QtWidgets.QLineEdit(panel.runsEdit.text(), placeholderText="42-45, @group")
        self.runsEdit.setToolTip("the runs to draw on (built first when missing or out of date)")
        self.msg = QtWidgets.QLabel()
        self.msg.setWordWrap(True)
        lay.addRow("Name", self.nameEdit)
        lay.addRow("File", self.fileBox)
        lay.addRow("", self.savedAs)
        lay.addRow("Runs", self.runsEdit)
        lay.addRow("", self.msg)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok
                                        | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        self.okBtn = bb.button(QtWidgets.QDialogButtonBox.StandardButton.Ok)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addRow(bb)
        for w in (self.nameEdit, self.runsEdit):
            w.textChanged.connect(self._update)
        self.fileBox.currentTextChanged.connect(self._update)
        self._update()

    def name(self):
        return self.nameEdit.text().strip()

    def file(self):
        return self.fileBox.currentText().strip()

    def runs(self):
        return self.runsEdit.text().strip()

    def problem(self):
        """why it cannot go on, or "" """
        n = self.name()
        if not n:
            return "give the cut a name"
        if '"' in n:
            return "a name without quotes"
        if n in self.panel.recoilCuts:
            return f"\"{n}\" is a cut already: select its row and press Edit…"
        f = self.file()
        if not f.endswith(".root") or ":" in f or '"' in f or len(f) <= 5:
            return "the file: a name ending in .root (no : or quotes)"
        if not self.runs():
            return "give the runs to draw on"
        return ""

    def _update(self, *a):
        obj = cut_object_name(self.name() or "name")
        f = self.file()
        spec = f"{f}:{obj}"
        self.savedAs.setText(f"→ saved as {spec}")
        why = self.problem()
        note = ""
        if not why and spec in self._specs:
            note = f"{spec} exists: it is opened for editing (Save keeps the old one as {obj}_prev)"
        elif not why and not (Path(self.panel.work) / f).is_file():
            note = f"working/{f} is made when the cut is saved"
        elif not why and f not in self._cutFiles:
            note = f"<span style='color:#e65100'>working/{f} holds no cuts (other data?): the cut is added to it</span>"
        self.msg.setText(f"<span style='color:#c62828'>{why}</span>" if why else note)
        self.okBtn.setEnabled(not why)
        self.okBtn.setText("Draw…")


def spec_file(spec):
    """the file of a recoilCuts value ("x.root:obj" or "x.root" -> "x.root"), None for none"""
    if not spec or ".root" not in spec:
        return None
    k = spec.rfind(":")
    return spec[:k] if k > spec.find(".root") else spec


class EditCutDialog(QtWidgets.QDialog):
    """Edit… a recoil cut: rename it, move it to another file (its object copied there), Rename file… (every cut
    in that file follows), Edit vertices… (the cut window; on the new file when it was changed). A none or
    missing cut: Draw… instead (a new one in the file chosen). result: "apply" or "vertices"."""

    def __init__(self, panel, name):
        super().__init__(panel)
        self.panel, self.cut = panel, name
        self.spec = panel.recoilCuts[name]
        self.found = self.spec != "none" and panel.cut_found(self.spec)
        self.result_action = None
        self.setWindowTitle(f"Edit recoil cut \"{name}\"")
        self.setMinimumWidth(520)
        lay = QtWidgets.QFormLayout(self)
        self.nameEdit = QtWidgets.QLineEdit(name)
        self.nameEdit.setToolTip("rename this cut (its object stays the same)")
        cutLabel = QtWidgets.QLabel(panel.cut_text(self.spec) + ("" if self.found or self.spec == "none"
                                                                 else "   (not found)"))
        cutLabel.setStyleSheet("" if self.found or self.spec == "none" else "color: #c62828")
        self.fileBox = QtWidgets.QComboBox()
        self.fileBox.setEditable(True)
        specs = set(cut_objects(panel.work))
        self._specs = specs
        files = {sp.split(":")[0] for sp in specs} | {"rdtCuts.root"}
        cur = spec_file(self.spec)
        if cur:
            files.add(cur)
        self.fileBox.addItems(sorted(files))
        self.fileBox.setCurrentText(cur or "rdtCuts.root")
        self.fileBox.setToolTip("another file: this cut is copied there (the original stays); type a new name to make one")
        self.renameFileBtn = QtWidgets.QPushButton("Rename file…")
        self.renameFileBtn.setToolTip("rename the file itself: every cut in it follows")
        self.renameFileBtn.setEnabled(bool(cur) and (Path(panel.work) / cur).is_file())
        self.renameFileBtn.clicked.connect(self.rename_file)
        fr = QtWidgets.QHBoxLayout()
        fr.addWidget(self.fileBox, 1)
        fr.addWidget(self.renameFileBtn)
        self.target = QtWidgets.QLabel()
        self.target.setStyleSheet("color: gray")
        self.target.setWordWrap(True)
        self.runsEdit = QtWidgets.QLineEdit(panel.runsEdit.text(), placeholderText="42-45, @group")
        self.runsEdit.setToolTip("the runs to draw on (only for the cut window)")
        self.msg = QtWidgets.QLabel()
        self.msg.setWordWrap(True)
        lay.addRow("Name", self.nameEdit)
        lay.addRow("Cut", cutLabel)
        lay.addRow("File", fr)
        lay.addRow("", self.target)
        lay.addRow("Runs", self.runsEdit)
        lay.addRow("", self.msg)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        self.applyBtn = bb.addButton("Apply", QtWidgets.QDialogButtonBox.ButtonRole.AcceptRole)
        self.applyBtn.setToolTip("rename / move now, no drawing")
        self.vertBtn = bb.addButton("Edit vertices…" if self.found else "Draw…",
                                    QtWidgets.QDialogButtonBox.ButtonRole.ActionRole)
        self.vertBtn.setToolTip("the cut window on this cut (saved to the file above)" if self.found else
                                "nothing to start from: draw a new cut, saved to the file above")
        self.applyBtn.clicked.connect(lambda: self._done("apply"))
        self.vertBtn.clicked.connect(lambda: self._done("vertices"))
        bb.rejected.connect(self.reject)
        lay.addRow(bb)
        for w in (self.nameEdit, self.runsEdit):
            w.textChanged.connect(self._update)
        self.fileBox.currentTextChanged.connect(self._update)
        self._update()

    def name(self):
        return self.nameEdit.text().strip()

    def file(self):
        return self.fileBox.currentText().strip()

    def runs(self):
        return self.runsEdit.text().strip()

    def moved(self):
        """the file was changed (a found cut: copied there)"""
        return self.file() != (spec_file(self.spec) or "")

    def new_spec(self):
        """where the cut is after Apply: the same object, or (moved) <file>:cut_<name> (when that object exists
        already, it is used as it is)"""
        if not self.moved():
            return self.spec
        return f"{self.file()}:{cut_object_name(self.name() or self.cut)}"

    def problem(self, vertices=False):
        n = self.name()
        if not n:
            return "give the cut a name"
        if '"' in n:
            return "a name without quotes"
        if n != self.cut and n in self.panel.recoilCuts:
            return f"\"{n}\" is another cut already"
        f = self.file()
        if not f.endswith(".root") or ":" in f or '"' in f or len(f) <= 5:
            return "the file: a name ending in .root (no : or quotes)"
        if vertices and not self.runs():
            return "give the runs to draw on"
        if not vertices and self.moved() and not self.found and self.new_spec() not in self._specs:
            return "nothing to copy (no cut yet): Draw… makes one in that file"
        return ""

    def _update(self, *a):
        why = self.problem()
        ns = self.new_spec()
        if self.moved() and self.found:
            t = (f"→ uses {ns} (already there)" if ns in self._specs else
                 f"→ copied to {ns}; {self.panel.cut_text(self.spec)} stays")
        elif self.moved():
            t = f"→ {ns}" + ("" if ns in self._specs else " (made by Draw…)")
        else:
            t = ""
        self.target.setText(t)
        self.msg.setText(f"<span style='color:#c62828'>{why}</span>" if why else "")
        self.applyBtn.setEnabled(not why and (self.name() != self.cut or self.moved()))
        self.vertBtn.setEnabled(not self.problem(vertices=True))

    def _done(self, action):
        why = self.problem(vertices=action == "vertices")
        if why:
            self.msg.setText(f"<span style='color:#c62828'>{why}</span>")
            return
        self.result_action = action
        self.accept()

    def rename_file(self):
        old = spec_file(self.spec)
        if self.panel.rename_cut_file_dialog(old):
            self.spec = self.panel.recoilCuts.get(self.cut, self.spec)
            new = spec_file(self.spec)
            self.fileBox.blockSignals(True)
            i = self.fileBox.findText(old)
            if i >= 0:
                self.fileBox.removeItem(i)
            self.fileBox.addItem(new)
            self.fileBox.setCurrentText(new)
            self.fileBox.blockSignals(False)
            self._specs = set(cut_objects(self.panel.work))
            self._update()


class RenameFileDialog(QtWidgets.QDialog):
    """Rename a cut file in working/: every cut in it follows (analysis.jsonc, one save)"""

    def __init__(self, panel, old):
        super().__init__(panel)
        self.panel, self.old = panel, old
        self.setWindowTitle(f"Rename working/{old}")
        lay = QtWidgets.QFormLayout(self)
        self.edit = QtWidgets.QLineEdit(old)
        users = [n for n, sp in panel.recoilCuts.items() if spec_file(sp) == old]
        lay.addRow("to", self.edit)
        lay.addRow("used by", QtWidgets.QLabel(", ".join(users) + ("  (all updated)" if users else "") or "no cut"))
        note = QtWidgets.QLabel("Another experiment branch whose analysis.jsonc names the old file will show it "
                                "as not found (red; the Monitor skips it).")
        note.setWordWrap(True)
        note.setStyleSheet("color: gray")
        lay.addRow("", note)
        self.msg = QtWidgets.QLabel()
        lay.addRow("", self.msg)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        self.okBtn = bb.addButton("Rename", QtWidgets.QDialogButtonBox.ButtonRole.AcceptRole)
        self.okBtn.clicked.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addRow(bb)
        self.edit.textChanged.connect(self._update)
        self._update()

    def new(self):
        return self.edit.text().strip()

    def problem(self):
        n = self.new()
        if n == self.old:
            return "a new name"
        if not n.endswith(".root") or "/" in n or ":" in n or '"' in n or len(n) <= 5:
            return "a file name ending in .root (no / : or quotes)"
        if (Path(self.panel.work) / n).exists():
            return f"working/{n} exists already"
        return ""

    def _update(self, *a):
        why = self.problem()
        self.msg.setText(f"<span style='color:#c62828'>{why}</span>" if why else "")
        self.okBtn.setEnabled(not why)


class DaqDialog(QtWidgets.QDialog):
    """daqHost and daqRawDataPath of daq.jsonc. Test lists the DAQ with the values typed (nothing copied);
    Save writes only the two values (daqconf.save: comments kept)."""

    def __init__(self, repo, exp_name, parent=None):
        super().__init__(parent)
        self.repo, self.exp = Path(repo), exp_name
        self.setWindowTitle("daq.jsonc: where the runs are downloaded from")
        try:
            conf = daqconf.load(self.repo) or {"daqHost": "", "daqRawDataPath": "/mnt/data0/{expName}/"}
        except (OSError, ValueError) as e:
            conf = {"daqHost": "", "daqRawDataPath": "/mnt/data0/{expName}/"}
            QtCore.QTimer.singleShot(0, lambda: self.result.setText(f"<span style='color:#c62828'>{e}</span>"))
        lay = QtWidgets.QFormLayout(self)
        self.host = QtWidgets.QLineEdit(conf["daqHost"], placeholderText="empty = no download (the DAQ machine's clone)")
        self.host.setToolTip("ssh target, e.g. Solaris@solarisdaq; ssh key login (ssh-copy-id), never a password")
        self.path = QtWidgets.QLineEdit(conf["daqRawDataPath"])
        self.path.setToolTip("the DAQ's rawDataPath; {expName} = the experiment")
        self.preview = QtWidgets.QLabel()
        self.result = QtWidgets.QLabel()
        self.result.setWordWrap(True)
        self.result.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addRow("daqHost", self.host)
        lay.addRow("daqRawDataPath", self.path)
        lay.addRow("folder", self.preview)
        lay.addRow("", self.result)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Save
                                        | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        self.testBtn = bb.addButton("Test", QtWidgets.QDialogButtonBox.ButtonRole.ActionRole)
        self.testBtn.setToolTip("list the DAQ folder with these values (ssh key login, 3 s connect timeout)")
        self.testBtn.clicked.connect(self.test)
        bb.accepted.connect(self.save)
        bb.rejected.connect(self.reject)
        lay.addRow(bb)
        self.host.textChanged.connect(self._preview)
        self.path.textChanged.connect(self._preview)
        self._preview()
        self.resize(640, self.sizeHint().height())

    def _preview(self):
        host, path = self.host.text().strip(), self.path.text().strip()
        if not host:
            self.preview.setText("<i>no daqHost: no download, the local data_raw is used</i>")
        elif "{expName}" not in path:
            self.preview.setText("<span style='color:#c62828'>needs {expName}</span>")
        else:
            self.preview.setText(f"<code>{host}:{daqconf.remote_dir({'daqRawDataPath': path}, self.exp)}</code>")

    def test(self):
        host, path = self.host.text().strip(), self.path.text().strip()
        if not host or "{expName}" not in path:
            self.result.setText("give a daqHost and a path with {expName}")
            return
        remote = daqconf.remote_dir({"daqRawDataPath": path}, self.exp)
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            runs, err = pipeline.remote_list(host, remote, self.exp)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        if err:
            hint = " &nbsp;(set up the key: <code>ssh-copy-id " + host + "</code>)" if "ermission denied" in err else ""
            self.result.setText(f"<span style='color:#c62828'>{err}</span>{hint}")
        else:
            rr = sorted(runs)
            self.result.setText(f"<span style='color:#2e7d32'>reachable: {len(rr)} run(s)"
                                + (f", {runspec.range_string(rr)}" if rr else "") + "</span>")

    def save(self):
        try:
            daqconf.save(self.repo, self.host.text(), self.path.text())
        except (OSError, ValueError) as e:
            self.result.setText(f"<span style='color:#c62828'>not saved: {e}</span>")
            return
        self.accept()


#================================================================ the panel
class AnalysisPanel(QtWidgets.QMainWindow):
    COLS = ["Run", "Files", "Size", "Min", "Start", "State", "Comment", "Groups"]
    GROUPS = 7
    GCOLS = ["Name", "Runs", "#", "Min", "Comment"]
    NEW_ROW = "(new group…)"

    def __init__(self, repo):
        super().__init__()
        self.repo = Path(repo)
        self.work = self.repo / "working"
        self._worker = None
        self._daq = None             # the last pipeline.daq_status(), shown in the DAQ line and reused by the table
        self._daqAt = None           # time.monotonic() of that listing
        self._loading = True
        self._followRestart = None
        self.conf = anaconf.defaults()
        self.groups = []             # [{"name", "runs", "comment", ("_was": the name in the file)}]
        self._minutes = {}           # {run: minutes} of the run table
        self._confPath = anaconf.path_in(self.repo)
        self._diskText = None        # analysis.jsonc as last read or written by the panel
        self._savedConf = None       # the values that text holds; save only when the panel's differ
        self._confBad = False        # the file does not load: the panel does not write it until it is fixed
        self.setWindowTitle("Solaris analysis")
        self.resize(1250, 1500)
        self._build_ui()
        self._loading = False
        self._reload_conf(first=True)
        #--- an edit of analysis.jsonc while the panel is open: reloaded (the file wins, never overwritten)
        self._watch = QtCore.QFileSystemWatcher(self)
        self._watch.fileChanged.connect(lambda *_: self._fileTimer.start())
        self._watch.directoryChanged.connect(lambda *_: self._fileTimer.start())
        self._fileTimer = QtCore.QTimer(self, singleShot=True, interval=300)
        self._fileTimer.timeout.connect(self._file_changed)
        self._watch_paths()
        self.refresh()
        self._auto = QtCore.QTimer(self, interval=20000)
        self._auto.timeout.connect(self._auto_refresh)
        self._auto.start()

    #---------------------------------------------------------- layout
    def _build_ui(self):
        central = QtWidgets.QWidget()
        self.setCentralWidget(central)
        top = QtWidgets.QVBoxLayout(central)
        self.header = QtWidgets.QLabel()
        self.header.setTextFormat(QtCore.Qt.TextFormat.RichText)
        self.header.setWordWrap(True)
        top.addWidget(self.header)
        dr = QtWidgets.QHBoxLayout()
        self.daqLabel = QtWidgets.QLabel()           # daq.jsonc as it is, read only, and the DAQ's state
        self.daqLabel.setTextFormat(QtCore.Qt.TextFormat.RichText)
        self.daqLabel.setWordWrap(True)
        self.daqLabel.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        dr.addWidget(self.daqLabel, 1)
        self.daqEditBtn = QtWidgets.QPushButton("Edit…")
        self.daqEditBtn.setToolTip("set daqHost / daqRawDataPath in daq.jsonc (this clone only, git-ignored)")
        self.daqEditBtn.clicked.connect(self.edit_daq)
        dr.addWidget(self.daqEditBtn, 0, QtCore.Qt.AlignmentFlag.AlignTop)
        top.addLayout(dr)

        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        top.addWidget(split, 1)
        upper = QtWidgets.QWidget()
        hl = QtWidgets.QHBoxLayout(upper)
        hl.setContentsMargins(0, 0, 0, 0)
        split.addWidget(upper)

        #--- runs
        runBox = QtWidgets.QGroupBox("Runs")
        rl = QtWidgets.QVBoxLayout(runBox)
        self.table = QtWidgets.QTableWidget(0, len(self.COLS))
        self.table.setHorizontalHeaderLabels(self.COLS)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemSelectionChanged.connect(self._selection_to_text)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        rsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        rsplit.addWidget(self.table)
        #--- run groups
        gw = QtWidgets.QWidget()
        gl = QtWidgets.QVBoxLayout(gw)
        gl.setContentsMargins(0, 4, 0, 0)
        gl.addWidget(QtWidgets.QLabel("<b>Run groups</b> <small>(double-click to edit; click = pick its runs; "
                                      "runs: 42, 40-45, !45 = leave out)</small>"))
        self.gtable = QtWidgets.QTableWidget(0, len(self.GCOLS))
        self.gtable.setHorizontalHeaderLabels(self.GCOLS)
        self.gtable.verticalHeader().setVisible(False)
        self.gtable.horizontalHeader().setStretchLastSection(True)
        self.gtable.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.gtable.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.SingleSelection)
        self.gtable.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.DoubleClicked
                                    | QtWidgets.QAbstractItemView.EditTrigger.EditKeyPressed)
        self.gtable.itemChanged.connect(self._group_edited)
        self.gtable.cellClicked.connect(self._group_clicked)
        self.gtable.setContextMenuPolicy(QtCore.Qt.ContextMenuPolicy.CustomContextMenu)
        self.gtable.customContextMenuRequested.connect(self._group_menu)
        gl.addWidget(self.gtable, 1)
        gb = QtWidgets.QHBoxLayout()
        self.gNewBtn = QtWidgets.QPushButton("+ From selection")
        self.gNewBtn.setToolTip("a new group of the runs selected in the run table")
        self.gNewBtn.clicked.connect(lambda: self.new_group_from_selection())
        self.gDelBtn = QtWidgets.QPushButton("Delete")
        self.gDelBtn.clicked.connect(self.delete_group)
        self.gUpBtn = QtWidgets.QPushButton("▲")
        self.gUpBtn.clicked.connect(lambda: self.move_group(-1))
        self.gDownBtn = QtWidgets.QPushButton("▼")
        self.gDownBtn.clicked.connect(lambda: self.move_group(1))
        for b in (self.gNewBtn, self.gDelBtn, self.gUpBtn, self.gDownBtn):
            gb.addWidget(b)
        gb.addStretch(1)
        gl.addLayout(gb)
        rsplit.addWidget(gw)
        rsplit.setSizes([310, 170])                  # run table, run groups
        rl.addWidget(rsplit, 1)
        r2 = QtWidgets.QHBoxLayout()
        r2.addWidget(QtWidgets.QLabel("Runs:"))
        self.runsEdit = QtWidgets.QLineEdit(placeholderText="42  40-45  42-60,64  last  @group  !45")
        self.runsEdit.editingFinished.connect(self._text_to_selection)
        r2.addWidget(self.runsEdit, 1)
        self.downloadBtn = QtWidgets.QPushButton("Download")
        self.downloadBtn.setToolTip("copy the runs picked from the DAQ, no build (Solaris download RUNS)")
        self.downloadBtn.clicked.connect(self.do_download)
        r2.addWidget(self.downloadBtn)
        self.refreshBtn = QtWidgets.QPushButton("Refresh")
        self.refreshBtn.setToolTip("the local files, and the DAQ listed now")
        self.refreshBtn.clicked.connect(lambda: self.refresh(daq=True))
        r2.addWidget(self.refreshBtn)
        rl.addLayout(r2)
        hl.addWidget(runBox, 3)

        #--- Build, Calibration, Monitor: tabs (Monitor shown first)
        self.sideTabs = QtWidgets.QTabWidget()
        hl.addWidget(self.sideTabs, 2)

        def page(box, stretch=True):
            """a group box as a tab page (no frame title: the tab says it)"""
            box.setTitle("")
            box.setFlat(True)
            w = QtWidgets.QWidget()
            v = QtWidgets.QVBoxLayout(w)
            v.setContentsMargins(4, 4, 4, 4)
            v.addWidget(box, 0 if stretch else 1)
            if stretch:
                v.addStretch(1)
            return w

        #--- build (compact: the terminal below gets the height)
        bBox = QtWidgets.QGroupBox("Build (SolBuilder)")
        bl = QtWidgets.QGridLayout(bBox)
        bl.setVerticalSpacing(4)
        self.window = QtWidgets.QSpinBox(minimum=-1, maximum=100000, suffix=" ns")
        self.window.setToolTip("event window from the event's first hit; -1 = one hit per event")
        self.trace = QtWidgets.QComboBox()
        self.trace.addItems(anaconf.TRACE_MODES)
        self.trace.setToolTip("traces: none, save, or fit")
        self.threads = QtWidgets.QSpinBox(minimum=0, maximum=512, specialValueText="all cores")
        self.threads.setToolTip("fit threads per run")
        self.jobs = QtWidgets.QSpinBox(minimum=1, maximum=64)
        self.jobs.setToolTip("runs built at the same time")
        self.noDownload = QtWidgets.QCheckBox("no download")
        self.noDownload.setToolTip("use the local .sol files only")
        self.force = QtWidgets.QCheckBox("force build")
        self.force.setToolTip("rebuild even when up to date: Build, Process and Batch (not saved)")
        self.buildBtn = QtWidgets.QPushButton("Build")
        self.buildBtn.setToolTip("build the runs that are missing or out of date (all of them with force build)")
        self.buildBtn.clicked.connect(self.do_build)
        bl.addWidget(QtWidgets.QLabel("Window"), 0, 0)
        bl.addWidget(self.window, 0, 1)
        bl.addWidget(QtWidgets.QLabel("Trace"), 0, 2)
        bl.addWidget(self.trace, 0, 3)
        bl.addWidget(QtWidgets.QLabel("Fit threads"), 1, 0)
        bl.addWidget(self.threads, 1, 1)
        bl.addWidget(QtWidgets.QLabel("Runs at once"), 1, 2)
        bl.addWidget(self.jobs, 1, 3)
        bl.addWidget(self.noDownload, 2, 0, 1, 2)
        bl.addWidget(self.force, 2, 2)
        bl.addWidget(self.buildBtn, 2, 3)
        self.sideTabs.addTab(page(bBox), "Build")

        #--- calibration (array): two sessions in the ROOT tab, driven by the buttons
        #    e gain on alpha-source runs; xf-xn, xf+xn = e, x-scale on any runs (the Runs field picks them)
        cBox = QtWidgets.QGroupBox("Calibration (array)")
        cl = QtWidgets.QGridLayout(cBox)
        cl.setVerticalSpacing(4)
        self.caliSource = QtWidgets.QComboBox()
        for name in anaconf.CALI_SOURCES:
            self.caliSource.addItem(name, name)
        self.caliSource.setToolTip("e gain: the alpha source, its lines are the reference")
        self.caliThr = QtWidgets.QDoubleSpinBox(minimum=0.001, maximum=0.99, decimals=3, singleStep=0.01)
        self.caliThr.setToolTip("e gain: peak search, fraction of the tallest peak")
        self.caliBatch = QtWidgets.QCheckBox("batch (PNG)")
        self.caliBatch.setToolTip("no session: the review PNGs in root_data/cali_<e|xf>_runXXX (build log); nothing written")
        cl.addWidget(QtWidgets.QLabel("Source"), 0, 0)
        cl.addWidget(self.caliSource, 0, 1)
        cl.addWidget(QtWidgets.QLabel("Thr."), 0, 2)
        cl.addWidget(self.caliThr, 0, 3)
        cl.addWidget(self.caliBatch, 0, 4)
        cl.setColumnStretch(1, 1)
        cl.setColumnStretch(3, 1)
        cb = QtWidgets.QHBoxLayout()
        self.caliEBtn = QtWidgets.QPushButton("e gain (alpha runs)")
        self.caliEBtn.setToolTip("the e gain match of the runs picked (alpha source) -> correction_e_<source>.dat")
        self.caliEBtn.clicked.connect(lambda: self.do_cali("e"))
        self.caliXfBtn = QtWidgets.QPushButton("xf-xn, xf+xn=e, x-scale")
        self.caliXfBtn.setToolTip("on the runs picked, any runs -> correction_xf_xn.dat, correction_xfxn_e.dat, "
                                  "correction_scaleX.dat; the energy cut uses the Monitor group's e corr. (none: raw)")
        self.caliXfBtn.clicked.connect(lambda: self.do_cali("xf"))
        cb.addWidget(self.caliEBtn, 2)
        cb.addWidget(self.caliXfBtn, 2)
        cl.addLayout(cb, 1, 0, 1, 5)
        # one row per step: name | Review | Save | the file it writes (Summary under Review)
        rs = QtWidgets.QGridLayout()
        rs.setVerticalSpacing(2)
        rs.setHorizontalSpacing(8)
        rs.addWidget(QtWidgets.QLabel("<b>Review</b>"), 0, 1, QtCore.Qt.AlignmentFlag.AlignHCenter)
        rs.addWidget(QtWidgets.QLabel("<b>Save</b>"), 0, 2, QtCore.Qt.AlignmentFlag.AlignHCenter)
        self.caliShow = {}
        self.caliSave = {}                     # one per step: each step's file is saved on its own
        for row, (key, label) in enumerate(CALI_STEPS, 1):
            rs.addWidget(QtWidgets.QLabel(label), row, 0)
            b = QtWidgets.QPushButton("Review")
            b.setToolTip(f'show("{key}"): the calibrated histograms of this step, every detector')
            b.clicked.connect(lambda _, k=key: self.cali_send(f'show("{k}")'))
            self.caliShow[key] = b
            rs.addWidget(b, row, 1)
            b = QtWidgets.QPushButton("Save")
            b.setToolTip(f'save("{key}", false): this step\'s correction file only ({CALI_FILES[key]}) in '
                         'working/, overwritten (no .prev kept; an old .prev is deleted)')
            b.clicked.connect(lambda _, k=key: self.cali_send(f'save("{k}", false)'))
            self.caliSave[key] = b
            rs.addWidget(b, row, 2)
            f = QtWidgets.QLabel(CALI_FILES[key])       # plain text: <source> is not a tag
            f.setTextFormat(QtCore.Qt.TextFormat.PlainText)
            f.setStyleSheet("color: gray; font-size: small")
            rs.addWidget(f, row, 3)
        self.caliSumBtn = QtWidgets.QPushButton("Summary")
        self.caliSumBtn.clicked.connect(lambda: self.cali_send("summary()"))
        rs.addWidget(self.caliSumBtn, len(CALI_STEPS) + 1, 1)
        rs.setColumnStretch(4, 1)              # the room left goes to the right, the buttons stay narrow
        cl.addLayout(rs, 2, 0, 1, 5)
        rd = QtWidgets.QHBoxLayout()
        rd.addWidget(QtWidgets.QLabel("Det"))
        self.caliDet = QtWidgets.QSpinBox(minimum=0, maximum=999)
        rd.addWidget(self.caliDet)
        self.caliStep = QtWidgets.QComboBox()
        self.caliStep.setToolTip("the step to redo (the later ones are recomputed)")
        rd.addWidget(self.caliStep)
        self.caliOpts = QtWidgets.QLineEdit()
        rd.addWidget(self.caliOpts, 1)
        self.caliRedoBtn = QtWidgets.QPushButton("Redo")
        self.caliRedoBtn.setToolTip("this detector again from this step, with the options (blank = the same settings)")
        self.caliRedoBtn.clicked.connect(self.cali_redo)
        self.caliSkipBtn = QtWidgets.QPushButton("Skip")
        self.caliSkipBtn.setToolTip("not calibrated: the identity is saved for this detector")
        self.caliSkipBtn.clicked.connect(lambda: self.cali_send(f"skip({self.caliDet.value()})"))
        self.caliUnskipBtn = QtWidgets.QPushButton("Unskip")
        self.caliUnskipBtn.clicked.connect(lambda: self.cali_send(f"unskip({self.caliDet.value()})"))
        for w in (self.caliRedoBtn, self.caliSkipBtn, self.caliUnskipBtn):
            w.setMaximumWidth(70)
            rd.addWidget(w)
        cl.addLayout(rd, 3, 0, 1, 5)
        self.caliStep.currentIndexChanged.connect(self._cali_hint)
        self._cali_steps(None)
        self.caliPrompt = [self.caliSumBtn, self.caliRedoBtn, self.caliSkipBtn, self.caliUnskipBtn]
        self.sideTabs.addTab(page(cBox), "Calibration")

        #--- monitor
        mBox = QtWidgets.QGroupBox("Monitor (ROOT)")
        ml = QtWidgets.QGridLayout(mBox)
        ml.setVerticalSpacing(4)
        self.eTag = QtWidgets.QComboBox()
        self.eTag.setToolTip("e gain match correction_e_<tag>.dat; none = raw e")
        ml.addWidget(QtWidgets.QLabel("e corr."), 0, 0)
        ml.addWidget(self.eTag, 0, 1)
        self.fixedCorr = {}
        ml.addWidget(QtWidgets.QLabel("array corr."), 1, 0)
        fr = QtWidgets.QHBoxLayout()                 # side by side
        for key, label, name in FIXED_CORR:
            cb = QtWidgets.QCheckBox(label)
            self.fixedCorr[key] = cb
            fr.addWidget(cb)
        fr.addStretch(1)
        ml.addLayout(fr, 1, 1, 1, 3)
        ml.addWidget(QtWidgets.QLabel("beam"), 2, 0)
        self.beamMid = QtWidgets.QCheckBox("energy at mid-target")
        self.beamMid.setToolTip("beamAtMidTarget: the beam energy at the middle of the target "
                                "(needs the `Solaris stopping` tables). Used from the next Process.")
        ml.addWidget(self.beamMid, 2, 1, 1, 3)
        #--- gates (analysis.jsonc monitor.gates); the Monitor reads them when it starts
        ml.addWidget(QtWidgets.QLabel("<b>Gates</b>"), 3, 0, 1, 4)
        gg = QtWidgets.QGridLayout()
        gg.setContentsMargins(12, 0, 0, 0)
        gg.setVerticalSpacing(2)
        gg.setHorizontalSpacing(14)
        gate_tip = " Used from the next Process (a ROOT session already open keeps its gates)."

        def hint(text):
            lb = QtWidgets.QLabel(text)
            lb.setStyleSheet("color: gray")
            return lb

        def gate_row(row, label, box, unit, what):
            """label | box | unit: every box in one column, the same width; what = its tooltip"""
            gg.addWidget(label if isinstance(label, QtWidgets.QWidget) else QtWidgets.QLabel(label), row, 0)
            box.setFixedWidth(GATE_BOX_W)
            box.setToolTip(what)
            gg.addWidget(box, row, 1)
            gg.addWidget(QtWidgets.QLabel(unit), row, 2)

        self.gateTimeOn = QtWidgets.QCheckBox("time")
        self.gateTimeOn.setToolTip("timeGateOn: recoil-array coincidence window." + gate_tip)
        self.gateTime = PairEdit()
        gate_row(0, self.gateTimeOn, self.gateTime, "ns", "t_recoil - t_e: min, max")
        self.gateECal = PairEdit()
        gate_row(1, "eCal", self.gateECal, "MeV", "array eCal window: min, max")
        self.gateX = NumEdit()
        gate_row(2, "x", self.gateX, "%", "keep |X - 0.5| <= x / 2 (cuts the detector edges), 0 < x <= 1")
        self.gateTheta = NumEdit()
        gate_row(3, "θCM >", self.gateTheta, "deg", "Ex filled above it")
        self.gateSkip = QtWidgets.QLineEdit(placeholderText="e.g. 11, 23")
        gate_row(4, "skip det", self.gateSkip, "", "array detIDs left out")
        self.gateSimple = QtWidgets.QCheckBox("simple hits only (exactly 1 e, 1 xf, 1 xn)")
        gg.addWidget(self.gateSimple, 5, 0, 1, 4)
        gg.setColumnStretch(3, 1)
        for w in (self.gateTime, self.gateECal, self.gateX, self.gateTheta, self.gateSkip, self.gateSimple):
            w.setToolTip((w.toolTip() + " " if w.toolTip() else "") + gate_tip.strip())
        ml.addLayout(gg, 4, 0, 1, 4)
        #--- recoil cuts: a table, name | cut, in order; the first row is the main cut
        self.recoilCuts = {}                         # analysis.jsonc monitor.recoilCuts (name: spec, in order), as edited here
        ml.addWidget(QtWidgets.QLabel("<b>Recoil cuts</b>"), 5, 0, 1, 4)
        self.cutTable = QtWidgets.QTableWidget(0, 2)
        self.cutTable.setHorizontalHeaderLabels(["Name", "Cut"])
        self.cutTable.verticalHeader().setVisible(False)
        self.cutTable.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.cutTable.horizontalHeader().setStretchLastSection(True)
        self.cutTable.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.cutTable.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.SingleSelection)
        self.cutTable.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.DoubleClicked
                                      | QtWidgets.QAbstractItemView.EditTrigger.EditKeyPressed)
        self.cutTable.setToolTip("Cut: the TCutG or TObjArray of TCutG (one per sector) the cut uses; none = no recoil "
                                 "requirement. + New / Edit… make and change cuts; right-click a row for more")
        self.cutTable.itemChanged.connect(self._cut_renamed)
        self.cutTable.setContextMenuPolicy(QtCore.Qt.ContextMenuPolicy.CustomContextMenu)
        self.cutTable.customContextMenuRequested.connect(self._cut_menu)
        self.cutTable.itemSelectionChanged.connect(self._cut_buttons)
        self.cutTable.cellDoubleClicked.connect(lambda r, c: c == 1 and self.edit_cut(self._cut_at(r)))
        ml.addWidget(self.cutTable, 6, 0, 1, 4)
        ml.setRowStretch(6, 1)
        cr = QtWidgets.QHBoxLayout()
        self.addCutBtn = QtWidgets.QPushButton("+ New")
        self.addCutBtn.setToolTip("a new recoil cut: name, file and runs, then the cut window")
        self.delCutBtn = QtWidgets.QPushButton("Delete")
        self.delCutBtn.setToolTip("remove the selected cut")
        self.upCutBtn = QtWidgets.QPushButton("▲")
        self.upCutBtn.setToolTip("move up (to the top = the main cut)")
        self.downCutBtn = QtWidgets.QPushButton("▼")
        self.rdtCutBtn = QtWidgets.QPushButton("Edit…")
        self.rdtCutBtn.setToolTip("the selected cut: rename it, move it to another file, rename its file, edit its "
                                  "vertices (double-click its Cut cell too)")
        self.addCutBtn.clicked.connect(lambda: self.add_cut())
        self.delCutBtn.clicked.connect(self.remove_cut)
        self.upCutBtn.clicked.connect(lambda: self.move_cut(-1))
        self.downCutBtn.clicked.connect(lambda: self.move_cut(1))
        self.rdtCutBtn.clicked.connect(lambda: self.edit_cut(self.selected_cut()))
        for b in (self.addCutBtn, self.delCutBtn, self.upCutBtn, self.downCutBtn):
            cr.addWidget(b)
        cr.addStretch(1)
        cr.addWidget(self.rdtCutBtn)
        ml.addLayout(cr, 7, 0, 1, 4)
        r = 8
        mb = QtWidgets.QHBoxLayout()
        self.processBtn = QtWidgets.QPushButton("Process")
        self.processBtn.setToolTip("build what is missing, then ROOT canvases of the runs chained")
        self.processBtn.clicked.connect(self.do_process)
        self.batchBtn = QtWidgets.QPushButton("Batch (PNG)")
        self.batchBtn.setToolTip("no canvases: PNGs and mon_*.root in root_data")
        self.batchBtn.clicked.connect(self.do_batch)
        self.editBtn = QtWidgets.QPushButton("Edit Monitor.C")
        self.editBtn.clicked.connect(self.edit_monitor)
        mb.addWidget(self.processBtn)
        mb.addWidget(self.batchBtn)
        mb.addWidget(self.editBtn)
        ml.addLayout(mb, r, 0, 1, 4)
        # [online off] the Online row: every N s, follow latest, Online ▶ (Solaris monitor --online)
        # ob = QtWidgets.QHBoxLayout()
        # self.every = QtWidgets.QDoubleSpinBox(minimum=1, maximum=3600, decimals=0, suffix=" s")
        # self.every.setToolTip("online: download + rebuild period")
        # self.follow = QtWidgets.QCheckBox("follow latest")
        # self.follow.setToolTip("the run being recorded (expInfo.jsonc); a new run restarts the session on it")
        # self.onlineBtn = QtWidgets.QPushButton("Online ▶")
        # self.onlineBtn.setCheckable(True)
        # self.onlineBtn.clicked.connect(self.toggle_online)
        # ob.addWidget(QtWidgets.QLabel("Online every"))
        # ob.addWidget(self.every)
        # ob.addWidget(self.follow)
        # ob.addWidget(self.onlineBtn, 1)
        # ml.addLayout(ob, r + 1, 0, 1, 4)
        self.monitorPage = page(mBox, stretch=False)
        self.sideTabs.addTab(self.monitorPage, "Monitor")

        #--- histogram ranges (analysis.jsonc monitor.ranges): one row each, [nBin, min, max]
        hBox = QtWidgets.QGroupBox("Hist. Settings")
        hg = QtWidgets.QGridLayout(hBox)
        hg.setVerticalSpacing(2)
        hg.setHorizontalSpacing(8)
        for col, text in ((1, "nBin"), (2, "min"), (3, "max")):
            hg.addWidget(QtWidgets.QLabel(f"<b>{text}</b>"), 0, col, QtCore.Qt.AlignmentFlag.AlignHCenter)
        self.rangeEdits = {}                         # key -> (nBin, min, max)
        for row, (key, label, what) in enumerate(RANGE_ROWS, 1):
            hg.addWidget(QtWidgets.QLabel(label), row, 0)
            eds = (NumEdit(), NumEdit(), NumEdit())
            eds[0].setToolTip("bin width [keV]" if key in ("ex", "q") else "number of bins (1D and 2D axes)")
            for col, e in enumerate(eds, 1):
                hg.addWidget(e, row, col)
            self.rangeEdits[key] = eds
            if key == "q":
                self.qAuto = QtWidgets.QCheckBox("auto")
                self.qAuto.setToolTip('"auto": the levels\' Q0 - Ex, padded, with the ex bin '
                                      "(Q is used when several reactions reach one array)")
                qh = QtWidgets.QHBoxLayout()
                qh.addWidget(self.qAuto)
                qh.addWidget(hint(what))
                qh.addStretch(1)
                hg.addLayout(qh, row, 4)
            else:
                hg.addWidget(hint(what), row, 4)
        hg.setColumnStretch(4, 1)
        hb = QtWidgets.QHBoxLayout()
        hb.addWidget(hint("Used from the next Process; min < max."))
        hb.addStretch(1)
        self.rangeDefaultsBtn = QtWidgets.QPushButton("Defaults")
        self.rangeDefaultsBtn.setToolTip("every range back to the built-in defaults (asks first)")
        self.rangeDefaultsBtn.clicked.connect(self.range_defaults)
        hb.addWidget(self.rangeDefaultsBtn)
        hg.addLayout(hb, len(RANGE_ROWS) + 1, 0, 1, 5)
        self.sideTabs.addTab(page(hBox), "Hist. Settings")
        self.sideTabs.setCurrentWidget(self.monitorPage)

        #--- logs
        self.tabs = QtWidgets.QTabWidget()
        self.buildLog = CommandLog(self.repo)
        self.rootLog = CommandLog(self.repo, interactive=True)
        self.tabs.addTab(self.buildLog, "Build log")
        self.tabs.addTab(self.rootLog, "ROOT")
        split.addWidget(self.tabs)
        split.setSizes([525, 900])                   # of the 1500: runs + groups above; the terminal text >= 800 px
        self.buildLog.done.connect(self._build_done)
        self.rootLog.done.connect(self._root_done)
        self.rootLog.line.connect(self._root_line)

        for w in (self.window, self.threads, self.jobs):            # [online off] self.every
            w.valueChanged.connect(self._changed)
        for w in (self.trace, self.eTag, self.caliSource):
            w.currentIndexChanged.connect(self._changed)
        self.caliThr.valueChanged.connect(self._changed)
        self.caliBatch.toggled.connect(lambda *_: self._update_buttons())
        # [online off]
        # self.follow.toggled.connect(self._changed)
        for cb in self.fixedCorr.values():
            cb.toggled.connect(self._changed)
        self.runsEdit.textChanged.connect(self._changed)
        for eds in self.rangeEdits.values():
            for e in eds:
                e.textChanged.connect(self._hist_changed)
        for w in (self.gateTime, self.gateECal, self.gateX, self.gateTheta, self.gateSkip):
            w.textChanged.connect(self._hist_changed)
        for cb in (self.qAuto, self.gateTimeOn, self.gateSimple, self.beamMid):
            cb.toggled.connect(self._hist_changed)
        self._saveTimer =QtCore.QTimer(self, singleShot=True, interval=800)
        self._saveTimer.timeout.connect(self.save_settings)
        self._update_buttons()

    #---------------------------------------------------------- settings <-> analysis.jsonc
    def _fill_tags(self, combo, stem, current):
        combo.blockSignals(True)
        combo.clear()
        combo.addItem("none", "none")
        for t in correction_tags(self.work, stem):
            if t != "none":
                combo.addItem(f"{t}  (correction_{stem}_{t}.dat)", t)
        if current and combo.findData(current) < 0:
            combo.addItem(f"{current}  (no file)", current)
        combo.setCurrentIndex(max(0, combo.findData(current)))
        combo.blockSignals(False)

    def _load_settings(self):
        b, m, p = self.conf["build"], self.conf["monitor"], self.conf["panel"]
        self.window.setValue(int(b["windowNs"]))
        self.trace.setCurrentText(b["trace"])
        self.threads.setValue(int(b["threads"]))
        self.jobs.setValue(int(b["jobs"]))
        # [online off]
        # self.every.setValue(float(m["onlineEverySec"]))
        # self.follow.setChecked(bool(p["followLatest"]))
        self.runsEdit.setText(p["runs"])
        c = self.conf["cali"]
        self.caliSource.setCurrentIndex(max(0, self.caliSource.findData(c["source"])))
        self.caliThr.setValue(float(c["threshold"]))
        self._fill_tags(self.eTag, "e", m["eTag"])
        for key, cb in self.fixedCorr.items():
            cb.setChecked(bool(m[key]))
        self.recoilCuts = dict(m["recoilCuts"])
        self._fill_cut_widgets()
        self._update_corr_files()
        self._fill_hist(m)
        self.groups = [dict(g) for g in self.conf["runGroups"]]
        self._fill_groups()
        self._update_run_extras()

    #---------------------------------------------------------- ranges, gates, beam (monitor.*)
    def _fill_hist(self, m):
        """monitor.ranges / gates / beamAtMidTarget -> the widgets"""
        was = self._loading
        self._loading = True
        self._show_ranges(m["ranges"])
        g = m["gates"]
        self.gateTimeOn.setChecked(bool(g["timeGateOn"]))
        self.gateTime.setValue(g["time"])
        self.gateECal.setValue(g["eCal"])
        self.gateX.setValue(g["x"])
        self.gateTheta.setValue(g["thetaCM"])
        self.gateSkip.setText(", ".join(str(i) for i in g["skipDetID"]))
        self.gateSimple.setChecked(bool(g["simpleOnly"]))
        self.beamMid.setChecked(bool(m["beamAtMidTarget"]))
        self._loading = was
        self._check_hist()

    def _hist_changed(self, *a):
        self._check_hist()
        self._changed()

    def _range_value(self, key):
        """[n, min, max] of a row, or None when it is not valid (the row is marked)"""
        eds = self.rangeEdits[key]
        n, lo, hi = (e.value() for e in eds)
        okN = n is not None and (n > 0 if key in ("ex", "q") else (n >= 1 and float(n).is_integer()))
        okR = lo is not None and hi is not None and lo < hi
        eds[0].mark(okN)
        eds[1].mark(okR)
        eds[2].mark(okR)
        if not (okN and okR):
            return None
        return [n if key in ("ex", "q") else int(n), lo, hi]

    def _skip_ids(self, valid):
        """(ids, ok): the skip det field; ok = integers, each in valid (the array detIDs of Mapping.h; None =
        not known: any id >= 0)"""
        text = self.gateSkip.text().replace(",", " ").split()
        try:
            ids = [int(t) for t in text]
        except ValueError:
            return None, False
        if valid is None:
            return ids, all(i >= 0 for i in ids)
        bad = [i for i in ids if i not in valid]
        return ids, not bad

    def _check_hist(self):
        """mark the bad fields; the widgets that depend on a checkbox"""
        for key in self.rangeEdits:
            if key == "q" and self.qAuto.isChecked():
                for e in self.rangeEdits[key]:
                    e.mark(True)
                    e.setEnabled(False)
                continue
            if key == "q":
                for e in self.rangeEdits[key]:
                    e.setEnabled(True)
            self._range_value(key)
        self.gateTime.setEnabled(self.gateTimeOn.isChecked())
        for e in (self.gateTime, self.gateECal):
            e.mark(e.value() is not None)
        x = self.gateX.value()
        self.gateX.mark(x is not None and 0 < x <= 1)
        self.gateTheta.mark(self.gateTheta.value() is not None)
        valid = array_det_ids(self.work)
        ids, ok = self._skip_ids(valid)
        self.gateSkip.setStyleSheet("" if ok else BAD_STYLE)
        self.gateSkip.setToolTip("array detIDs left out, e.g. 11, 23" + (f" (Mapping.h: {id_list_text(valid)})" if valid else "")
                                 + ". Used from the next Process.")

    def hist_conf(self):
        """monitor.ranges / gates / beamAtMidTarget from the widgets; a field that is not valid keeps the
        value the file has (the last saved or loaded, so it is not saved until it is fixed)"""
        m = (self._savedConf or self.conf)["monitor"]
        ranges = {}
        for key in self.rangeEdits:
            if key == "q" and self.qAuto.isChecked():
                ranges[key] = "auto"
                continue
            v = self._range_value(key)
            ranges[key] = v if v is not None else m["ranges"][key]
        g = dict(m["gates"])
        g["timeGateOn"] = self.gateTimeOn.isChecked()
        for key, e in (("time", self.gateTime), ("eCal", self.gateECal)):
            if e.value() is not None:
                g[key] = e.value()
        x = self.gateX.value()
        if x is not None and 0 < x <= 1:
            g["x"] = x
        if self.gateTheta.value() is not None:
            g["thetaCM"] = self.gateTheta.value()
        ids, ok = self._skip_ids(array_det_ids(self.work))
        if ok:
            g["skipDetID"] = ids
        g["simpleOnly"] = self.gateSimple.isChecked()
        return {"ranges": ranges, "gates": g, "beamAtMidTarget": self.beamMid.isChecked()}

    def range_defaults(self):
        if QtWidgets.QMessageBox.question(self, "Hist. Settings", "Every histogram range back to the defaults?") \
                != QtWidgets.QMessageBox.StandardButton.Yes:
            return
        self._loading = True
        self._show_ranges(anaconf.DEFAULTS["monitor"]["ranges"])
        self._loading = False
        self._hist_changed()

    def _show_ranges(self, ranges):
        """ranges -> the boxes; q "auto": the box is ticked and the q boxes show a start (the ex bin, Q
        around 0) for when it is unticked"""
        span = abs(anaconf.DEFAULTS["monitor"]["ranges"]["ex"][2])
        for key, eds in self.rangeEdits.items():
            r = ranges[key]
            if key == "q":
                self.qAuto.setChecked(r == "auto")
                if r == "auto":
                    r = [ranges["ex"][0], -span, span]
            for e, v in zip(eds, r):
                e.setValue(v)

    def _fill_cut_widgets(self, select=None):
        """the cut table: one row per cut, in order (the first, the main one, in bold); Cut = the object it
        uses, read only (+ New / Edit… make and change cuts; right-click: none, the previous version, another)"""
        self._cutSpecs = cut_objects(self.work)
        cur = select if select is not None else self.selected_cut()
        t = self.cutTable
        t.blockSignals(True)
        t.setRowCount(len(self.recoilCuts))
        for i, (name, spec) in enumerate(self.recoilCuts.items()):
            it = QtWidgets.QTableWidgetItem(name)
            it.setData(QtCore.Qt.ItemDataRole.UserRole, name)
            f = it.font()
            f.setBold(i == 0)
            it.setFont(f)
            it.setToolTip("the main cut: E-Z gated, detailed Ex plots" if i == 0 else "double-click to rename")
            t.setItem(i, 0, it)
            c = QtWidgets.QTableWidgetItem(self.cut_text(spec))
            c.setFlags(c.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            c.setData(QtCore.Qt.ItemDataRole.UserRole, spec)
            found = spec == "none" or self.cut_found(spec)
            if not found:
                c.setForeground(QtGui.QColor("#c62828"))
            c.setToolTip(("not found in working/: the Monitor skips this cut. " if not found else "")
                         + "double-click: Edit… (rename, file, vertices); right-click: none, the previous "
                         "version, another cut")
            t.setItem(i, 1, c)
        names = list(self.recoilCuts)
        if cur in names:
            t.selectRow(names.index(cur))
        elif names:
            t.selectRow(0)
        t.blockSignals(False)
        self._cut_buttons()

    def selected_cut(self):
        rows = self.cutTable.selectionModel().selectedRows() if self.cutTable.selectionModel() else []
        if not rows:
            return None
        it = self.cutTable.item(rows[0].row(), 0)
        return it.data(QtCore.Qt.ItemDataRole.UserRole) if it else None

    def cut_found(self, spec):
        return any(same_cut(sp, spec) for sp in self._cutSpecs)

    @staticmethod
    def cut_text(spec):
        """a recoilCuts value as shown: "x.root:cutList" as "x.root", none spelled out"""
        if spec == "none":
            return "none (no recoil requirement)"
        return spec[:-len(":cutList")] if spec.endswith(":cutList") else spec

    @staticmethod
    def prev_spec(spec):
        """the spec of a cut's previous version (rdtcut's Save keeps it as <object>_prev), or None"""
        if ".root" not in spec:
            return None
        k = spec.rfind(":")
        f, obj = (spec[:k], spec[k + 1:]) if k > spec.find(".root") else (spec, "cutList")
        return None if obj.endswith("_prev") else f"{f}:{obj}_prev"

    def cut_text_of(self, name):
        """the Cut cell of a cut's row (tests)"""
        names = list(self.recoilCuts)
        it = self.cutTable.item(names.index(name), 1) if name in names else None
        return it.text() if it else None

    def set_cut_spec(self, name, spec):
        """the cut NAME uses spec (the right-click choices)"""
        self._cut_changed(name, spec)

    def _cut_menu(self, pos):
        """right-click a cut: Edit… / none / the previous version / another cut / Delete"""
        row = self.cutTable.rowAt(pos.y())
        names = list(self.recoilCuts)
        if not 0 <= row < len(names):
            return
        self.cutTable.selectRow(row)
        name = names[row]
        spec = self.recoilCuts[name]
        m = QtWidgets.QMenu(self)
        m.addAction("Edit…", lambda: self.edit_cut(name))
        f = spec_file(spec)
        if f and (Path(self.work) / f).is_file():
            m.addAction(f"Rename file {f}…", lambda: self.rename_cut_file_dialog(f))
        m.addSeparator()
        a = m.addAction("none (no recoil requirement)", lambda: self.set_cut_spec(name, "none"))
        a.setEnabled(spec != "none")
        prev = self.prev_spec(spec)
        if prev and self.cut_found(prev):
            m.addAction(f"previous version ({self.cut_text(prev)})", lambda: self.set_cut_spec(name, prev))
        m.addAction("another cut…", lambda: self.choose_cut(name))
        m.addSeparator()
        m.addAction("Delete", self.remove_cut)
        m.exec(self.cutTable.viewport().mapToGlobal(pos))

    def choose_cut(self, name):
        """the cut NAME uses: one of the cut objects of working/*.root"""
        items = [self.cut_text(sp) for sp in self._cutSpecs]
        if not items:
            QtWidgets.QMessageBox.information(self, "Recoil cut", "no cut objects in working/*.root")
            return
        cur = self.cut_text(self.recoilCuts.get(name, ""))
        item, ok = QtWidgets.QInputDialog.getItem(self, "Recoil cut", f"\"{name}\" uses:", items,
                                                  items.index(cur) if cur in items else 0, False)
        if ok:
            self.set_cut_spec(name, self._cutSpecs[items.index(item)])

    def _cut_buttons(self):
        name = self.selected_cut()
        names = list(self.recoilCuts)
        i = names.index(name) if name in names else -1
        self.delCutBtn.setEnabled(i >= 0)
        self.upCutBtn.setEnabled(i > 0)
        self.downCutBtn.setEnabled(0 <= i < len(names) - 1)
        self.rdtCutBtn.setEnabled(i >= 0)

    def _cut_at(self, row):
        it = self.cutTable.item(row, 0)
        return it.data(QtCore.Qt.ItemDataRole.UserRole) if it else None

    def edit_cut(self, name, dialog=None):
        """Edit… the cut NAME (the dialog; dialog: one already filled in, tests). Apply: the new name (the
        order kept) and, the file changed, the cut there (copied unless that object exists); Edit vertices…:
        that first, then the cut window (Save to the new file); none / missing: Draw… a new one there"""
        if name not in self.recoilCuts:
            return None
        d = dialog or EditCutDialog(self, name)
        if dialog is None and d.exec() != QtWidgets.QDialog.DialogCode.Accepted:
            return None
        action, new, spec = d.result_action, d.name(), self.recoilCuts[name]
        if not d.found and action == "vertices":       # nothing to start from: a new cut in the file chosen
            if new != name:
                self.rename_cut(name, new)
            return "draw" if self.draw_new_cut(new, d.file(), d.runs()) else None
        target = d.new_spec()
        if d.moved() and not any(same_cut(target, sp) for sp in cut_objects(self.work)):
            if not self.copy_cut(spec, target):
                return None
        if new != name:
            self.rename_cut(name, new)
        if d.moved():
            self.recoilCuts[new] = target
        self._fill_cut_widgets(select=new)
        self._changed()
        if action != "vertices":
            return "apply"
        runs = self.runs_arg(d.runs())
        if runs is None:
            return "apply"
        if self.buildLog.running():
            self.buildLog.append("[a command is running in the Build log: wait for it]\n")
            return "apply"
        self.save_settings()
        self.tabs.setCurrentWidget(self.buildLog)
        self.buildLog.start(solaris_cmd("rdtcut", *runs, "--cut", new))
        self._update_buttons()
        return "vertices"

    def rename_cut(self, old, new):
        """the cut OLD is called NEW (its place and object kept)"""
        self.recoilCuts = {(new if k == old else k): v for k, v in self.recoilCuts.items()}

    def copy_cut(self, src, dst):
        """the cut object of spec src copied to spec dst (rdtcut --copy: an object there is kept as _prev)"""
        r = subprocess.run([sys.executable, str(Path(__file__).with_name("rdtcut.py")), "--copy", src, "--to", dst],
                           cwd=self.work, capture_output=True, text=True)
        out = (r.stdout + r.stderr).strip()
        self.buildLog.append(f"$ rdtcut --copy {src} --to {dst}\n" + (out + "\n" if out else ""))
        if r.returncode != 0 or not any(same_cut(dst, sp) for sp in cut_objects(self.work)):
            QtWidgets.QMessageBox.warning(self, "Recoil cut", f"could not copy {src} to {dst}:\n{out[-600:]}")
            return False
        return True

    def rename_cut_file_dialog(self, old):
        d = RenameFileDialog(self, old)
        if d.exec() != QtWidgets.QDialog.DialogCode.Accepted:
            return False
        why = self.rename_cut_file(old, d.new())
        if why:
            QtWidgets.QMessageBox.warning(self, "Rename file", why)
        return not why

    def rename_cut_file(self, old, new):
        """working/OLD renamed NEW, every cut in it follows (one analysis.jsonc save; it failing, the file gets
        its old name back). "" done, else why not"""
        work = Path(self.work)
        if self.buildLog.running():
            return "a command is running in the Build log (the cut window?): wait for it"
        if not new.endswith(".root") or "/" in new or ":" in new or '"' in new or len(new) <= 5:
            return f"\"{new}\": a file name ending in .root (no / : or quotes)"
        if not (work / old).is_file():
            return f"working/{old} does not exist"
        if (work / new).exists():
            return f"working/{new} exists already"
        before = dict(self.recoilCuts)
        try:
            os.rename(work / old, work / new)
        except OSError as e:
            return f"cannot rename: {e}"
        self.recoilCuts = {k: (new + v[len(old):] if spec_file(v) == old else v) for k, v in self.recoilCuts.items()}
        if not self.save_settings():
            os.rename(work / new, work / old)
            self.recoilCuts = before
            self._fill_cut_widgets()
            return "analysis.jsonc could not be saved: the file keeps its name (see the Build log)"
        self.buildLog.append(f"[working/{old} renamed {new}]\n")
        self._fill_cut_widgets()
        return ""

    def _cut_changed(self, name, spec):
        if not name or not spec or name not in self.recoilCuts or same_cut(self.recoilCuts[name], spec):
            return
        self.recoilCuts[name] = spec                 # in place: the order is kept
        self._fill_cut_widgets(select=name)          # its Cut cell, Draw… / Edit…
        self._changed()

    def _cut_renamed(self, it):
        if it.column() != 0:
            return
        old, new = it.data(QtCore.Qt.ItemDataRole.UserRole), it.text().strip()
        if new == old:
            return
        if not new or '"' in new or new in self.recoilCuts:
            self.buildLog.append(f"[recoil cut \"{new}\": needs a new name, without quotes]\n")
            self._fill_cut_widgets(select=old)
            return
        self.recoilCuts = {(new if k == old else k): v for k, v in self.recoilCuts.items()}
        self._fill_cut_widgets(select=new)
        self._changed()

    def add_cut(self, name=None, spec="none"):
        """name None: the New dialog (name, file, runs): Draw… starts the cut window on a new object, and the
        cut joins the table when the window saves it (analysis.jsonc, reloaded here). name given: the row
        name: spec, last (no window)"""
        if name is None:
            d = NewCutDialog(self)
            if d.exec() == QtWidgets.QDialog.DialogCode.Accepted:
                self.draw_new_cut(d.name(), d.file(), d.runs())
            return
        name = name.strip()
        if not name or '"' in name or name in self.recoilCuts:
            QtWidgets.QMessageBox.warning(self, "Recoil cut", f"\"{name}\": needs a new name, without quotes")
            return
        self.recoilCuts[name] = spec
        self._fill_cut_widgets(select=name)
        self._changed()

    def draw_new_cut(self, name, file, runs_text):
        """the cut window on a new cut NAME in working/FILE (object cut_NAME): Solaris rdtcut RUNS --cut NAME
        -o FILE; its Save sets analysis.jsonc recoilCuts[NAME]. False: not started (message in the log)"""
        runs = self.runs_arg(runs_text)
        if runs is None or self.buildLog.running():
            if self.buildLog.running():
                self.buildLog.append("[a command is running in the Build log: wait for it]\n")
            return False
        self.save_settings()
        self.tabs.setCurrentWidget(self.buildLog)
        self.buildLog.start(solaris_cmd("rdtcut", *runs, "--cut", name, "-o", file))
        self._update_buttons()
        return True

    def remove_cut(self):
        name = self.selected_cut()
        if name is None:
            return
        self.recoilCuts.pop(name, None)
        self._fill_cut_widgets()
        self._changed()

    def move_cut(self, step):
        """the selected cut up (-1) or down (+1); at the top it is the main cut"""
        name = self.selected_cut()
        names = list(self.recoilCuts)
        if name not in names:
            return
        i = names.index(name)
        j = i + step
        if not 0 <= j < len(names):
            return
        names[i], names[j] = names[j], names[i]
        self.recoilCuts = {k: self.recoilCuts[k] for k in names}
        self._fill_cut_widgets(select=name)
        self._changed()

    def make_main_cut(self):
        name = self.selected_cut()
        if name is None or name not in self.recoilCuts:
            return
        self.recoilCuts = {name: self.recoilCuts[name], **{k: v for k, v in self.recoilCuts.items() if k != name}}
        self._fill_cut_widgets(select=name)
        self._changed()

    def _update_corr_files(self):
        """a fixed-name correction file missing from working/: said on its checkbox (it is then the identity)"""
        for key, label, name in FIXED_CORR:
            cb = self.fixedCorr[key]
            there = (self.work / name).is_file()
            cb.setText(label if there else f"{label} (no file)")
            cb.setStyleSheet("" if there else "color: #e65100")
            cb.setToolTip(f"{label} correction, working/{name}" + ("" if there else ": not in working/, so none"))

    def current_conf(self):
        return {
            "build": {"windowNs": self.window.value(), "trace": self.trace.currentText(),
                      "threads": self.threads.value(), "jobs": self.jobs.value()},
            "monitor": {"eTag": self.eTag.currentData() or "none",
                        **{k: cb.isChecked() for k, cb in self.fixedCorr.items()},
                        "onlineEverySec": float(self.conf["monitor"]["onlineEverySec"]),   # [online off] as read (was self.every)
                        **self.hist_conf(),
                        "recoilCuts": dict(self.recoilCuts)},
            "cali": {"source": self.caliSource.currentData(), "threshold": float(self.caliThr.value())},
            "panel": {"runs": self.runsEdit.text().strip(), "followLatest": bool(self.conf["panel"]["followLatest"])},   # [online off] as read (was self.follow)
            "runGroups": [dict(g) for g in self.groups],
        }

    def _changed(self, *a):
        if not self._loading:
            self._saveTimer.start()

    def _read_disk(self):
        try:
            return self._confPath.read_text()
        except OSError:
            return None

    def _reload_conf(self, first=False):
        """analysis.jsonc -> the widgets (a missing file = the defaults). A file that does not load: the
        widgets keep their values and the panel stops writing the file until it loads again."""
        text = self._read_disk()
        try:
            conf = anaconf.load(self.repo)
        except (anaconf.Error, ValueError) as e:
            self._diskText = text
            if not self._confBad or first:
                self.buildLog.append(f"[{e}\n the panel does not save working/analysis.jsonc until it loads again]\n")
            self._confBad = True
            if first:
                self._loading = True
                self._load_settings()
                self._loading = False
            return False
        self.conf = conf
        self._loading = True
        self._load_settings()
        self._loading = False
        self._diskText = text
        self._savedConf = self.current_conf()
        if self._confBad:
            self.buildLog.append("[working/analysis.jsonc loads again: saving resumed]\n")
        self._confBad = False
        return True

    def _watch_paths(self):
        for f in (str(self._confPath), str(self.work), str(daqconf.path_in(self.repo)), str(self.repo)):
            if Path(f).exists() and f not in self._watch.files() + self._watch.directories():
                self._watch.addPath(f)

    def _file_changed(self):
        self._watch_paths()                          # a file replaced (editor, os.replace) drops out of the watch
        p = daqconf.path_in(self.repo)
        try:
            daqText = p.read_text() if p.is_file() else None
        except OSError:
            daqText = None
        if daqText != getattr(self, "_daqText", None):
            self._daqText = daqText
            self.buildLog.append("[daq.jsonc changed: the DAQ listed again]\n")
            self.refresh(daq=True)
        if self._read_disk() == self._diskText:
            return                                   # the panel's own write, or nothing new
        self._saveTimer.stop()                       # a pending panel change loses to the file
        if self._reload_conf():
            self.buildLog.append("[working/analysis.jsonc changed: reloaded]\n")
            self.refresh()

    def save_settings(self):
        """the panel's values -> analysis.jsonc, only when they differ from the file's and the file has not
        changed since the panel read it (else it is reloaded: an edit by hand is never overwritten)"""
        self._saveTimer.stop()
        if self._read_disk() != self._diskText:
            self._file_changed()
            return False
        if self._confBad:
            return False
        conf = self.current_conf()
        if anaconf.same(conf, self._savedConf):        # order counts: the first recoil cut is the main one
            return True
        try:
            anaconf.save(self.repo, conf)
        except (anaconf.Error, ValueError, OSError) as e:
            self.buildLog.append(f"[cannot save working/analysis.jsonc: {e}]\n")
            return False
        self._diskText = self._read_disk()
        for g in self.groups:
            g.pop("_was", None)                      # the file has the new names now
        self._savedConf = self.current_conf()
        self._watch_paths()
        return True

    #---------------------------------------------------------- runs
    def refresh(self, daq=False):
        """the run table again; daq: list the DAQ now, else only when the last listing is DAQ_EVERY_S old"""
        import time
        if self._worker is not None and self._worker.isRunning():
            return
        self._update_header()
        self._fill_tags(self.eTag, "e", self.eTag.currentData() or self.conf["monitor"]["eTag"])
        self._fill_cut_widgets()
        self._update_corr_files()
        self.refreshBtn.setEnabled(False)
        fresh = daq or self._daq is None or self._daqAt is None or time.monotonic() - self._daqAt >= DAQ_EVERY_S
        if fresh:
            self._daqAt = time.monotonic()
            self._update_daq_label(listing=True)
        self._worker = TableWorker(self.repo, self.window.value(), self.trace.currentText(),
                                   None if fresh else self._daq, self)
        self._worker.ready.connect(self._fill_table)
        self._worker.start()

    def _editing(self):
        st = QtWidgets.QAbstractItemView.State.EditingState
        return self.table.state() == st or self.gtable.state() == st

    def _auto_refresh(self):
        if not self.buildLog.running() and not self._editing():   # never under a cell being typed in
            self.refresh()

    def _update_header(self):
        import exp
        name = pipeline.experiment(self.repo)
        try:
            branch = exp.current_branch(self.repo)
        except Exception:                              # noqa: BLE001
            branch = "?"
        last = self.last_run()
        links = []
        for ln in ("data_raw", "root_data"):
            p = self.repo / ln
            links.append(f"{ln} → {os.readlink(p) if p.is_symlink() else p}")
        self.header.setText(f"<b>{name}</b> (branch {branch}) &nbsp; latest run: "
                            f"<b>{last if last is not None and last >= 0 else 'none'}</b><br>"
                            f"<small>{' &nbsp; '.join(links)}</small>")
        self._update_daq_label()

    def _update_daq_label(self, listing=False):
        """daq.jsonc as it is (read only), the folder it gives, and the DAQ's state at the last listing"""
        import html
        esc = html.escape
        p = daqconf.path_in(self.repo)
        try:
            text = p.read_text() if p.is_file() else None
            conf = daqconf.load(self.repo)
        except (OSError, ValueError) as e:
            self.daqLabel.setText(f"<small><b>daq.jsonc</b>: <span style='color:#c62828'>{esc(str(e))}</span></small>")
            return
        self._daqText = text
        if conf is None:
            self.daqLabel.setText("<small><b>daq.jsonc</b>: none: no download, the local data_raw is used "
                                  "(Edit… makes one)</small>")
            return
        s = (f"<b>daq.jsonc</b>: daqHost <code>{esc(conf['daqHost']) or '&quot;&quot;'}</code>, "
             f"daqRawDataPath <code>{esc(conf['daqRawDataPath'])}</code>")
        d = self._daq
        if listing and conf["daqHost"]:
            st = "<i>listing the DAQ…</i>"
        elif listing or not conf["daqHost"]:
            st = "no daqHost: no download, the local data_raw is used"
        elif d is None:
            st = ""
        elif d["state"] == "ok":
            rr = sorted(d["runs"])
            new = [r for r in rr if self._row_state(r) == "ondaq"]
            st = (f"<span style='color:#2e7d32'>reachable</span>, {len(rr)} run(s) on the DAQ"
                  + (f", {len(new)} not downloaded" if new else "") + f" &nbsp;·&nbsp; listed {d['time']}"
                  + (f" &nbsp;<span style='color:#e65100'>{esc(d['why'])}</span>" if d["why"] else ""))
        elif d["state"] == "down":
            st = f"<span style='color:#c62828'>{esc(d['why'])}</span> &nbsp;·&nbsp; tried {d['time']}"
            if "ermission denied" in d["why"] and d["host"]:
                st += f" (set up the key: <code>ssh-copy-id {esc(d['host'])}</code>)"
        else:
            st = esc(d["why"])
        if conf["daqHost"]:
            s += f" → <code>{esc(conf['daqHost'])}:{esc(daqconf.remote_dir(conf, pipeline.experiment(self.repo)))}</code>"
        self.daqLabel.setText(f"<small>{s}" + (f" &nbsp;·&nbsp; {st}" if st else "") + "</small>")

    def _row_state(self, run):
        for i in range(self.table.rowCount()):
            if self.table.item(i, 0).data(QtCore.Qt.ItemDataRole.UserRole) == run:
                it = self.table.item(i, 5)
                return it.data(QtCore.Qt.ItemDataRole.UserRole) if it else None
        return None

    def edit_daq(self):
        dlg = DaqDialog(self.repo, pipeline.experiment(self.repo), self)
        if dlg.exec() == QtWidgets.QDialog.DialogCode.Accepted:
            self.buildLog.append(f"[daq.jsonc saved: daqHost \"{dlg.host.text().strip()}\", "
                                 f"daqRawDataPath \"{dlg.path.text().strip()}\"]\n")
            self._watch_paths()
            self.refresh(daq=True)

    def do_download(self):
        """the runs picked, copied from the DAQ (no build), in the Build log"""
        runs = self.runs_arg()
        if runs is None or self.buildLog.running():
            return
        self.save_settings()
        self.tabs.setCurrentWidget(self.buildLog)
        self.buildLog.start(solaris_cmd("download", *runs))
        self._update_buttons()

    def last_run(self):
        import expinfo
        try:
            return expinfo.load(self.repo / "data_raw" / expinfo.FILE_NAME)["runID"]
        except (OSError, ValueError):
            return None

    def _fill_table(self, rows, err, daq=None):
        self.refreshBtn.setEnabled(True)
        if daq is not None:
            self._daq = daq
        if err:
            self.buildLog.append(f"[runs: {err}]\n")
        keep = self.runsEdit.text()
        self._minutes = {r["run"]: r["minutes"] for r in rows}
        self.table.blockSignals(True)
        self.table.setRowCount(len(rows))
        for i, r in enumerate(rows):
            vals = [f"{r['run']:03d}", str(r["files"]), pipeline.human(r["bytes"]) if r["files"] else "",
                    f"{r['minutes']:.1f}" if r["minutes"] is not None else "", r["start"],
                    STATE_TEXT.get(r["state"], r["state"]), r["comment"], ""]
            for j, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                if j == 0:
                    it.setData(QtCore.Qt.ItemDataRole.UserRole, r["run"])
                if j == 5:
                    it.setData(QtCore.Qt.ItemDataRole.UserRole, r["state"])
                    it.setForeground(QtGui.QColor(STATE_COLOR.get(r["state"], "#000")))
                    if r["why"]:
                        it.setToolTip(r["why"])
                self.table.setItem(i, j, it)
        self.table.blockSignals(False)
        self._update_run_extras()
        self._fill_groups()
        self.table.resizeColumnsToContents()
        self.runsEdit.setText(keep)
        self._text_to_selection()
        self._update_daq_label()
        self.table.scrollToBottom()                  # the latest runs in view, on every refresh
        QtCore.QTimer.singleShot(0, self.table.scrollToBottom)     # again after the layout settles

    def table_runs(self):
        return [self.table.item(i, 0).data(QtCore.Qt.ItemDataRole.UserRole) for i in range(self.table.rowCount())]

    def _selection_to_text(self):
        rows = sorted({i.row() for i in self.table.selectedIndexes()})
        runs = [self.table.item(r, 0).data(QtCore.Qt.ItemDataRole.UserRole) for r in rows]
        if runs:
            self.runsEdit.setText(range_string(runs))

    def _text_to_selection(self):
        try:
            want = set(pipeline.parse_runs([self.runsEdit.text()], self.last_run(), self.groups)) \
                if self.runsEdit.text().strip() else set()
        except pipeline.PipelineError:
            return
        self.table.blockSignals(True)
        self.table.clearSelection()
        mode = self.table.selectionMode()
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.MultiSelection)
        for i, r in enumerate(self.table_runs()):
            if r in want:
                self.table.selectRow(i)
        self.table.setSelectionMode(mode)
        self.table.blockSignals(False)

    def runs_arg(self, text=None):
        """the runs (the Runs field, or text) as command arguments, or None (message in the log)"""
        text = (self.runsEdit.text() if text is None else text).strip()
        if not text:
            self.buildLog.append("[pick runs: rows of the table, or type 42-60,64]\n")
            return None
        try:
            runs = pipeline.parse_runs([text], self.last_run(), self.groups)
        except pipeline.PipelineError as e:
            self.buildLog.append(f"[runs: {e}]\n")
            return None
        if "@" in text:                              # as typed: the command line (and mon_*.root) say which group
            return [" ".join(text.split())]
        return range_string(runs).split(",")

    #---------------------------------------------------------- run groups (7d)
    def _group_runs(self, g):
        try:
            return runspec.parse(g["runs"], in_group=True)
        except runspec.Error:
            return []

    def _update_run_extras(self):
        """the Groups column of the run table"""
        member = {}
        for g in self.groups:
            for r in self._group_runs(g):
                member.setdefault(r, []).append(g["name"])
        self.table.blockSignals(True)
        for i in range(self.table.rowCount()):
            run = self.table.item(i, 0).data(QtCore.Qt.ItemDataRole.UserRole)
            gi = self.table.item(i, self.GROUPS)
            if gi is not None:
                gi.setText(", ".join(member.get(run, [])))
        self.table.blockSignals(False)

    def _fill_groups(self, select=None):
        """the groups table from self.groups (+ the "(new group…)" row); select = a row to select"""
        have = set(self.table_runs()) if self.table.rowCount() else set()
        t = self.gtable
        if select is None:
            select = self.current_group()
        t.blockSignals(True)
        t.setRowCount(len(self.groups) + 1)
        fixed = QtCore.Qt.ItemFlag.ItemIsSelectable | QtCore.Qt.ItemFlag.ItemIsEnabled
        for i, g in enumerate(self.groups):
            rs = self._group_runs(g)
            gone = [r for r in rs if r not in have]
            mins = sum(self._minutes.get(r) or 0 for r in rs)
            n = QtWidgets.QTableWidgetItem(f"{len(rs)}" + (f" ({len(gone)} missing)" if gone else ""))
            n.setFlags(fixed)
            if gone:
                n.setForeground(QtGui.QColor("#e65100"))
                n.setToolTip("no files for run(s) " + runspec.range_string(gone))
            m = QtWidgets.QTableWidgetItem(f"{mins:.1f}")
            m.setFlags(fixed)
            for j, it in enumerate((QtWidgets.QTableWidgetItem(g["name"]), QtWidgets.QTableWidgetItem(g["runs"]),
                                    n, m, QtWidgets.QTableWidgetItem(g["comment"]))):
                t.setItem(i, j, it)
            t.item(i, 1).setToolTip(runspec.range_string(rs) and "runs " + runspec.range_string(rs))
        last = len(self.groups)
        for j in range(len(self.GCOLS)):
            it = QtWidgets.QTableWidgetItem(self.NEW_ROW if j == 0 else "")
            if j == 0:
                it.setForeground(QtGui.QColor("#9e9e9e"))
                f = it.font()
                f.setItalic(True)
                it.setFont(f)
                it.setToolTip("double-click and type a name to add a group")
            if j in (2, 3) or j == 4:
                it.setFlags(fixed)
            t.setItem(last, j, it)
        t.resizeColumnsToContents()
        t.blockSignals(False)
        if select is not None and 0 <= select < len(self.groups):
            t.selectRow(select)

    def _group_refused(self, row, col, why):
        it = self.gtable.item(row, col)
        if it is not None:
            self.gtable.blockSignals(True)
            it.setBackground(QtGui.QColor("#ffcdd2"))
            it.setToolTip(why)
            self.gtable.blockSignals(False)
        self.buildLog.append(f"[run groups: {why}]\n")

    def _group_edited(self, it):
        row, col, text = it.row(), it.column(), it.text().strip()
        if row == len(self.groups):                  # the "(new group…)" row
            if col == 0 and text and text != self.NEW_ROW:
                why = runspec.check_name(text) or self._name_taken(text)
                if why:
                    self._fill_groups()
                    return self._group_refused(row, 0, why)
                self.groups.append({"name": text, "runs": "", "comment": ""})
                self._groups_changed(select=row)
            elif col == 1 and text:
                try:
                    runspec.parse(text, in_group=True)
                except runspec.Error as e:
                    self._fill_groups()
                    return self._group_refused(row, 1, str(e))
                self.groups.append({"name": self._free_name(), "runs": text, "comment": ""})
                self._groups_changed(select=row)
            else:
                self._fill_groups()
            return
        g = self.groups[row]
        if col == 0:
            if text == g["name"]:
                return
            why = runspec.check_name(text) or self._name_taken(text, row)
            if why:
                self._fill_groups()
                return self._group_refused(row, 0, why)
            g.setdefault("_was", g["name"])
            if self.runsEdit.text().strip() == "@" + g["name"]:
                self.runsEdit.setText("@" + text)
            g["name"] = text
        elif col == 1:
            try:
                runspec.parse(text, in_group=True)
            except runspec.Error as e:
                self._fill_groups()
                return self._group_refused(row, 1, str(e))
            g["runs"] = text
        elif col == 4:
            g["comment"] = text
        self._groups_changed(select=row)

    def _name_taken(self, name, row=None):
        for i, g in enumerate(self.groups):
            if i != row and g["name"].lower() == name.lower():
                return f'the name "{name}" is taken'
        return ""

    def _free_name(self):
        k = len(self.groups) + 1
        while self._name_taken(f"group {k}"):
            k += 1
        return f"group {k}"

    def _groups_changed(self, select=None):
        self._fill_groups(select)
        self._update_run_extras()
        self._text_to_selection()
        self._changed()

    def _group_clicked(self, row, col):
        if row >= len(self.groups):
            return
        self.runsEdit.setText("@" + self.groups[row]["name"])
        self._text_to_selection()

    def current_group(self):
        r = self.gtable.currentRow()
        return r if 0 <= r < len(self.groups) else None

    def _selected_runs(self):
        rows = sorted({i.row() for i in self.table.selectedIndexes()})
        return [self.table.item(r, 0).data(QtCore.Qt.ItemDataRole.UserRole) for r in rows]

    def new_group_from_selection(self, name=None):
        runs = self._selected_runs()
        if not runs:
            self.buildLog.append("[run groups: select runs in the run table first]\n")
            return False
        if name is None:
            name, ok = QtWidgets.QInputDialog.getText(self, "New run group",
                                                      f"Name for runs {range_string(runs)}:", text=self._free_name())
            if not ok:
                return False
        name = name.strip()
        why = runspec.check_name(name) or self._name_taken(name)
        if why:
            self.buildLog.append(f"[run groups: {why}]\n")
            return False
        self.groups.append({"name": name, "runs": range_string(runs), "comment": ""})
        self._groups_changed(select=len(self.groups) - 1)
        return True

    def delete_group(self):
        r = self.current_group()
        if r is None:
            return
        del self.groups[r]
        self._groups_changed(select=min(r, len(self.groups) - 1))

    def move_group(self, step):
        r = self.current_group()
        if r is None or not 0 <= r + step < len(self.groups):
            return
        self.groups[r], self.groups[r + step] = self.groups[r + step], self.groups[r]
        self._groups_changed(select=r + step)

    def group_add_selected(self, remove=False):
        """the selected runs of the run table into (out of) the current group"""
        r, sel = self.current_group(), set(self._selected_runs())
        if r is None or not sel:
            return
        g = self.groups[r]
        rs = set(self._group_runs(g))
        g["runs"] = range_string(rs - sel if remove else rs | sel)
        self._groups_changed(select=r)

    def _group_menu(self, pos):
        row = self.gtable.rowAt(pos.y())
        if not 0 <= row < len(self.groups):
            return
        self.gtable.selectRow(row)
        name = self.groups[row]["name"]
        menu = QtWidgets.QMenu(self)
        menu.addAction("Use (pick its runs)", lambda: self._group_clicked(row, 0))
        menu.addAction("Add the selected runs", lambda: self.group_add_selected())
        menu.addAction("Remove the selected runs", lambda: self.group_add_selected(remove=True))
        menu.addSeparator()
        spec = f"@{name}" if " " not in name else f"'@{name}'"
        menu.addAction(f"Copy  Solaris monitor {spec}",
                       lambda: QtWidgets.QApplication.clipboard().setText(f"Solaris monitor {spec}"))
        menu.addAction("Delete", self.delete_group)
        menu.exec(self.gtable.viewport().mapToGlobal(pos))

    #---------------------------------------------------------- commands
    def _monitor_opts(self):
        """every correction choice explicitly (the command line shows them all), force, no download"""
        a = ["--e-tag", self.eTag.currentData() or "none"]
        for k, cb in self.fixedCorr.items():
            a.append(f"--{'' if cb.isChecked() else 'no-'}{FIXED_FLAG[k]}")
        if self.force.isChecked():
            a.append("--force")
        if self.noDownload.isChecked():
            a.append("--no-download")
        return a

    def build_args(self, runs):
        a = ["run", *runs, "-w", self.window.value(), "-T", self.trace.currentText(),
             "-t", self.threads.value(), "-j", self.jobs.value()]
        if self.force.isChecked():
            a.append("--force")
        if self.noDownload.isChecked():
            a.append("--no-download")
        return solaris_cmd(*a)

    def do_build(self):
        runs = self.runs_arg()
        if runs is None or self.buildLog.running():
            return
        self.save_settings()
        self.tabs.setCurrentWidget(self.buildLog)
        self.buildLog.start(self.build_args(runs))
        self._update_buttons()

    def do_batch(self):
        runs = self.runs_arg()
        if runs is None or self.buildLog.running():
            return
        self.save_settings()
        self.tabs.setCurrentWidget(self.buildLog)
        self.buildLog.start(solaris_cmd("monitor", *runs, "--batch", *self._monitor_opts()))
        self._update_buttons()

    def do_rdtcut(self):
        """the cut window on the runs picked (in the Build log: the ROOT tab stays free)"""
        runs = self.runs_arg()
        if runs is None or self.buildLog.running():
            return
        self.save_settings()
        self.tabs.setCurrentWidget(self.buildLog)
        a = ["rdtcut", *runs]
        if self.selected_cut():
            a += ["--cut", self.selected_cut()]
        self.buildLog.start(solaris_cmd(*a))
        self._update_buttons()

    def do_process(self):
        runs = self.runs_arg()
        if runs is None or self.rootLog.running():
            return
        self.save_settings()
        self.tabs.setCurrentWidget(self.rootLog)
        self._rootKind = "monitor"
        self.rootLog.start(solaris_cmd("monitor", *runs, *self._monitor_opts()))
        self._update_buttons()

    #--- calibration
    def cali_args(self, runs, mode, batch=False):
        """every choice explicitly: e: source, threshold; xf: the Monitor group's e tag (the energy cut)"""
        a = ["cali", mode, *runs]
        if mode == "e":
            a += ["--source", self.caliSource.currentData(), "--threshold", f"{self.caliThr.value():g}"]
        else:
            a += ["--e-tag", self.eTag.currentData() or "none"]
        if batch:
            a.append("--batch")
        if self.force.isChecked():
            a.append("--force")
        if self.noDownload.isChecked():
            a.append("--no-download")
        return solaris_cmd(*a)

    def do_cali(self, mode):
        runs = self.runs_arg()
        if runs is None:
            return
        batch = self.caliBatch.isChecked()
        log = self.buildLog if batch else self.rootLog
        if log.running():
            return
        self.save_settings()
        self.tabs.setCurrentWidget(log)
        if not batch:
            self._rootKind = "cali"
            self._cali_steps(mode)
        log.start(self.cali_args(runs, mode, batch))
        self._update_buttons()

    def _cali_steps(self, mode):
        """the session's steps: its review buttons and the redo step list (None: no session)"""
        self._caliMode = mode
        keys = {"e": ("e",), "xf": ("xfxn", "xfxne", "x")}.get(mode, ())
        self.caliStep.blockSignals(True)
        self.caliStep.clear()
        for key, label in CALI_STEPS:
            if key in keys or mode is None:
                self.caliStep.addItem(label, key)
        self.caliStep.blockSignals(False)
        self._cali_hint()
        for d in (self.caliShow, self.caliSave):
            for key, b in d.items():
                b.setEnabled(key in keys and self.cali_session())

    def cali_session(self):
        return self.rootLog.running() and getattr(self, "_rootKind", None) == "cali"

    def cali_send(self, text):
        """a prompt command to the calibration session (shown in the ROOT tab as typed)"""
        if not self.cali_session():
            return
        self.tabs.setCurrentWidget(self.rootLog)
        self.rootLog.send_input(text)

    def cali_redo(self):
        opts = ",".join(w for w in re.split(r"[,\s]+(?=\w+=)", self.caliOpts.text().strip()) if w)
        opts = opts.replace('"', "")
        self.cali_send(f'redo({self.caliDet.value()}, "{self.caliStep.currentData()}", "{opts}")')

    def _cali_hint(self):
        hint = CALI_REDO_HINT.get(self.caliStep.currentData(), "")
        self.caliOpts.setPlaceholderText(hint)
        self.caliOpts.setToolTip("options of this step, e.g. " + hint + " (blank = the same settings)")

    def _cali_wrote(self, path):
        """the session saved a file: the Monitor group uses it (e tag selected, array corrections ticked)"""
        name = Path(path).name
        m = re.fullmatch(r"correction_e_(.+)\.dat", name)
        if m:
            self._fill_tags(self.eTag, "e", m.group(1))
        for key, label, fixed in FIXED_CORR:
            if name == fixed:
                self.fixedCorr[key].setChecked(True)
        self._update_corr_files()
        self._changed()

    # [online off] Online ▶ and follow latest
    # def online_args(self):
    #     if self.follow.isChecked():
    #         runs = []                                     # = last
    #     else:
    #         runs = self.runs_arg()
    #         if runs is None:
    #             return None
    #         if len(pipeline.parse_runs(runs)) != 1:
    #             self.buildLog.append("[online follows one run: pick one, or tick 'follow latest run']\n")
    #             return None
    #     return solaris_cmd("monitor", *runs, "--online", "--every", f"{self.every.value():g}", *self._monitor_opts())

    # def toggle_online(self, on):
    #     if on:
    #         if self.rootLog.running():
    #             self.buildLog.append("[a ROOT session is open: Stop it first]\n")
    #             self.onlineBtn.setChecked(False)
    #             return
    #         args = self.online_args()
    #         if args is None:
    #             self.onlineBtn.setChecked(False)
    #             return
    #         self.save_settings()
    #         self.tabs.setCurrentWidget(self.rootLog)
    #         self._onlineActive = True
    #         self._rootKind = "online"
    #         self.rootLog.start(args)
    #     else:
    #         self._onlineActive = False
    #         self._followRestart = None
    #         self.rootLog.stop()
    #     self._update_buttons()

    def _root_line(self, line):
        w = CALI_WROTE.search(line)
        if w and getattr(self, "_rootKind", None) == "cali":
            self._cali_wrote(w.group(1))
        # [online off] follow latest: a new run restarts the session on it
        # m = NEW_RUN.search(line)
        # if m and getattr(self, "_onlineActive", False) and self.follow.isChecked():
        #     self._followRestart = int(m.group(1))
        #     self.rootLog.append(f"\n[follow latest: moving to run {self._followRestart:03d}]\n")
        #     self.rootLog.stop()

    def _root_done(self, code):
        # [online off] follow latest: the restart
        # if self._followRestart is not None and getattr(self, "_onlineActive", False):
        #     self._followRestart = None
        #     args = self.online_args()
        #     if args is not None:
        #         QtCore.QTimer.singleShot(500, lambda: self.rootLog.start(args))
        #         return
        self._onlineActive = False
        self._rootKind = None
        self._cali_steps(None)
        # [online off]
        # self.onlineBtn.setChecked(False)
        self._update_buttons()
        self.refresh()

    def _build_done(self, code):
        self._update_buttons()
        self.refresh()

    def edit_monitor(self):
        f = self.work / "Monitor.C"
        line = 1
        try:
            for i, ln in enumerate(f.read_text().splitlines(), 1):
                if "Hooks" in ln:
                    line = i
                    break
        except OSError:
            pass
        ed = os.environ.get("SOLARIS_EDITOR")
        if ed:
            cmd = [x.replace("{file}", str(f)).replace("{line}", str(line)) for x in shlex.split(ed)]
            if not any("{file}" in x for x in shlex.split(ed)):
                cmd.append(str(f))
        elif shutil.which("code"):
            cmd = ["code", "-g", f"{f}:{line}"]
        else:
            self.buildLog.append(f"[open {f} (line {line}); set SOLARIS_EDITOR=\"editor {{file}}:{{line}}\" to choose]\n")
            QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(str(f)))
            return
        self.buildLog.append(f"$ {' '.join(shlex.quote(c) for c in cmd)}\n")
        QtCore.QProcess.startDetached(cmd[0], cmd[1:])

    def _update_buttons(self):
        b, r = self.buildLog.running(), self.rootLog.running()
        self.buildBtn.setEnabled(not b)
        self.downloadBtn.setEnabled(not b)
        self.batchBtn.setEnabled(not b)
        self.processBtn.setEnabled(not r)
        for w in (self.caliEBtn, self.caliXfBtn):
            w.setEnabled(not (b if self.caliBatch.isChecked() else r))
        for w in self.caliPrompt:
            w.setEnabled(self.cali_session())
        if hasattr(self, "_caliMode"):
            keys = {"e": ("e",), "xf": ("xfxn", "xfxne", "x")}.get(self._caliMode, ())
            for d in (self.caliShow, self.caliSave):
                for key, w in d.items():
                    w.setEnabled(key in keys and self.cali_session())
        # [online off]
        # if not r and self.onlineBtn.isChecked() and not getattr(self, "_onlineActive", False):
        #     self.onlineBtn.setChecked(False)
        # self.onlineBtn.setText("Online ■" if self.onlineBtn.isChecked() else "Online ▶")

    def closeEvent(self, ev):
        self.save_settings()
        for log in (self.buildLog, self.rootLog):
            if log.running():
                log.stop()
                log.proc.waitForFinished(5000)
                if log.running():
                    log._kill_group()
        if self._worker is not None:
            self._worker.wait(10000)
        super().closeEvent(ev)


range_string = runspec.range_string


def main(repo):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv[:1])
    app.setApplicationName("Solaris analysis")
    w = AnalysisPanel(repo)
    w.show()
    return app.exec()
