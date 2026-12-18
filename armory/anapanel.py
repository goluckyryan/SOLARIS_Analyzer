"""`Solaris analysis`: the analysis control panel (greatPlan.md 7c, B15). PyQt6.

The panel only sets things up and runs commands; the physics stays in C++/ROOT:
  - Runs: the runs in data_raw / root_data (files, size, minutes, start, DAQ comment, build state); pick one,
    a range or several (rows, or type "42-60,64").
  - Build: SolBuilder window, trace mode, threads, jobs, no download, force build  ->  `Solaris run RUNS ...`
    (force build also goes with Process / Batch / Online: those build what is missing or out of date first)
  - Calibration (5.2), two sessions on the runs picked: "e gain" on alpha-source runs (source, peak
    threshold) -> `Solaris cali e RUNS ...`; "xf-xn, xf+xn=e, x-scale" on any runs -> `Solaris cali xf RUNS
    --e-tag <Monitor's e corr.>`. A session runs in the ROOT tab (review buttons show the calibrated
    histograms of its steps; redo one detector with other settings, skip it; Save writes its files, which the
    Monitor group then uses); with "batch (PNG)": PNGs in root_data/cali_<e|xf>_runXXX, nothing written.
  - Monitor: the corrections (e gain match tag or none, xf-xn, xf+xn = e, x-scale, rdt gain match tag or none)
    ->  `Solaris monitor RUNS ...` (ROOT canvases),
    `--batch` (PNGs + mon_*.root), `--online` (follow the run being recorded; with "follow latest" the
    session moves to a new run when the DAQ starts one).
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
import sys
from pathlib import Path

from PyQt6 import QtCore, QtGui, QtWidgets

_HERE = Path(__file__).resolve().parent
for _p in (_HERE, _HERE.parent / "cleopatra"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import anaconf     # noqa: E402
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
              "unknown": "?"}
STATE_COLOR = {"built": "#2e7d32", "outdated": "#e65100", "notbuilt": "#757575", "nosol": "#1565c0",
               "unknown": "#757575"}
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


def correction_tags(work, stem):
    """the <tag> of each working/correction_<stem>_<tag>.dat"""
    out = []
    for f in sorted(Path(work).glob(f"correction_{stem}_*.dat")):
        out.append(f.name[len(f"correction_{stem}_"):-4])
    return out


def recoil_channels(work):
    """the names a recoilCuts key can take: each enabled config.jsonc channel, and, for a reaction with
    several beams, its name without the beam [Ex] (= every beam). [] when config.jsonc does not load."""
    try:
        import configcheck
        cfg = configcheck.load_file(str(Path(work) / "config.jsonc"))
    except Exception:                                # noqa: BLE001  the Monitor says what is wrong
        return []
    out = []
    for R in cfg.channels:
        if not R.enabled:
            continue
        bare = re.sub(r"\[[^\]]*\]", "", R.name, count=1)
        for n in ((bare, R.name) if bare != R.name else (R.name,)):
            if n not in out:
                out.append(n)
    return out


def cut_objects(work):
    """the recoil cut specs in working/*.root: "file.root:name" for each TCutG and TObjArray (the
    TObjArray "cutList": "file.root")"""
    try:
        import uproot
    except ImportError:
        return []
    out = []
    for f in sorted(Path(work).glob("*.root")):
        try:
            with uproot.open(f) as r:
                names = r.classnames(recursive=False)
        except Exception:                            # noqa: BLE001  not a ROOT file we can read: skipped
            continue
        for key, cls in names.items():
            name = key.split(";")[0]
            if cls in ("TCutG", "TObjArray"):
                spec = f.name if name == "cutList" and cls == "TObjArray" else f"{f.name}:{name}"
                if spec not in out:
                    out.append(spec)
    return out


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
            self.append("[nothing running: Process, Online or Calibrate first]\n")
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
    ready = QtCore.pyqtSignal(list, str)

    def __init__(self, repo, window, trace, parent=None):
        super().__init__(parent)
        self.repo, self.window, self.trace = Path(repo), window, trace

    def run(self):
        try:
            exe = self.repo / "armory" / "SolBuilder"
            name = pipeline.experiment(self.repo)
            rows = pipeline.run_table(self.repo, exe, name, self.window, self.trace) if exe.is_file() else \
                [dict(r, state="unknown", why="SolBuilder not built (Build makes it)")
                 for r in pipeline.run_table(self.repo, Path("/nonexistent"), name, self.window, self.trace)]
            self.ready.emit(rows, "")
        except Exception as e:                       # noqa: BLE001  shown in the panel
            self.ready.emit([], str(e))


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
        self.refreshBtn = QtWidgets.QPushButton("Refresh")
        self.refreshBtn.clicked.connect(self.refresh)
        r2.addWidget(self.refreshBtn)
        rl.addLayout(r2)
        hl.addWidget(runBox, 3)

        side = QtWidgets.QVBoxLayout()
        hl.addLayout(side, 2)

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
        self.force.setToolTip("rebuild even when up to date: Build, Process, Batch and Online (not saved)")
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
        side.addWidget(bBox, 3)                      # the three boxes fill the height of the Runs box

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
        # Review and Save in one grid, so each step's two buttons are in the same column
        rs = QtWidgets.QGridLayout()
        rs.setVerticalSpacing(2)
        rs.addWidget(QtWidgets.QLabel("Review"), 0, 0)
        rs.addWidget(QtWidgets.QLabel("Save"), 1, 0)
        self.caliShow = {}
        self.caliSave = {}                     # one per step: each step's file is saved on its own
        for col, (key, label) in enumerate(CALI_STEPS, 1):
            b = QtWidgets.QPushButton(label)
            b.setToolTip(f'show("{key}"): the calibrated histograms of this step, every detector')
            b.clicked.connect(lambda _, k=key: self.cali_send(f'show("{k}")'))
            self.caliShow[key] = b
            rs.addWidget(b, 0, col)
            b = QtWidgets.QPushButton(label)
            b.setToolTip(f'save("{key}", false): this step\'s correction file only ({CALI_FILES[key]}) in '
                         'working/, overwritten (no .prev kept; an old .prev is deleted)')
            b.clicked.connect(lambda _, k=key: self.cali_send(f'save("{k}", false)'))
            self.caliSave[key] = b
            rs.addWidget(b, 1, col)
            rs.setColumnStretch(col, 1)
        self.caliSumBtn = QtWidgets.QPushButton("Summary")
        self.caliSumBtn.clicked.connect(lambda: self.cali_send("summary()"))
        rs.addWidget(self.caliSumBtn, 0, len(CALI_STEPS) + 1)
        rs.setColumnStretch(len(CALI_STEPS) + 1, 1)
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
        side.addWidget(cBox, 4)

        #--- monitor
        mBox = QtWidgets.QGroupBox("Monitor (ROOT)")
        ml = QtWidgets.QGridLayout(mBox)
        ml.setVerticalSpacing(4)
        self.eTag = QtWidgets.QComboBox()
        self.eTag.setToolTip("e gain match correction_e_<tag>.dat; none = raw e")
        self.rdtTag = QtWidgets.QComboBox()
        self.rdtTag.setToolTip("recoil gain match correction_rdt_<tag>.dat; none = raw")
        ml.addWidget(QtWidgets.QLabel("e corr."), 0, 0)
        ml.addWidget(self.eTag, 0, 1)
        ml.addWidget(QtWidgets.QLabel("rdt corr."), 0, 2)
        ml.addWidget(self.rdtTag, 0, 3)
        self.fixedCorr = {}
        ml.addWidget(QtWidgets.QLabel("array corr."), 1, 0)
        fr = QtWidgets.QHBoxLayout()                 # side by side
        for key, label, name in FIXED_CORR:
            cb = QtWidgets.QCheckBox(label)
            self.fixedCorr[key] = cb
            fr.addWidget(cb)
        fr.addStretch(1)
        ml.addLayout(fr, 1, 1, 1, 3)
        self.recoilCuts = {}                         # analysis.jsonc monitor.recoilCuts, as the panel edits it
        self.cutChan = QtWidgets.QComboBox()
        self.cutChan.setToolTip("the config.jsonc channel (reaction x beam); a name without the beam's [Ex] covers "
                                "every beam of that reaction")
        self.cutSpec = QtWidgets.QComboBox()
        self.cutSpec.setToolTip("its recoil cut (analysis.jsonc monitor.recoilCuts): a TCutG or TObjArray of TCutG "
                                "(one per sector) in working/*.root; none = no recoil requirement; no cut = no Ex")
        ml.addWidget(QtWidgets.QLabel("recoil cut"), 2, 0)
        ml.addWidget(self.cutChan, 2, 1)
        ml.addWidget(self.cutSpec, 2, 2, 1, 2)
        self.cutChan.currentIndexChanged.connect(lambda *_: self._show_cut())
        self.cutSpec.currentIndexChanged.connect(self._cut_changed)
        r = 3
        mb = QtWidgets.QHBoxLayout()
        self.processBtn = QtWidgets.QPushButton("Process")
        self.processBtn.setToolTip("build what is missing, then ROOT canvases of the runs chained")
        self.processBtn.clicked.connect(self.do_process)
        self.batchBtn = QtWidgets.QPushButton("Batch (PNG)")
        self.batchBtn.setToolTip("no canvases: PNGs and mon_*.root in root_data")
        self.batchBtn.clicked.connect(self.do_batch)
        self.editBtn = QtWidgets.QPushButton("Edit Monitor.C")
        self.editBtn.clicked.connect(self.edit_monitor)
        self.rdtCutBtn = QtWidgets.QPushButton("Recoil cuts")
        self.rdtCutBtn.setToolTip("draw the recoil dE-E cuts (one per telescope) on the runs picked, with the rdt corr. "
                                  "above, for the recoil-cut channel -> working/rdtCuts.root, set as its recoil cut "
                                  "(Solaris rdtcut --channel)")
        self.rdtCutBtn.clicked.connect(self.do_rdtcut)
        mb.addWidget(self.processBtn)
        mb.addWidget(self.batchBtn)
        mb.addWidget(self.rdtCutBtn)
        mb.addWidget(self.editBtn)
        ml.addLayout(mb, r, 0, 1, 4)
        ob = QtWidgets.QHBoxLayout()
        self.every = QtWidgets.QDoubleSpinBox(minimum=1, maximum=3600, decimals=0, suffix=" s")
        self.every.setToolTip("online: download + rebuild period")
        self.follow = QtWidgets.QCheckBox("follow latest")
        self.follow.setToolTip("the run being recorded (expInfo.jsonc); a new run restarts the session on it")
        self.onlineBtn = QtWidgets.QPushButton("Online ▶")
        self.onlineBtn.setCheckable(True)
        self.onlineBtn.clicked.connect(self.toggle_online)
        ob.addWidget(QtWidgets.QLabel("Online every"))
        ob.addWidget(self.every)
        ob.addWidget(self.follow)
        ob.addWidget(self.onlineBtn, 1)
        ml.addLayout(ob, r + 1, 0, 1, 4)
        side.addWidget(mBox, 4)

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

        for w in (self.window, self.threads, self.jobs, self.every):
            w.valueChanged.connect(self._changed)
        for w in (self.trace, self.eTag, self.rdtTag, self.caliSource):
            w.currentIndexChanged.connect(self._changed)
        self.caliThr.valueChanged.connect(self._changed)
        self.caliBatch.toggled.connect(lambda *_: self._update_buttons())
        self.follow.toggled.connect(self._changed)
        for cb in self.fixedCorr.values():
            cb.toggled.connect(self._changed)
        self.runsEdit.textChanged.connect(self._changed)
        self._saveTimer = QtCore.QTimer(self, singleShot=True, interval=800)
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
        self.every.setValue(float(m["onlineEverySec"]))
        self.follow.setChecked(bool(p["followLatest"]))
        self.runsEdit.setText(p["runs"])
        c = self.conf["cali"]
        self.caliSource.setCurrentIndex(max(0, self.caliSource.findData(c["source"])))
        self.caliThr.setValue(float(c["threshold"]))
        self._fill_tags(self.eTag, "e", m["eTag"])
        self._fill_tags(self.rdtTag, "rdt", m["rdtTag"])
        for key, cb in self.fixedCorr.items():
            cb.setChecked(bool(m[key]))
        self.recoilCuts = dict(m["recoilCuts"])
        self._fill_cut_widgets()
        self._update_corr_files()
        self.groups = [dict(g) for g in self.conf["runGroups"]]
        self._fill_groups()
        self._update_run_extras()

    def _fill_cut_widgets(self):
        """the channel list (config.jsonc, and keys of the file that match none) and the cut files"""
        self._cutSpecs = cut_objects(self.work)
        cur = self.cutChan.currentData()
        names = recoil_channels(self.work)
        self.cutChan.blockSignals(True)
        self.cutChan.clear()
        for n in names:
            self.cutChan.addItem(n, n)
        for n in self.recoilCuts:
            if n not in names:
                self.cutChan.addItem(f"{n}  (not in config)", n)
        i = self.cutChan.findData(cur)
        if i < 0:                                    # first: a channel that has a cut
            i = next((k for k in range(self.cutChan.count()) if self.cutChan.itemData(k) in self.recoilCuts), 0)
        self.cutChan.setCurrentIndex(i)
        self.cutChan.blockSignals(False)
        self._show_cut()

    def _show_cut(self):
        chan = self.cutChan.currentData()
        spec = self.recoilCuts.get(chan) if chan else None
        self.cutSpec.blockSignals(True)
        self.cutSpec.clear()
        self.cutSpec.addItem("no cut (no Ex)", None)
        self.cutSpec.addItem("none (no recoil requirement)", "none")
        for sp in getattr(self, "_cutSpecs", []):
            self.cutSpec.addItem(sp, sp)
        i = next((k for k in range(self.cutSpec.count()) if same_cut(self.cutSpec.itemData(k), spec)), -1)
        if i < 0:
            self.cutSpec.addItem(f"{spec}  (not found)", spec)
            i = self.cutSpec.count() - 1
        self.cutSpec.setCurrentIndex(i)
        self.cutSpec.setEnabled(chan is not None)
        self.cutSpec.blockSignals(False)

    def _cut_changed(self, *a):
        chan = self.cutChan.currentData()
        if not chan:
            return
        spec = self.cutSpec.currentData()
        if spec is None:
            self.recoilCuts.pop(chan, None)
        elif not same_cut(self.recoilCuts.get(chan), spec):
            self.recoilCuts[chan] = spec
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
                        "rdtTag": self.rdtTag.currentData() or "none",
                        "onlineEverySec": float(self.every.value()),
                        "recoilCuts": dict(self.recoilCuts)},
            "cali": {"source": self.caliSource.currentData(), "threshold": float(self.caliThr.value())},
            "panel": {"runs": self.runsEdit.text().strip(), "followLatest": self.follow.isChecked()},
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
        for f in (str(self._confPath), str(self.work)):
            if Path(f).exists() and f not in self._watch.files() + self._watch.directories():
                self._watch.addPath(f)

    def _file_changed(self):
        self._watch_paths()                          # a file replaced (editor, os.replace) drops out of the watch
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
        if conf == self._savedConf:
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
    def refresh(self):
        if self._worker is not None and self._worker.isRunning():
            return
        self._update_header()
        self._fill_tags(self.eTag, "e", self.eTag.currentData() or self.conf["monitor"]["eTag"])
        self._fill_tags(self.rdtTag, "rdt", self.rdtTag.currentData() or self.conf["monitor"]["rdtTag"])
        self._fill_cut_widgets()
        self._update_corr_files()
        self.refreshBtn.setEnabled(False)
        self._worker = TableWorker(self.repo, self.window.value(), self.trace.currentText(), self)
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
        host, remote, why = pipeline.source(self.repo, name)
        dl = f"download from {host}:{remote}" if host else why
        links = []
        for ln in ("data_raw", "root_data"):
            p = self.repo / ln
            links.append(f"{ln} → {os.readlink(p) if p.is_symlink() else p}")
        self.header.setText(f"<b>{name}</b> (branch {branch}) &nbsp; latest run: "
                            f"<b>{last if last is not None and last >= 0 else 'none'}</b><br>"
                            f"<small>{' &nbsp; '.join(links)}<br>{dl}</small>")

    def last_run(self):
        import expinfo
        try:
            return expinfo.load(self.repo / "data_raw" / expinfo.FILE_NAME)["runID"]
        except (OSError, ValueError):
            return None

    def _fill_table(self, rows, err):
        self.refreshBtn.setEnabled(True)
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

    def runs_arg(self):
        """the runs as command arguments, or None (message in the log)"""
        text = self.runsEdit.text().strip()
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
        a += ["--rdt-tag", self.rdtTag.currentData() or "none"]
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
        a = ["rdtcut", *runs, "--rdt-tag", self.rdtTag.currentData() or "none"]
        if self.cutChan.currentData():
            a += ["--channel", self.cutChan.currentData()]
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
            self._fill_tags(self.rdtTag, "rdt", self.rdtTag.currentData() or "none")
        for key, label, fixed in FIXED_CORR:
            if name == fixed:
                self.fixedCorr[key].setChecked(True)
        self._update_corr_files()
        self._changed()

    def online_args(self):
        if self.follow.isChecked():
            runs = []                                     # = last
        else:
            runs = self.runs_arg()
            if runs is None:
                return None
            if len(pipeline.parse_runs(runs)) != 1:
                self.buildLog.append("[online follows one run: pick one, or tick 'follow latest run']\n")
                return None
        return solaris_cmd("monitor", *runs, "--online", "--every", f"{self.every.value():g}", *self._monitor_opts())

    def toggle_online(self, on):
        if on:
            if self.rootLog.running():
                self.buildLog.append("[a ROOT session is open: Stop it first]\n")
                self.onlineBtn.setChecked(False)
                return
            args = self.online_args()
            if args is None:
                self.onlineBtn.setChecked(False)
                return
            self.save_settings()
            self.tabs.setCurrentWidget(self.rootLog)
            self._onlineActive = True
            self._rootKind = "online"
            self.rootLog.start(args)
        else:
            self._onlineActive = False
            self._followRestart = None
            self.rootLog.stop()
        self._update_buttons()

    def _root_line(self, line):
        w = CALI_WROTE.search(line)
        if w and getattr(self, "_rootKind", None) == "cali":
            self._cali_wrote(w.group(1))
        m = NEW_RUN.search(line)
        if m and getattr(self, "_onlineActive", False) and self.follow.isChecked():
            self._followRestart = int(m.group(1))
            self.rootLog.append(f"\n[follow latest: moving to run {self._followRestart:03d}]\n")
            self.rootLog.stop()

    def _root_done(self, code):
        if self._followRestart is not None and getattr(self, "_onlineActive", False):
            self._followRestart = None
            args = self.online_args()
            if args is not None:
                QtCore.QTimer.singleShot(500, lambda: self.rootLog.start(args))
                return
        self._onlineActive = False
        self._rootKind = None
        self._cali_steps(None)
        self.onlineBtn.setChecked(False)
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
        self.batchBtn.setEnabled(not b)
        self.rdtCutBtn.setEnabled(not b)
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
        if not r and self.onlineBtn.isChecked() and not getattr(self, "_onlineActive", False):
            self.onlineBtn.setChecked(False)
        self.onlineBtn.setText("Online ■" if self.onlineBtn.isChecked() else "Online ▶")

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
