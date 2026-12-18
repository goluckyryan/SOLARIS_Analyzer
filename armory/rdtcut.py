#!/usr/bin/env python3
"""rdtcut: draw the recoil cuts (one per dE-E telescope) for the Monitor (analysis.jsonc monitor.recoilCuts).

Ported from digios Armory/RDTCutCreator.py (the drawing and editing as there). Run by `Solaris rdtcut RUNS`
(and the panel's Monitor group, "Recoil cuts"), in working/:

    rdtcut.py ../root_data/gen_run021.root [more files] [--channel NAME] [-o rdtCuts.root] [--name N]
              [--rdt-tag T] [--emin ..] [--emax ..] [--demin ..] [--demax ..] [--logz] [--no-grid]

Data: per entry ClassRecoil::Best() (in the event window), only the pairs with E and dE, values with the gain
match correction_rdt_<tag>.dat (default the Monitor's rdtTag in analysis.jsonc; none = raw):
the numbers the Monitor tests the cuts on (armory/RecoilCutData.h, through PyROOT, from libSolMonitor.so).
Sector s = recoil ID 2s (E) and 2s+1 (dE); the number of sectors comes from the data.

Saved: a TObjArray of TCutG, cut0 .. cut<n-1> (one per sector, x = E, y = dE) under --name in the -o file,
which is opened for update: other objects in it stay, an object of that name is replaced. --name defaults to
cut_<channel> with --channel, else cutList. With --channel (a config.jsonc channel name, e.g. 16N(d,p)17N) the
cut is also set in analysis.jsonc: monitor.recoilCuts["16N(d,p)17N"] = "rdtCuts.root:cut_16N_d_p_17N"
("rdtCuts.root" alone = its "cutList").

Window, for each sector in turn:
   left click          : add a vertex
   double-click        : close the cut (ONLY closes it)
   drag a vertex       : move it (closed cut)
   right-click vertex  : delete it (closed cut, >= 3 vertices kept); also Backspace / Delete over the vertex
   Backspace / Delete  : remove the last vertex (while drawing)            [Undo]
   C                   : clear, draw again                                 [Clear]
   E                   : load this sector's cut from the file (dashed gray) [Load old]
   S                   : skip this sector (no cut: it never passes)        [Skip]
   X                   : accept the closed cut, next sector                [Accept]
   close the window    : abort, nothing saved, the file untouched
After the last sector the cuts are saved and the window closes.
"""
import argparse
import os
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent


def _use_project_python():
    """Re-run with the repo's .venv Python (numpy, matplotlib, PyQt6), or $SOLARIS_PYTHON."""
    if os.environ.get("_SOLARIS_REEXEC"):
        return
    target = os.environ.get("SOLARIS_PYTHON") or str(_HERE.parent / ".venv" / "bin" / "python")
    if not os.path.isfile(target) or not os.access(target, os.X_OK):
        return
    if os.path.realpath(sys.prefix) == os.path.realpath(str(Path(target).parent.parent)):
        return
    os.environ["_SOLARIS_REEXEC"] = "1"
    os.execv(target, [target, str(Path(__file__).resolve())] + sys.argv[1:])


if __name__ == "__main__":
    _use_project_python()

import numpy as np  # noqa: E402
import matplotlib  # noqa: E402
from PyQt6 import QtCore, QtGui, QtWidgets  # noqa: E402

matplotlib.use("QtAgg")
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

NBIN = 500
PICK_PIXEL = 10                                    # vertex pick radius [pixel]
LINE_COLOR = ["black", "red", "green", "blue", "magenta", "darkorange", "cyan", "brown"]
ROOT_COLOR = [1, 2, 8, 4, 6, 807, 7, 28]
HELP = ("click: vertex | double-click: close | drag vertex: move | right-click vertex: delete | Backspace: undo | "
        "C: clear | E: load old | S: skip | X: accept")


# =============================================================================================== ROOT I/O
def import_root():
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    return ROOT


def load_data(ROOT, files, rdt_tag, entries):
    """(sector, E, dE) arrays of the full pairs, number of sectors, the gain file ("" = raw)"""
    lib = _HERE / "libSolMonitor.so"
    if not lib.is_file():
        raise RuntimeError(f"{lib} not found: make -C armory monitor")
    if ROOT.gSystem.Load(str(lib)) < 0:
        raise RuntimeError(f"cannot load {lib}")
    ROOT.gInterpreter.AddIncludePath(str(_HERE))
    ROOT.gInterpreter.Declare('#include "RecoilCutData.h"')
    d = ROOT.RecoilPairsForCut(",".join(files), "", rdt_tag, int(entries))
    if str(d.error):
        raise RuntimeError(str(d.error))
    sec = np.asarray(d.sector, dtype=int)
    e = np.asarray(d.e, dtype=float)
    de = np.asarray(d.de, dtype=float)
    return sec, e, de, int(d.nSector), int(d.entries), str(d.gainFile)


def load_existing_cuts(ROOT, file_name, name):
    """{sector: (x, y)} from the TObjArray (or a single TCutG = every sector) `name` in file_name"""
    cuts = {}
    if not file_name or not os.path.isfile(file_name):
        return cuts
    f = ROOT.TFile.Open(file_name)
    if not f or f.IsZombie():
        return cuts
    obj = f.Get(name)

    def xy(c):
        n = c.GetN()
        return (np.array([c.GetX()[k] for k in range(n)]), np.array([c.GetY()[k] for k in range(n)]))
    if obj and obj.InheritsFrom("TCutG"):
        cuts["all"] = xy(obj)
    elif obj and obj.InheritsFrom("TObjArray"):
        for i in range(obj.GetEntriesFast()):          # with the empty slots: index = sector
            c = obj.At(i)
            if c and c.InheritsFrom("TCutG"):
                cuts[i] = xy(c)
    f.Close()
    return cuts


def save_cuts(ROOT, file_name, name, polys):
    """polys[s] = [(x, y), ...] or None (skipped: an empty slot, that sector never passes)"""
    keep = []
    arr = ROOT.TObjArray()
    for i, verts in enumerate(polys):
        if verts is None:                               # an empty slot: the array keeps the sector positions
            continue
        pts = list(verts) + [verts[0]]                  # closed polygon
        old = ROOT.gROOT.GetListOfSpecials().FindObject(f"cut{i}")   # one read from the file: no "Replacing" warning
        if old:
            ROOT.gROOT.GetListOfSpecials().Remove(old)
        cut = ROOT.TCutG(f"cut{i}", len(pts))
        for k, (x, y) in enumerate(pts):
            cut.SetPoint(k, x, y)
        cut.SetVarX(f"E (sector {i}, recoil ID {2 * i})")
        cut.SetVarY(f"dE (recoil ID {2 * i + 1})")
        cut.SetTitle("")
        cut.SetLineColor(ROOT_COLOR[i % len(ROOT_COLOR)])
        arr.AddAtAndExpand(cut, i)
        keep.append(cut)
    f = ROOT.TFile(file_name, "UPDATE")
    if not f or f.IsZombie():
        raise RuntimeError(f"cannot write {file_name}")
    f.Delete(f"{name};*")                               # replace, not a new cycle
    arr.Write(name, ROOT.TObject.kSingleKey)
    f.Close()


# =============================================================================================== drawing
class CutCanvas:
    """histogram + cut drawing / editing; only the cut is redrawn on mouse move (blitting).
    on_status(text): when the state changes; on_done(): after the last sector"""

    def __init__(self, ROOT, data, nsec, args, fig, canvas, on_status=None, on_done=None):
        self.ROOT = ROOT
        self.sec, self.e, self.de = data
        self.nsec = nsec
        self.range = [args.emin, args.emax, args.demin, args.demax]
        self.logz = args.logz
        self.grid = args.grid
        self.output = args.output
        self.name = args.name
        self.existing = load_existing_cuts(ROOT, self.output, self.name)
        if self.existing:
            print(f" existing {self.output}:{self.name}: {len(self.existing)} cut(s) (dashed gray, E to edit)")
        self.on_status = on_status or (lambda text: None)
        self.on_done = on_done or (lambda: None)
        self.tel = 0
        self.polys = []          # per sector: [(x, y), ...] or None (skipped)
        self.verts = []          # current cut
        self.closed = False
        self.drag = None
        self.mouse = None
        self.finished = False
        self.bg = None
        self.toolbar = None
        self.fig = fig
        self.canvas = canvas
        self.ax = fig.add_subplot(111)
        fig.subplots_adjust(left=0.12, right=0.96, bottom=0.10, top=0.94)
        canvas.mpl_connect("button_press_event", self.on_press)
        canvas.mpl_connect("button_release_event", self.on_release)
        canvas.mpl_connect("motion_notify_event", self.on_motion)
        canvas.mpl_connect("draw_event", self.on_draw)
        self.start_sector()

    # ------------------------------------------------------------------ state
    def state_text(self):
        if self.finished:
            return "all sectors done"
        if not self.verts:
            return "click to start the cut (S: skip this sector)"
        if self.closed:
            return f"closed ({len(self.verts)} vertices): drag a vertex to move, right-click to delete, X to accept"
        return f"drawing ({len(self.verts)} vertices): double-click to close"

    def status(self, msg=None):
        if msg:
            print(f"   {msg}")
        self.on_status(msg if msg else self.state_text())

    # ------------------------------------------------------------------ drawing
    def start_sector(self):
        self.verts = []
        self.closed = False
        self.drag = None
        self.draw_hist()
        i = self.tel
        print(f"======== sector {i} (dE = ID {2 * i + 1} vs E = ID {2 * i}): click vertices, double-click to close, "
              f"X to accept, S to skip")
        self.status()

    def old_cut(self):
        return self.existing.get(self.tel, self.existing.get("all"))

    def draw_hist(self):
        i = self.tel
        ax = self.ax
        ax.clear()
        e0, e1, d0, d1 = self.range
        m = self.sec == i
        e, de = self.e[m], self.de[m]
        h, _, _ = np.histogram2d(e, de, bins=NBIN, range=[[e0, e1], [d0, d1]])
        n_in = int(h.sum())
        if n_in < 1000:
            inr = (e >= e0) & (e <= e1) & (de >= d0) & (de <= d1)
            ax.plot(e[inr], de[inr], ".", ms=2, color="k")
        else:
            hm = np.ma.masked_where(h.T == 0, h.T)
            norm = LogNorm(vmin=1, vmax=max(2, hm.max())) if self.logz else None
            ax.imshow(hm, origin="lower", extent=(e0, e1, d0, d1), aspect="auto", cmap="viridis", norm=norm,
                      interpolation="nearest")
        ax.set_xlim(e0, e1)
        ax.set_ylim(d0, d1)
        ax.set_xlabel(f"E  (recoil ID {2 * i})")
        ax.set_ylabel(f"dE  (recoil ID {2 * i + 1})")
        ax.set_title(f"recoil sector {i} of {self.nsec}: dE vs E", fontsize=11)
        if self.grid:
            ax.grid(True, color="gray", alpha=0.4, lw=0.5, ls="--")
            ax.set_axisbelow(False)
        ax.text(0.98, 0.98, f"pairs in range {n_in}", transform=ax.transAxes, ha="right", va="top", fontsize=9)
        old = self.old_cut()
        if old is not None:
            ax.plot(*old, "--", color="gray", lw=1, label=f"in {os.path.basename(self.output)}:{self.name} (E: edit)")
            ax.legend(loc="upper left", fontsize=8)
        color = LINE_COLOR[i % len(LINE_COLOR)]
        self.line, = ax.plot([], [], "-o", color=color, lw=2, ms=6, mfc="white", animated=True)
        self.rubber, = ax.plot([], [], ":", color=color, lw=1, animated=True)
        self.set_cut_data()
        self.bg = None
        self.canvas.draw_idle()

    def on_draw(self, event):
        self.bg = self.canvas.copy_from_bbox(self.ax.bbox)
        self.ax.draw_artist(self.line)
        self.ax.draw_artist(self.rubber)

    def set_cut_data(self):
        pts = list(self.verts)
        if self.closed and pts:
            pts = pts + [pts[0]]
        self.line.set_data([p[0] for p in pts], [p[1] for p in pts])
        if self.closed or not self.verts:
            self.rubber.set_data([], [])

    def blit_cut(self):
        self.set_cut_data()
        if self.bg is None:
            self.canvas.draw_idle()
            return
        self.canvas.restore_region(self.bg)
        self.ax.draw_artist(self.line)
        self.ax.draw_artist(self.rubber)
        self.canvas.blit(self.ax.bbox)

    # ------------------------------------------------------------------ actions
    def next_sector(self):
        self.tel += 1
        if self.tel < self.nsec:
            self.start_sector()
        else:
            self.finished = True
            self.status()
            self.on_done()

    def accept(self):
        if self.finished:
            return
        if not self.closed:
            self.status("no closed cut yet: double-click to close the cut first (S: skip this sector)")
            return
        self.polys.append(list(self.verts))
        print(f"   sector {self.tel}: cut accepted ({len(self.verts)} vertices)")
        self.next_sector()

    def skip(self):
        if self.finished:
            return
        self.polys.append(None)
        print(f"   sector {self.tel}: skipped (no cut: it never passes)")
        self.next_sector()

    def undo(self):
        if self.finished or not self.verts:
            return
        if self.closed:
            k = self.pick_at(*self.mouse) if self.mouse else None
            if k is None:
                self.status("closed cut: right-click a vertex (or Backspace with the mouse over it) to delete it")
            else:
                self.remove_vertex(k)
            return
        self.verts.pop()
        self.blit_cut()
        self.status()

    def remove_vertex(self, k):
        if len(self.verts) <= 3:
            self.status("a closed cut needs at least 3 vertices (C to clear and redraw)")
            return
        self.verts.pop(k)
        self.blit_cut()
        self.status()

    def clear(self):
        if self.finished:
            return
        self.verts = []
        self.closed = False
        self.blit_cut()
        self.status()

    def load_old(self):
        if self.finished:
            return
        old = self.old_cut()
        if old is None:
            self.status(f"no cut for sector {self.tel} in {self.output}:{self.name}")
            return
        pts = list(zip(*old))
        pts = [q for k, q in enumerate(pts) if k == 0 or q != pts[k - 1]]   # repeated points (ROOT editor)
        if len(pts) > 1 and pts[0] == pts[-1]:
            pts = pts[:-1]                                                    # stored closed
        self.verts = [(float(a), float(b)) for a, b in pts]
        self.closed = len(self.verts) >= 3
        self.blit_cut()
        self.status()

    def set_range(self, rng):
        if rng[0] >= rng[1] or rng[2] >= rng[3]:
            self.status("range needs min < max")
            return False
        if list(rng) != self.range:
            self.range = list(rng)
            self.draw_hist()
        return True

    def set_logz(self, on):
        if bool(on) != self.logz:
            self.logz = bool(on)
            self.draw_hist()

    def set_grid(self, on):
        if bool(on) != self.grid:
            self.grid = bool(on)
            self.draw_hist()

    def set_output(self, file_name, name):
        file_name, name = file_name.strip(), name.strip()
        if not file_name or not name or (file_name, name) == (self.output, self.name):
            return
        self.output, self.name = file_name, name
        self.existing = load_existing_cuts(self.ROOT, self.output, self.name)
        self.draw_hist()
        self.status()

    # ------------------------------------------------------------------ mouse
    def toolbar_active(self):
        tb = self.toolbar or getattr(self.canvas, "toolbar", None)
        return tb is not None and getattr(tb, "mode", "") != ""

    def pick_at(self, px, py):
        if not self.verts:
            return None
        pix = self.ax.transData.transform(np.array(self.verts))
        d = np.hypot(pix[:, 0] - px, pix[:, 1] - py)
        k = int(np.argmin(d))
        return k if d[k] < PICK_PIXEL else None

    def on_press(self, event):
        if self.finished or event.inaxes != self.ax or self.toolbar_active() or event.xdata is None:
            return
        if self.closed and event.button == 3:
            k = self.pick_at(event.x, event.y)
            if k is not None:
                self.remove_vertex(k)
            return
        if event.button != 1:
            return
        if self.closed:
            self.drag = self.pick_at(event.x, event.y)
            return
        if event.dblclick:                       # the 1st click of the double-click already added a vertex
            if len(self.verts) >= 3:
                self.closed = True
                self.blit_cut()
                self.status()
            else:
                self.status(f"need >= 3 vertices to close (have {len(self.verts)})")
            return
        self.verts.append((event.xdata, event.ydata))
        self.blit_cut()
        self.status()

    def on_release(self, event):
        self.drag = None

    def on_motion(self, event):
        if self.finished or event.inaxes != self.ax or event.xdata is None:
            self.mouse = None
            return
        self.mouse = (event.x, event.y)
        if self.drag is not None:
            self.verts[self.drag] = (event.xdata, event.ydata)
            self.blit_cut()
        elif self.verts and not self.closed:
            x0, y0 = self.verts[-1]
            self.rubber.set_data([x0, event.xdata], [y0, event.ydata])
            if self.bg is not None:
                self.canvas.restore_region(self.bg)
                self.ax.draw_artist(self.line)
                self.ax.draw_artist(self.rubber)
                self.canvas.blit(self.ax.bbox)


# =============================================================================================== window
class CutWindow(QtWidgets.QMainWindow):

    def __init__(self, ROOT, data, nsec, args, title):
        super().__init__()
        self.aborted = True
        self.setWindowTitle("Recoil cuts  |  " + title)
        self.resize(900, 1000)
        self.fig = Figure(figsize=(8, 8))
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.canvas.setFocusPolicy(QtCore.Qt.FocusPolicy.StrongFocus)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self.progress = QtWidgets.QLabel()
        self.progress.setStyleSheet("font-weight: bold; padding: 0 8px;")
        self.statusBar().addWidget(self.progress)
        self.message = QtWidgets.QLabel()
        self.statusBar().addWidget(self.message, 1)
        self.cc = CutCanvas(ROOT, data, nsec, args, self.fig, self.canvas, on_status=self.show_status, on_done=self.done)
        self.cc.toolbar = self.toolbar

        self.spins = []
        range_row = QtWidgets.QHBoxLayout()
        for k, name in enumerate(["E min", "E max", "dE min", "dE max"]):
            sp = QtWidgets.QDoubleSpinBox()
            sp.setRange(-1e7, 1e7)
            sp.setDecimals(2 if max(abs(v) for v in self.cc.range) < 100 else 0)
            sp.setSingleStep(max(abs(self.cc.range[1] - self.cc.range[0]), 1) / 20)
            sp.setKeyboardTracking(False)
            sp.setValue(self.cc.range[k])
            sp.setMinimumWidth(90)
            sp.valueChanged.connect(self.range_changed)
            sp.editingFinished.connect(self.canvas.setFocus)
            range_row.addWidget(QtWidgets.QLabel(name))
            range_row.addWidget(sp)
            range_row.addSpacing(8)
            self.spins.append(sp)
        self.logzBox = QtWidgets.QCheckBox("logz")
        self.logzBox.setChecked(self.cc.logz)
        self.logzBox.toggled.connect(lambda on: (self.cc.set_logz(on), self.canvas.setFocus()))
        range_row.addWidget(self.logzBox)
        self.gridBox = QtWidgets.QCheckBox("grid")
        self.gridBox.setChecked(self.cc.grid)
        self.gridBox.toggled.connect(lambda on: (self.cc.set_grid(on), self.canvas.setFocus()))
        range_row.addWidget(self.gridBox)
        range_row.addStretch(1)

        out_row = QtWidgets.QHBoxLayout()
        out_row.addWidget(QtWidgets.QLabel("Save to"))
        self.outEdit = QtWidgets.QLineEdit(self.cc.output)
        self.outEdit.editingFinished.connect(self.output_changed)
        out_row.addWidget(self.outEdit, 1)
        browse = QtWidgets.QPushButton("Browse...")
        browse.clicked.connect(self.browse)
        out_row.addWidget(browse)
        out_row.addWidget(QtWidgets.QLabel("name"))
        self.nameEdit = QtWidgets.QLineEdit(self.cc.name)
        self.nameEdit.setToolTip("the object in the file: analysis.jsonc recoilCuts \"<file>:<name>\"")
        self.nameEdit.setMaximumWidth(140)
        self.nameEdit.editingFinished.connect(self.output_changed)
        out_row.addWidget(self.nameEdit)

        act_row = QtWidgets.QHBoxLayout()
        for text, tip, func in [
                ("Undo  (Backspace)", "remove the last vertex while drawing\n(closed cut: right-click a vertex, or "
                                      "Backspace with the mouse over it, to delete it)", self.cc.undo),
                ("Clear  (C)", "clear the cut, draw again", self.cc.clear),
                ("Load old  (E)", "load this sector's cut from the file to edit it", self.cc.load_old),
                ("Skip  (S)", "no cut for this sector: it never passes", self.cc.skip)]:
            b = QtWidgets.QPushButton(text)
            b.setToolTip(tip)
            b.setFocusPolicy(QtCore.Qt.FocusPolicy.NoFocus)
            b.clicked.connect(func)
            act_row.addWidget(b)
        act_row.addStretch(1)
        self.acceptBtn = QtWidgets.QPushButton("Accept  (X)")
        self.acceptBtn.setToolTip("accept the closed cut, go to the next sector (saved after the last)")
        self.acceptBtn.setStyleSheet("font-weight: bold; padding: 4px 16px;")
        self.acceptBtn.setFocusPolicy(QtCore.Qt.FocusPolicy.NoFocus)
        self.acceptBtn.clicked.connect(self.cc.accept)
        act_row.addWidget(self.acceptBtn)

        help_label = QtWidgets.QLabel(HELP)
        help_label.setStyleSheet("color: gray;")
        lay = QtWidgets.QVBoxLayout()
        lay.addWidget(self.toolbar)
        lay.addWidget(self.canvas, 1)
        lay.addWidget(help_label)
        lay.addLayout(range_row)
        lay.addLayout(out_row)
        lay.addLayout(act_row)
        central = QtWidgets.QWidget()
        central.setLayout(lay)
        self.setCentralWidget(central)
        for seq, func in [("X", self.cc.accept), ("Shift+X", self.cc.accept), ("C", self.cc.clear),
                          ("Shift+C", self.cc.clear), ("E", self.cc.load_old), ("Shift+E", self.cc.load_old),
                          ("S", self.cc.skip), ("Shift+S", self.cc.skip),
                          ("Backspace", self.cc.undo), ("Delete", self.cc.undo)]:
            QtGui.QShortcut(QtGui.QKeySequence(seq), self).activated.connect(func)
        self.show_status(self.cc.state_text())
        self.canvas.setFocus()

    def show_status(self, text):
        cc = getattr(self, "cc", None)
        if cc is None:
            return
        self.progress.setText(f"sector {min(cc.tel, cc.nsec - 1)}  |  done {len(cc.polys)} / {cc.nsec}")
        over = "  (replaces it)" if cc.existing else ""
        self.message.setText(f"{text}     |  save to {cc.output}:{cc.name}{over}")

    def range_changed(self, *a):
        if not self.cc.set_range([sp.value() for sp in self.spins]):
            for sp, v in zip(self.spins, self.cc.range):
                sp.blockSignals(True)
                sp.setValue(v)
                sp.blockSignals(False)

    def output_changed(self):
        self.cc.set_output(self.outEdit.text(), self.nameEdit.text())
        self.outEdit.setText(self.cc.output)
        self.nameEdit.setText(self.cc.name)
        self.canvas.setFocus()

    def browse(self):
        name, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save the recoil cuts to", self.cc.output,
                                                        "ROOT file (*.root)")
        if name:
            if not name.endswith(".root"):
                name += ".root"
            self.outEdit.setText(name)
            self.output_changed()

    def done(self):
        self.aborted = False
        self.close()

    def closeEvent(self, event):
        cc = self.cc
        if self.aborted and (cc.polys or cc.verts):
            r = QtWidgets.QMessageBox.question(
                self, "Recoil cuts", f"Close without saving?\n{len(cc.polys)} sector(s) done will be discarded, "
                                     f"{cc.output} not changed.")
            if r != QtWidgets.QMessageBox.StandardButton.Yes:
                event.ignore()
                return
        event.accept()


# =============================================================================================== main
def _anaconf():
    """armory/anaconf.py, and the repo (working/ = here)"""
    for d in (_HERE, _HERE.parent / "cleopatra"):
        if str(d) not in sys.path:
            sys.path.insert(0, str(d))
    import anaconf
    return anaconf, Path.cwd().resolve().parent


def monitor_setting(key, fallback):
    """analysis.jsonc monitor.<key> (here = working/); fallback when there is none or it does not load"""
    try:
        anaconf, repo = _anaconf()
        if not anaconf.path_in(repo).is_file():
            return fallback
        return anaconf.load(repo)["monitor"][key]
    except Exception as err:                        # noqa: BLE001
        print(f"   (analysis.jsonc: {err}; {key} = {fallback})")
        return fallback


def set_recoil_cut(channel, spec):
    """monitor.recoilCuts[channel] = spec in analysis.jsonc; returns its path"""
    anaconf, repo = _anaconf()
    conf = anaconf.load(repo)
    cuts = dict(conf["monitor"]["recoilCuts"])
    cuts[channel] = spec
    conf["monitor"]["recoilCuts"] = cuts
    return anaconf.save(repo, {"monitor": conf["monitor"]})


def cut_name(channel):
    """the object name for a channel: 16N(d,p)17N -> cut_16N_d_p_17N"""
    import re
    return "cut_" + (re.sub(r"[^A-Za-z0-9.]+", "_", channel).strip("_").replace(".", "p") or "x")


def auto_range(v):
    """0 (or the 0.5 % point when negative) .. the 99.5 % point + 15 %"""
    if len(v) == 0:
        return 0.0, 1.0
    lo, hi = np.percentile(v, [0.5, 99.5])
    lo = min(0.0, lo)
    hi = hi + 0.15 * (hi - lo) if hi > lo else lo + 1.0
    return float(lo), float(hi)


def main(argv=None):
    p = argparse.ArgumentParser(prog="rdtcut.py", description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__.split("\n\n", 1)[1])
    p.add_argument("files", nargs="+", help="gen_runXXX.root files")
    p.add_argument("-o", "--output", default="rdtCuts.root", help="cut file (default rdtCuts.root, here)")
    p.add_argument("--channel", default="", help="the config.jsonc channel the cut is for: saved also to "
                                                 "analysis.jsonc monitor.recoilCuts (here = working/)")
    p.add_argument("-n", "--name", default="", help="object name in the file (default cut_<channel>, else cutList)")
    p.add_argument("--rdt-tag", default="", help="correction_rdt_<T>.dat here; none = raw "
                                                 "(default: analysis.jsonc monitor.rdtTag)")
    p.add_argument("--entries", type=int, default=-1, help="the first N entries only")
    for k in ("emin", "emax", "demin", "demax"):
        p.add_argument(f"--{k}", type=float, help="axis range (default from the data)")
    p.add_argument("--logz", action="store_true", help="log color scale")
    p.add_argument("--no-grid", dest="grid", action="store_false", help="grid lines off")
    p.add_argument("--report", default="", help=argparse.SUPPRESS)    # a file to receive "<file>:<name>" when saved
    args = p.parse_args(argv)
    if not args.name:
        args.name = cut_name(args.channel) if args.channel else "cutList"
    if not args.rdt_tag:
        args.rdt_tag = monitor_setting("rdtTag", "none")
    missing = [f for f in args.files if not os.path.isfile(f)]
    if missing:
        print(f"ERR file(s) not found: {missing}")
        return 1

    print("================ Recoil cuts ================")
    for f in args.files:
        print(f"   {f}")
    ROOT = import_root()
    try:
        sec, e, de, nsec, entries, gain = load_data(ROOT, args.files, args.rdt_tag, args.entries)
    except RuntimeError as err:
        print(f"ERR {err}")
        return 1
    print(f" {entries} entries, {len(e)} E-dE pairs, {nsec} sector(s); "
          f"{'gain match ' + gain if gain else 'raw values (rdtTag ' + args.rdt_tag + ')'}")
    if nsec <= 0:
        print("ERR no recoil sectors")
        return 1
    elo, ehi = auto_range(e)
    dlo, dhi = auto_range(de)
    args.emin = elo if args.emin is None else args.emin
    args.emax = ehi if args.emax is None else args.emax
    args.demin = dlo if args.demin is None else args.demin
    args.demax = dhi if args.demax is None else args.demax
    if args.emin >= args.emax or args.demin >= args.demax:
        print("ERR range needs min < max")
        return 1

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv[:1])
    title = ", ".join(os.path.basename(f) for f in args.files[:4]) + (" ..." if len(args.files) > 4 else "")
    win = CutWindow(ROOT, (sec, e, de), nsec, args, title)
    win.show()
    win.raise_()
    win.activateWindow()
    app.exec()
    cc = win.cc
    if win.aborted:
        print(f"====> window closed: nothing saved, {cc.output} not changed")
        return 0
    if all(v is None for v in cc.polys):
        print(f"====> every sector skipped: nothing saved, {cc.output} not changed")
        return 0
    try:
        save_cuts(ROOT, cc.output, cc.name, cc.polys)
    except RuntimeError as err:
        print(f"ERR {err}")
        return 1
    n = sum(v is not None for v in cc.polys)
    print(f"====> saved {n} cut(s) of {cc.nsec} sectors as \"{cc.name}\" in {cc.output}")
    out = Path(cc.output)
    if out.is_absolute() and out.resolve().parent == Path.cwd().resolve():
        out = Path(out.name)                            # the Monitor runs here (working/)
    spec = str(out) if cc.name == "cutList" else f"{out}:{cc.name}"
    if args.channel:
        try:
            where = set_recoil_cut(args.channel, spec)
            print(f"      {where}: monitor.recoilCuts[\"{args.channel}\"] = \"{spec}\"")
        except Exception as err:                    # noqa: BLE001  the cut is saved; only the setting failed
            print(f"ERR analysis.jsonc not updated: {err}")
            return 1
    else:
        print(f"      analysis.jsonc:  \"recoilCuts\": {{ \"<channel>\": \"{spec}\" }}   (or --channel NAME; the "
              f"Monitor lists its channels)")
    if args.report:
        Path(args.report).write_text(f"{os.path.abspath(cc.output)}:{cc.name}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
