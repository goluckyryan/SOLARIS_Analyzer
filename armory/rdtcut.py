#!/usr/bin/env python3
"""rdtcut: draw the recoil cuts (one per dE-E telescope) for the Monitor (analysis.jsonc monitor.recoilCuts).

Ported from digios Armory/RDTCutCreator.py (the drawing and editing as there). Run by `Solaris rdtcut RUNS`
(and the panel's Monitor group, "Recoil cuts"), in working/:

    rdtcut.py ../root_data/gen_run021.root [more files] [--cut NAME | --edit FILE[:OBJ]] [-o F] [--name N]
              [--emin ..] [--emax ..] [--demin ..] [--demax ..] [--logz] [--no-grid] [--with-array] [--no-array]

Data: per entry ClassRecoil::Best() (in the event window), only the pairs with E and dE, raw values:
the numbers the Monitor tests the cuts on (armory/RecoilCutData.h, through PyROOT, from libSolMonitor.so).
Sector s = recoil ID 2s (E) and 2s+1 (dE); the number of sectors comes from the data.
"with array" (checkbox, --with-array to start with it): only the pairs in time with a good array hit, the
Monitor's own test (it runs on the files, batch, with analysis.jsonc and config.jsonc here: simpleOnly,
skipDetID, eCal and x gates, a z, t_recoil - t_e in the time gate), so the view is its "dE vs E, in time with
an array hit". --no-array skips that run (faster). The cuts saved are the same whichever view they are drawn on.

Which cut: --cut NAME opens the cut analysis.jsonc monitor.recoilCuts["NAME"] points to ("file.root:obj", or
"file.root" = its cutList) and edits it; "none" or a name not there = a new cut rdtCuts.root:cut_<NAME>.
--edit FILE[:OBJ] opens any cut object; -o / --name set it directly; --save-to FILE[:OBJ]: Save writes there
instead (the opened one stays). Every sector starts from its cut in the file (a single TCutG = every sector:
saved as one per sector). No window: --copy FILE[:OBJ] --to FILE:OBJ copies a cut object as it is.

Saved: a TObjArray of TCutG, cut0 .. cut<n-1> (one per sector, x = E, y = dE; an empty slot = no cut, that
sector never passes) under the name in the file, opened for update: other objects stay; the object it replaces
is kept as <name>_prev (one back). Change "Save to" / "name" to save as a new object (the loaded one stays).
With --cut NAME, analysis.jsonc monitor.recoilCuts["NAME"] = the saved object ("rdtCuts.root:cut_17N", or
"rdtCuts.root" for a cutList; added last, or replacing that cut in place). The Monitor draws every cut and gives
each its own Ex (or Q); the first in the list is the main one.

Window:
   left click          : add a vertex (while drawing)
   double-click        : close the cut (ONLY closes it)
   drag a vertex       : move it (closed cut)
   click an edge       : add a vertex there, and drag it (closed cut)
   right-click vertex  : delete it (closed cut, >= 3 vertices kept); also Backspace / Delete over the vertex
   Backspace / Delete  : remove the last vertex (while drawing)                [Undo]
   C                   : clear, draw again                                     [Clear]
   E                   : this sector back to its cut in the file (dashed gray)  [Revert]
   S                   : no cut for this sector (it never passes), next        [No cut]
   X                   : keep this sector's cut, next; the last: save, close   [Accept]
   [  ]  or  ◀ ▶       : previous / next sector; the selector jumps to any (its state: unchanged, edited,
                         new, removed, no cut). Sectors never opened keep their cut.
   Ctrl+S              : save now, the window stays                            [Save]
   close the window    : unsaved changes: Save / Discard / Cancel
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
HELP = ("click: vertex | double-click: close | drag vertex: move | click edge: add vertex | right-click vertex: "
        "delete | Backspace: undo | C: clear | E: revert | S: no cut | X: accept | [ ]: sector | Ctrl+S: save")


# =============================================================================================== ROOT I/O
def import_root():
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    return ROOT


def load_data(ROOT, files, entries, with_array=True):
    """the full pairs: dict sec, e, de, withArray (arrays), nsec, entries, arrayOk, arrayWhy. with_array: the
    Monitor runs (analysis.jsonc, config.jsonc here) and flags each pair in time with a good array hit, as its
    "dE vs E, in time with an array hit"; when it cannot, arrayOk is False and arrayWhy says why"""
    lib = _HERE / "libSolMonitor.so"
    if not lib.is_file():
        raise RuntimeError(f"{lib} not found: make -C armory monitor")
    if ROOT.gSystem.Load(str(lib)) < 0:
        raise RuntimeError(f"cannot load {lib}")
    ROOT.gInterpreter.AddIncludePath(str(_HERE))
    ROOT.gInterpreter.Declare('#include "RecoilCutData.h"')
    d = ROOT.RecoilPairsForCut(",".join(files), int(entries), bool(with_array))
    if str(d.error):
        raise RuntimeError(str(d.error))
    return {"sec": np.asarray(d.sector, dtype=int), "e": np.asarray(d.e, dtype=float),
            "de": np.asarray(d.de, dtype=float), "withArray": np.asarray(d.withArray, dtype=bool),
            "nsec": int(d.nSector), "entries": int(d.entries), "arrayOk": bool(d.arrayOk),
            "arrayWhy": str(d.arrayWhy)}


def _clean(x, y):
    """(x, y) of a stored TCutG -> [(x, y), ...] as edited: repeated points (ROOT editor) and the closing point
    dropped; None with fewer than 3"""
    pts = [(float(a), float(b)) for a, b in zip(x, y)]
    pts = [q for k, q in enumerate(pts) if k == 0 or q != pts[k - 1]]
    if len(pts) > 1 and pts[0] == pts[-1]:
        pts = pts[:-1]
    return pts if len(pts) >= 3 else None


def load_existing_cuts(ROOT, file_name, name, nsec):
    """the cut `name` in file_name as one polygon per sector: (cuts, kind). cuts[s] = [(x, y), ...] or None;
    kind: "array" (TObjArray, index = sector), "single" (one TCutG = every sector), None (no such object)"""
    cuts = [None] * nsec
    if not file_name or not os.path.isfile(file_name):
        return cuts, None
    f = ROOT.TFile.Open(file_name)
    if not f or f.IsZombie():
        return cuts, None
    obj = f.Get(name)
    kind = None

    def xy(c):
        n = c.GetN()
        return _clean([c.GetX()[k] for k in range(n)], [c.GetY()[k] for k in range(n)])
    if obj and obj.InheritsFrom("TCutG"):
        kind = "single"
        p = xy(obj)
        cuts = [list(p) if p else None for _ in range(nsec)]
    elif obj and obj.InheritsFrom("TObjArray"):
        kind = "array"
        for i in range(min(obj.GetEntriesFast(), nsec)):    # with the empty slots: index = sector
            c = obj.At(i)
            if c and c.InheritsFrom("TCutG"):
                cuts[i] = xy(c)
    f.Close()
    return cuts, kind


def save_cuts(ROOT, file_name, name, polys, backup=True):
    """polys[s] = [(x, y), ...] or None (an empty slot: that sector never passes). The file is opened for update:
    other objects stay. backup: an object `name` already there is first copied to `name`_prev (replacing an older
    one). Returns True when a backup was made."""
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
    backed = False
    if backup:
        old = f.Get(name)
        if old:
            old = old.Clone()
            f.Delete(f"{name}_prev;*")
            old.Write(f"{name}_prev", ROOT.TObject.kSingleKey)
            backed = True
    f.Delete(f"{name};*")                               # replace, not a new cycle
    arr.Write(name, ROOT.TObject.kSingleKey)
    f.Close()
    return backed


def copy_cut(ROOT, src_file, src_name, dst_file, dst_name):
    """the cut object src_file:src_name, as it is, to dst_file:dst_name (opened for update; an object there is
    kept as dst_name_prev). Returns True when a backup was made; RuntimeError when the source is missing."""
    f = ROOT.TFile.Open(src_file)
    if not f or f.IsZombie():
        raise RuntimeError(f"cannot open {src_file}")
    obj = f.Get(src_name)
    if not obj or not (obj.InheritsFrom("TCutG") or obj.InheritsFrom("TObjArray")):
        f.Close()
        raise RuntimeError(f"no cut \"{src_name}\" in {src_file}")
    obj = obj.Clone()
    if obj.InheritsFrom("TObjArray"):
        obj.SetOwner(True)
    f.Close()
    g = ROOT.TFile(dst_file, "UPDATE")
    if not g or g.IsZombie():
        raise RuntimeError(f"cannot write {dst_file}")
    backed = False
    old = g.Get(dst_name)
    if old:
        old = old.Clone()
        g.Delete(f"{dst_name}_prev;*")
        old.Write(f"{dst_name}_prev", ROOT.TObject.kSingleKey)
        backed = True
    g.Delete(f"{dst_name};*")
    obj.Write(dst_name, ROOT.TObject.kSingleKey)
    g.Close()
    return backed


def spec_of(file_name, name):
    """the analysis.jsonc spec of a cut object: "rdtCuts.root" (its cutList) or "rdtCuts.root:cut_17N"; a file
    in this directory (working/) without its path"""
    out = Path(file_name)
    if out.is_absolute() and out.resolve().parent == Path.cwd().resolve():
        out = Path(out.name)
    return str(out) if name == "cutList" else f"{out}:{name}"


def parse_spec(spec):
    """"file.root[:obj]" -> (file, obj); obj defaults to cutList. None for "none" or not a .root spec"""
    spec = (spec or "").strip()
    if not spec or spec == "none" or ".root" not in spec:
        return None
    k = spec.rfind(":")
    if k > spec.find(".root"):
        return spec[:k], spec[k + 1:] or "cutList"
    return spec, "cutList"


# =============================================================================================== drawing
class CutCanvas:
    """histogram + cut drawing / editing; only the cut is redrawn on mouse move (blitting).
    Every sector starts from its cut in the file (source), so an existing cut is edited, not redrawn; any sector
    can be opened (goto); sectors never opened keep their cut. on_status(text): when the state changes;
    on_done(): Accept on the last sector (the window saves and closes)"""

    def __init__(self, ROOT, data, nsec, args, fig, canvas, on_status=None, on_done=None):
        self.ROOT = ROOT
        self.sec, self.e, self.de = data["sec"], data["e"], data["de"]
        self.inTime = data["withArray"]          # per pair: in time with a good array hit
        self.arrayOk = data["arrayOk"]
        self.withArray = bool(args.with_array) and self.arrayOk     # show only those
        self.nsec = nsec
        self.range = [args.emin, args.emax, args.demin, args.demax]
        self.logz = args.logz
        self.grid = args.grid
        self.output = args.output                # where Save writes
        self.name = args.name
        # what was loaded (the file's cut: "unchanged" is against it); --save-to: another object than Save's
        self.source = tuple(getattr(args, "load", None) or (args.output, args.name))
        self.orig, self.kind = load_existing_cuts(ROOT, self.source[0], self.source[1], nsec)
        if self.kind:
            n = sum(c is not None for c in self.orig)
            print(f" editing {self.source[0]}:{self.source[1]}: {n} cut(s) of {nsec} sector(s)"
                  + (" (one TCutG for every sector: saved as one per sector)" if self.kind == "single" else ""))
        else:
            print(f" new cut: {self.output}:{self.name}")
        self.cuts = [list(c) if c else None for c in self.orig]     # as edited, per sector
        self.saved = [list(c) if c else None for c in self.orig]    # what the file holds (dirty = differs)
        self.on_status = on_status or (lambda text: None)
        self.on_done = on_done or (lambda: None)
        self.tel = 0
        self.verts = []          # the open sector's cut, as being edited
        self.closed = False
        self.drag = None
        self.mouse = None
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
        self.load_sector(0)

    # ------------------------------------------------------------------ state
    def editing(self):
        return self.kind is not None

    def state_text(self):
        if not self.verts:
            return "no cut: click to start one (or ◀ ▶ to another sector)"
        if self.closed:
            return (f"closed ({len(self.verts)} vertices): drag a vertex to move, click an edge to add one, "
                    f"right-click a vertex to delete; X to accept")
        return f"drawing ({len(self.verts)} vertices): double-click to close"

    def status(self, msg=None):
        if msg:
            print(f"   {msg}")
        self.on_status(msg if msg else self.state_text())

    def editor_cut(self):
        """the open sector's cut as it would be kept: the polygon, None (no cut), or False (not closed yet)"""
        if self.closed:
            return list(self.verts)
        return None if not self.verts else False

    def current_cuts(self):
        """every sector, the open one as edited (False there when it is not closed)"""
        out = list(self.cuts)
        out[self.tel] = self.editor_cut()
        return out

    def sector_state(self, s):
        c = self.current_cuts()[s]
        o = self.orig[s]
        if c is False:
            return "drawing"
        if c == o:
            return "unchanged" if c is not None else "no cut"
        if o is None:
            return "new"
        return "removed" if c is None else "edited"

    def dirty(self):
        return self.current_cuts() != self.saved

    # ------------------------------------------------------------------ sectors
    def commit(self):
        """the open sector's cut into cuts; False (and a message) when it is drawn but not closed"""
        c = self.editor_cut()
        if c is False:
            self.status("close the cut first (double-click), or C to clear it")
            return False
        self.cuts[self.tel] = c
        return True

    def load_sector(self, s):
        self.tel = s
        c = self.cuts[s]
        self.verts = list(c) if c else []
        self.closed = bool(c)
        self.drag = None
        self.draw_hist()
        print(f"======== sector {s} (dE = ID {2 * s + 1} vs E = ID {2 * s}): {self.sector_state(s)}")
        self.status()

    def goto(self, s):
        if s == self.tel or not 0 <= s < self.nsec:
            return True
        if not self.commit():
            return False
        self.load_sector(s)
        return True

    def old_cut(self):
        o = self.orig[self.tel]
        return None if o is None else ([p[0] for p in o] + [o[0][0]], [p[1] for p in o] + [o[0][1]])

    def draw_hist(self):
        i = self.tel
        ax = self.ax
        ax.clear()
        e0, e1, d0, d1 = self.range
        m = self.sec == i
        nAll = int(m.sum())
        if self.withArray:
            m = m & self.inTime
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
        which = f"with array: {int(m.sum())} of {nAll} pairs" if self.withArray else f"all {nAll} pairs"
        ax.set_title(f"recoil sector {i} of {self.nsec}: dE vs E, {which}", fontsize=11)
        if self.grid:
            ax.grid(True, color="gray", alpha=0.4, lw=0.5, ls="--")
            ax.set_axisbelow(False)
        ax.text(0.98, 0.98, f"pairs in range {n_in}", transform=ax.transAxes, ha="right", va="top", fontsize=9)
        old = self.old_cut()
        if old is not None:
            ax.plot(*old, "--", color="gray", lw=1, label="in the file (E: revert to it)")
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
    def advance(self):
        """after Accept / No cut: the next sector, or done after the last"""
        if self.tel + 1 < self.nsec:
            self.load_sector(self.tel + 1)
        else:
            self.status("last sector done")
            self.on_done()

    def accept(self):
        if not self.closed:
            self.status("no closed cut yet: double-click to close it (S: no cut for this sector)")
            return
        self.commit()
        print(f"   sector {self.tel}: cut kept ({len(self.verts)} vertices)")
        self.advance()

    def skip(self):
        self.verts = []
        self.closed = False
        self.commit()
        print(f"   sector {self.tel}: no cut (it never passes)")
        self.advance()

    def undo(self):
        if not self.verts:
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
        self.verts = []
        self.closed = False
        self.blit_cut()
        self.status()

    def revert(self):
        """the open sector back to its cut in the file"""
        o = self.orig[self.tel]
        self.verts = list(o) if o else []
        self.closed = bool(o)
        self.blit_cut()
        self.status("reverted to the file's cut" if o else "the file has no cut for this sector")

    def mark_saved(self, output, name):
        """after a save: the file is now the reference (unchanged / revert / the dashed outline)"""
        self.commit()
        self.saved = [list(c) if c else None for c in self.cuts]
        self.orig = [list(c) if c else None for c in self.cuts]
        self.source = (output, name)
        self.kind = "array"
        self.draw_hist()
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

    def set_with_array(self, on):
        on = bool(on) and self.arrayOk
        if on != self.withArray:
            self.withArray = on
            self.draw_hist()

    def set_grid(self, on):
        if bool(on) != self.grid:
            self.grid = bool(on)
            self.draw_hist()

    def set_output(self, file_name, name):
        """where Save writes (Save as): the cuts being edited are kept"""
        file_name, name = file_name.strip(), name.strip()
        if file_name and name:
            self.output, self.name = file_name, name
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

    def pick_edge(self, px, py):
        """the closed cut's edge k (vertex k to k+1) within PICK_PIXEL of (px, py), the nearest; None"""
        if len(self.verts) < 3:
            return None
        a = self.ax.transData.transform(np.array(self.verts))
        b = np.roll(a, -1, axis=0)
        ab = b - a
        L2 = np.maximum((ab ** 2).sum(axis=1), 1e-12)
        t = np.clip(((px - a[:, 0]) * ab[:, 0] + (py - a[:, 1]) * ab[:, 1]) / L2, 0, 1)
        d = np.hypot(a[:, 0] + t * ab[:, 0] - px, a[:, 1] + t * ab[:, 1] - py)
        k = int(np.argmin(d))
        return k if d[k] < PICK_PIXEL else None

    def on_press(self, event):
        if event.inaxes != self.ax or self.toolbar_active() or event.xdata is None:
            return
        if self.closed and event.button == 3:
            k = self.pick_at(event.x, event.y)
            if k is not None:
                self.remove_vertex(k)
            return
        if event.button != 1:
            return
        if self.closed:
            k = self.pick_at(event.x, event.y)
            if k is None:                        # on an edge: a new vertex there, dragged from now
                j = self.pick_edge(event.x, event.y)
                if j is not None:
                    self.verts.insert(j + 1, (event.xdata, event.ydata))
                    k = j + 1
                    self.blit_cut()
                    self.status()
            self.drag = k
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
        if self.drag is not None:
            self.status()
        self.drag = None

    def on_motion(self, event):
        if event.inaxes != self.ax or event.xdata is None:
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


class CutWindow(QtWidgets.QMainWindow):
    """the cut window; Save writes the cuts (and analysis.jsonc with --cut), any time; Accept on the last
    sector saves and closes"""

    def __init__(self, ROOT, data, nsec, args, title):
        super().__init__()
        self.ROOT = ROOT
        self.args = args
        self.setWindowTitle("Recoil cuts  |  " + title)
        self.resize(900, 1040)
        self.fig = Figure(figsize=(8, 8))
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.canvas.setFocusPolicy(QtCore.Qt.FocusPolicy.StrongFocus)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self.progress = QtWidgets.QLabel()
        self.progress.setStyleSheet("font-weight: bold; padding: 0 8px;")
        self.statusBar().addWidget(self.progress)
        self.message = QtWidgets.QLabel()
        self.statusBar().addWidget(self.message, 1)
        self.header = QtWidgets.QLabel()
        self.header.setStyleSheet("font-size: 13px; padding: 2px 4px;")
        self.sectorBox = QtWidgets.QComboBox()   # before the canvas: show_status fills it
        self.cc = CutCanvas(ROOT, data, nsec, args, self.fig, self.canvas, on_status=self.show_status, on_done=self.done)
        self.cc.toolbar = self.toolbar

        #--- sectors: ◀ [sector k: state] ▶
        sec_row = QtWidgets.QHBoxLayout()
        self.prevBtn = QtWidgets.QPushButton("◀")
        self.prevBtn.setToolTip("previous sector  ( [ )")
        self.nextBtn = QtWidgets.QPushButton("▶")
        self.nextBtn.setToolTip("next sector  ( ] )")
        for b in (self.prevBtn, self.nextBtn):
            b.setFocusPolicy(QtCore.Qt.FocusPolicy.NoFocus)
            b.setMaximumWidth(40)
        self.prevBtn.clicked.connect(lambda: self.go(self.cc.tel - 1))
        self.nextBtn.clicked.connect(lambda: self.go(self.cc.tel + 1))
        self.sectorBox.setFocusPolicy(QtCore.Qt.FocusPolicy.NoFocus)
        self.sectorBox.setMinimumWidth(220)
        self.sectorBox.activated.connect(self.go)
        sec_row.addWidget(QtWidgets.QLabel("sector"))
        sec_row.addWidget(self.prevBtn)
        sec_row.addWidget(self.sectorBox)
        sec_row.addWidget(self.nextBtn)
        sec_row.addSpacing(16)
        sec_row.addWidget(self.header, 1)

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
        self.arrayBox = QtWidgets.QCheckBox("with array")
        self.arrayBox.setChecked(self.cc.withArray)
        self.arrayBox.setEnabled(self.cc.arrayOk)
        self.arrayBox.setToolTip(
            "only the pairs in time with a good array hit, as the Monitor's \"dE vs E, in time with an array hit\":\n"
            "simpleOnly, skipDetID, eCal and x gates, a z, and t_recoil - t_e in the time gate (analysis.jsonc)"
            if self.cc.arrayOk else f"not available: {data['arrayWhy']}")
        self.arrayBox.toggled.connect(lambda on: (self.cc.set_with_array(on), self.canvas.setFocus()))
        range_row.addWidget(self.arrayBox)
        range_row.addStretch(1)

        out_row = QtWidgets.QHBoxLayout()
        out_row.addWidget(QtWidgets.QLabel("Save to"))
        self.outEdit = QtWidgets.QLineEdit(self.cc.output)
        self.outEdit.setToolTip("change the file or the name to save as a new object (the loaded one stays)")
        self.outEdit.editingFinished.connect(self.output_changed)
        out_row.addWidget(self.outEdit, 1)
        browse = QtWidgets.QPushButton("Browse...")
        browse.clicked.connect(self.browse)
        out_row.addWidget(browse)
        out_row.addWidget(QtWidgets.QLabel("name"))
        self.nameEdit = QtWidgets.QLineEdit(self.cc.name)
        self.nameEdit.setToolTip("the object in the file: analysis.jsonc recoilCuts \"<file>:<name>\" "
                                 "(cutList = \"<file>\")")
        self.nameEdit.setMaximumWidth(160)
        self.nameEdit.editingFinished.connect(self.output_changed)
        out_row.addWidget(self.nameEdit)

        act_row = QtWidgets.QHBoxLayout()
        for text, tip, func in [
                ("Undo  (Backspace)", "remove the last vertex while drawing\n(closed cut: right-click a vertex, or "
                                      "Backspace with the mouse over it, to delete it)", self.cc.undo),
                ("Clear  (C)", "clear the cut, draw again", self.cc.clear),
                ("Revert  (E)", "this sector back to its cut in the file (the dashed outline)", self.cc.revert),
                ("No cut  (S)", "no cut for this sector (it never passes), next sector", self.cc.skip)]:
            b = QtWidgets.QPushButton(text)
            b.setToolTip(tip)
            b.setFocusPolicy(QtCore.Qt.FocusPolicy.NoFocus)
            b.clicked.connect(func)
            act_row.addWidget(b)
        act_row.addStretch(1)
        self.saveBtn = QtWidgets.QPushButton("Save  (Ctrl+S)")
        self.saveBtn.setToolTip("write every sector now (the old object is kept as <name>_prev); the window stays")
        self.saveBtn.setFocusPolicy(QtCore.Qt.FocusPolicy.NoFocus)
        self.saveBtn.clicked.connect(self.save)
        act_row.addWidget(self.saveBtn)
        self.acceptBtn = QtWidgets.QPushButton("Accept  (X)")
        self.acceptBtn.setToolTip("keep this sector's cut, next sector; on the last one: save and close")
        self.acceptBtn.setStyleSheet("font-weight: bold; padding: 4px 16px;")
        self.acceptBtn.setFocusPolicy(QtCore.Qt.FocusPolicy.NoFocus)
        self.acceptBtn.clicked.connect(self.cc.accept)
        act_row.addWidget(self.acceptBtn)

        help_label = QtWidgets.QLabel(HELP)
        help_label.setStyleSheet("color: gray;")
        lay = QtWidgets.QVBoxLayout()
        lay.addLayout(sec_row)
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
                          ("Shift+C", self.cc.clear), ("E", self.cc.revert), ("Shift+E", self.cc.revert),
                          ("S", self.cc.skip), ("Shift+S", self.cc.skip), ("Ctrl+S", self.save),
                          ("[", lambda: self.go(self.cc.tel - 1)), ("]", lambda: self.go(self.cc.tel + 1)),
                          ("Backspace", self.cc.undo), ("Delete", self.cc.undo)]:
            QtGui.QShortcut(QtGui.QKeySequence(seq), self).activated.connect(func)
        self.show_status(self.cc.state_text())
        self.canvas.setFocus()

    def go(self, s):
        self.cc.goto(s)
        self.canvas.setFocus()

    def show_status(self, text):
        cc = getattr(self, "cc", None)
        if cc is None:
            return
        self.sectorBox.blockSignals(True)
        self.sectorBox.clear()
        for s in range(cc.nsec):
            self.sectorBox.addItem(f"sector {s}: {cc.sector_state(s)}")
        self.sectorBox.setCurrentIndex(cc.tel)
        self.sectorBox.blockSignals(False)
        self.prevBtn.setEnabled(cc.tel > 0)
        self.nextBtn.setEnabled(cc.tel + 1 < cc.nsec)
        src = f"{cc.source[0]}:{cc.source[1]}"
        dst = f"{cc.output}:{cc.name}"
        head = (f"<b>editing</b> {src}" if cc.editing() else f"<b>new cut</b> {dst}")
        if cc.editing() and dst != src:
            head += f"  →  <b>save as</b> {dst}"
        if cc.kind == "single":
            head += "  <span style='color:gray'>(one TCutG for every sector: saved as one per sector)</span>"
        self.header.setText(head)
        changed = [s for s in range(cc.nsec) if cc.sector_state(s) not in ("unchanged", "no cut")]
        self.progress.setText(f"sector {cc.tel} of {cc.nsec}" + ("  |  unsaved" if cc.dirty() else "  |  saved"
                                                                 if cc.editing() else ""))
        self.message.setText(text + (f"     |  changed: sector {', '.join(map(str, changed))}" if changed else ""))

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

    def save(self):
        """write every sector to output:name (the old object -> name_prev), analysis.jsonc with --cut; False when
        nothing is written"""
        cc = self.cc
        polys = cc.current_cuts()
        if any(p is False for p in polys):
            cc.status("close the cut first (double-click), or C to clear it: nothing saved")
            return False
        if all(p is None for p in polys):
            cc.status("every sector has no cut: nothing saved")
            return False
        try:
            backed = save_cuts(self.ROOT, cc.output, cc.name, polys)
        except RuntimeError as err:
            cc.status(f"ERR {err}")
            return False
        n = sum(p is not None for p in polys)
        print(f"====> saved {n} cut(s) of {cc.nsec} sectors as \"{cc.name}\" in {cc.output}"
              + (f" (the old one kept as \"{cc.name}_prev\")" if backed else ""))
        if cc.kind == "single":
            print("      the single TCutG (every sector) is now one cut per sector")
        spec = spec_of(cc.output, cc.name)
        if self.args.cut:
            try:
                where = set_recoil_cut(self.args.cut, spec)
                print(f"      {where}: monitor.recoilCuts[\"{self.args.cut}\"] = \"{spec}\"")
            except Exception as err:                    # noqa: BLE001  the cut is saved; only the setting failed
                print(f"ERR analysis.jsonc not updated: {err}")
        else:
            print(f"      analysis.jsonc:  \"recoilCuts\": {{ \"<name>\": \"{spec}\" }}   (or --cut NAME)")
        if self.args.report:
            Path(self.args.report).write_text(f"{os.path.abspath(cc.output)}:{cc.name}\n")
        cc.mark_saved(cc.output, cc.name)
        cc.status(f"saved to {cc.output}:{cc.name}" + (f" (old one: {cc.name}_prev)" if backed else ""))
        return True

    def done(self):
        """Accept on the last sector: save, then close"""
        if self.save():
            self.close()

    def closeEvent(self, event):
        cc = self.cc
        if cc.dirty():
            r = QtWidgets.QMessageBox.question(
                self, "Recoil cuts", f"Save the changes to {cc.output}:{cc.name}?",
                QtWidgets.QMessageBox.StandardButton.Save | QtWidgets.QMessageBox.StandardButton.Discard
                | QtWidgets.QMessageBox.StandardButton.Cancel, QtWidgets.QMessageBox.StandardButton.Save)
            if r == QtWidgets.QMessageBox.StandardButton.Cancel or (
                    r == QtWidgets.QMessageBox.StandardButton.Save and not self.save()):
                event.ignore()
                return
            if r == QtWidgets.QMessageBox.StandardButton.Discard:
                print(f"====> closed: changes discarded, {cc.output} not changed by them")
        event.accept()


# =============================================================================================== main
def _anaconf():
    """armory/anaconf.py, and the repo (working/ = here)"""
    for d in (_HERE, _HERE.parent / "cleopatra"):
        if str(d) not in sys.path:
            sys.path.insert(0, str(d))
    import anaconf
    return anaconf, Path.cwd().resolve().parent


def set_recoil_cut(name, spec):
    """monitor.recoilCuts[name] = spec in analysis.jsonc (in place, else last); returns its path"""
    anaconf, repo = _anaconf()
    conf = anaconf.load(repo)
    cuts = dict(conf["monitor"]["recoilCuts"])
    cuts[name] = spec
    conf["monitor"]["recoilCuts"] = cuts
    return anaconf.save(repo, {"monitor": conf["monitor"]})


def cut_name(name):
    """the object name for a cut name: 17N -> cut_17N, 16N(d,p)17N -> cut_16N_d_p_17N"""
    import re
    return "cut_" + (re.sub(r"[^A-Za-z0-9.]+", "_", name).strip("_").replace(".", "p") or "x")


def auto_range(v):
    """0 (or the 0.5 % point when negative) .. the 99.5 % point + 15 %"""
    if len(v) == 0:
        return 0.0, 1.0
    lo, hi = np.percentile(v, [0.5, 99.5])
    lo = min(0.0, lo)
    hi = hi + 0.15 * (hi - lo) if hi > lo else lo + 1.0
    return float(lo), float(hi)


def resolve_target(args):
    """(file, name, why) of the cut to open: -o / --name as given; --edit FILE[:OBJ]; --cut NAME: the object its
    analysis.jsonc spec points to (edited), else (none / a new name) rdtCuts.root:cut_<NAME>; else
    rdtCuts.root:cutList"""
    if args.edit:
        t = parse_spec(args.edit)
        if t is None:
            raise ValueError(f"--edit needs FILE.root or FILE.root:OBJ, got \"{args.edit}\"")
        return t[0], t[1], "--edit"
    if args.cut and args.output is None and not args.name:
        try:
            anaconf, repo = _anaconf()
            spec = anaconf.load(repo)["monitor"]["recoilCuts"].get(args.cut)
        except Exception as err:                    # noqa: BLE001  no analysis.jsonc: a new cut
            spec = None
            print(f"   analysis.jsonc not read ({err}): a new cut")
        t = parse_spec(spec)
        if t is not None:
            return t[0], t[1], f"analysis.jsonc recoilCuts[\"{args.cut}\"] = \"{spec}\""
    out = args.output or "rdtCuts.root"
    name = args.name or (cut_name(args.cut) if args.cut else "cutList")
    return out, name, "new" if args.cut else "default"


def main(argv=None):
    p = argparse.ArgumentParser(prog="rdtcut.py", description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__.split("\n\n", 1)[1])
    p.add_argument("files", nargs="*", help="gen_runXXX.root files")
    p.add_argument("--copy", metavar="FILE[:OBJ]", help="no window: copy this cut object --to another (the panel's "
                                                       "Edit, move to another file)")
    p.add_argument("--to", metavar="FILE:OBJ", help="with --copy: where to (an object there is kept as OBJ_prev)")
    p.add_argument("--save-to", metavar="FILE[:OBJ]", help="Save writes here (the cut opened stays as it is)")
    p.add_argument("--cut", default="", help="the cut's name (any, e.g. 17N): its analysis.jsonc cut is edited "
                                             "(a new name: a new cut), and set there when saved (here = working/)")
    p.add_argument("--edit", default="", metavar="FILE[:OBJ]", help="open this cut object (OBJ default cutList)")
    p.add_argument("-o", "--output", default=None, help="cut file (default rdtCuts.root, here)")
    p.add_argument("-n", "--name", default="", help="object name in the file (default cut_<cut>, else cutList)")
    p.add_argument("--entries", type=int, default=-1, help="the first N entries only")
    for k in ("emin", "emax", "demin", "demax"):
        p.add_argument(f"--{k}", type=float, help="axis range (default from the data)")
    p.add_argument("--logz", action="store_true", help="log color scale")
    p.add_argument("--no-grid", dest="grid", action="store_false", help="grid lines off")
    p.add_argument("--with-array", action="store_true", help="start with only the pairs in time with an array hit")
    p.add_argument("--no-array", dest="array_test", action="store_false",
                   help="do not run the Monitor for the array test (faster; no \"with array\")")
    p.add_argument("--report", default="", help=argparse.SUPPRESS)    # a file to receive "<file>:<name>" when saved
    args = p.parse_args(argv)
    if args.copy:
        src, dst = parse_spec(args.copy), parse_spec(args.to or "")
        if src is None or dst is None:
            print("ERR --copy FILE[:OBJ] --to FILE[:OBJ]")
            return 1
        try:
            backed = copy_cut(import_root(), src[0], src[1], dst[0], dst[1])
        except RuntimeError as err:
            print(f"ERR {err}")
            return 1
        print(f"copied {src[0]}:{src[1]} -> {dst[0]}:{dst[1]}" + (f" (the old one kept as {dst[1]}_prev)" if backed else ""))
        return 0
    if not args.files:
        p.error("the gen_runXXX.root files are needed (or --copy)")
    try:
        args.output, args.name, how = resolve_target(args)
    except ValueError as err:
        print(f"ERR {err}")
        return 1
    if args.save_to:
        t = parse_spec(args.save_to)
        if t is None:
            print(f"ERR --save-to needs FILE.root or FILE.root:OBJ, got \"{args.save_to}\"")
            return 1
        args.load = (args.output, args.name)
        args.output, args.name = t
        how += f"; saved to {args.output}:{args.name}"
    missing = [f for f in args.files if not os.path.isfile(f)]
    if missing:
        print(f"ERR file(s) not found: {missing}")
        return 1

    print("================ Recoil cuts ================")
    for f in args.files:
        print(f"   {f}")
    print(f" cut: {args.output}:{args.name}  ({how})")
    ROOT = import_root()
    try:
        data = load_data(ROOT, args.files, args.entries, args.array_test)
    except RuntimeError as err:
        print(f"ERR {err}")
        return 1
    e, de, nsec, entries = data["e"], data["de"], data["nsec"], data["entries"]
    print(f" {entries} entries, {len(e)} E-dE pairs, {nsec} sector(s)"
          + (f", {int(data['withArray'].sum())} in time with an array hit" if data["arrayOk"]
             else f"; with array: not available ({data['arrayWhy']})"))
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
    win = CutWindow(ROOT, data, nsec, args, title)
    win.show()
    win.raise_()
    win.activateWindow()
    app.exec()
    return 0


if __name__ == "__main__":
    sys.exit(main())
