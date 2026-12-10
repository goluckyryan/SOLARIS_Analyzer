"""Headless result-loading/plotting regressions; no ROOT executable required."""
import os
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "cleopatra"))

import numpy as np
import uproot
from PyQt6 import QtCore, QtWidgets
import solsim


class Checker(QtCore.QObject):
    changed = QtCore.pyqtSignal(object)

    def __init__(self):
        super().__init__()
        self.cfg = SimpleNamespace(gate="hit == 1", canvas=[["pEZ"]], thetaCMMax_deg=0,
                                   kinematicLines=False)


class ResultTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "transfer.root"
        self.checker = Checker()
        self.tab = solsim.SimResultTab(SimpleNamespace(path=self.path), self.checker)
        self.addCleanup(self.tab.deleteLater)
        self.addCleanup(self.tab._clear_result)
        self.arrays = {"hit": np.array([1, 1, 0]), "rID": np.zeros(3, dtype=int),
                       "ExID": np.zeros(3, dtype=int), "z": np.array([-50., 50., 0.]),
                       "thetaCM": np.array([10., 25., 90.]), "e": np.array([2., 3., 4.])}

    def write(self, arrays=None):
        arrays = self.arrays if arrays is None else arrays
        with uproot.recreate(self.path) as f:
            f.mktree("tree", arrays)

    def load(self):
        self.tab.load(self.path)
        # Real transfer.root supplies the reaction label through a ROOT TList.
        self.tab.cmb.blockSignals(True)
        self.tab.cmb.addItem("0: test", 0)
        self.tab.cmb.blockSignals(False)

    def assert_unavailable(self):
        self.assertIsNone(self.tab.data)
        self.assertIsNone(self.tab.tree)
        self.assertIsNone(self.tab._file)
        self.assertEqual(self.tab.cmb.count(), 0)
        self.assertEqual(self.tab.plot.fig.axes, [])
        self.assertEqual(self.tab.plot.views, {})
        self.assertIn("result unavailable", self.tab.lbl.text())
        self.assertIn("Regenerate", self.tab.info.toPlainText())
        self.assertEqual(self.tab.path, self.path)

    def test_reload_closes_old_file_and_failed_open_clears_display_then_recovers(self):
        self.write()
        self.load()
        self.tab.redraw()
        self.assertIn("gated 2", self.tab.info.toPlainText())
        old = self.tab._file
        with patch.object(old, "close", wraps=old.close) as close:
            self.tab.load(self.path)
            close.assert_called_once()
        old = self.tab._file
        with patch.object(old, "close", wraps=old.close) as close:
            with patch.object(uproot, "open", side_effect=OSError("incomplete output")):
                self.tab.load(self.path)
            close.assert_called_once()
        self.assert_unavailable()
        self.load()
        self.tab.redraw()
        self.assertEqual(len(self.tab.data["hit"]), 3)
        self.assertEqual(self.tab.pad_errors, [])
        self.assertEqual(len(self.tab.plot.fig.axes), 1)
        self.assertTrue(self.tab.plot.fig.axes[0].collections)

    def test_initial_branch_failure_closes_new_file(self):
        self.write({k: v for k, v in self.arrays.items() if k != "hit"})
        f = uproot.open(self.path)
        with patch.object(uproot, "open", return_value=f), patch.object(f, "close", wraps=f.close) as close:
            self.tab.load(self.path)
            close.assert_called_once()
        self.assert_unavailable()

    def test_lazy_read_errors_in_gate_context_and_pad_clear_result(self):
        for branch, gate in (("thetaCM", "thetaCM > 0"), ("z", "hit == 1"), ("e", "hit == 1")):
            with self.subTest(branch=branch):
                self.write()
                self.load()
                self.checker.cfg.gate = gate
                original = self.tab.tree.arrays

                def read(names, **kwargs):
                    if branch in names:
                        raise OSError("interrupted branch read")
                    return original(names, **kwargs)

                with patch.object(self.tab.tree, "arrays", side_effect=read):
                    self.tab.redraw()
                self.assert_unavailable()
                self.assertIn(branch, self.tab.info.toPlainText())

    def test_empty_and_nonfinite_selections_have_safe_ranges(self):
        for theta, gate, expected in (([10., 25., 90.], "hit < 0", 50.),
                                      ([np.nan, np.inf, 90.], "hit == 1", 50.),
                                      ([25., np.nan, 90.], "hit == 1", 30.)):
            with self.subTest(theta=theta, gate=gate):
                self.arrays["thetaCM"] = np.array(theta)
                self.arrays["z"] = np.array([np.nan, np.inf, 0.])
                self.write()
                self.load()
                self.checker.cfg.gate = gate
                self.tab.redraw()
                self.assertIsNotNone(self.tab.data)
                self.assertEqual(self.tab.pad_errors, [])
                self.assertEqual(self.tab._context(0)["thMax"], expected)
                self.assertEqual(self.tab._context(0)["z"], (-500., 500.))
                self.tab.plot.canvas.draw()

    def test_context_failure_clears_but_gate_typo_and_pad_error_remain_correctable(self):
        self.write()
        self.load()
        self.checker.cfg.gate = "hit === 1"
        self.tab.redraw()
        self.assertIsNotNone(self.tab.data)
        self.assertIn("gate in simChecker", self.tab.info.toPlainText())
        self.checker.cfg.gate = "hit == 1"
        with patch.object(self.tab, "_pad", side_effect=ValueError("bad plot option")):
            self.tab.redraw()
        self.assertIsNotNone(self.tab.data)
        self.assertIn("bad plot option", self.tab.pad_errors[0])
        with patch.object(self.tab, "_context", side_effect=ValueError("bad ranges")):
            self.tab.redraw()
        self.assert_unavailable()

    def test_idle_window_close_releases_result(self):
        class Window(QtWidgets.QMainWindow):
            closeEvent = solsim.MainWindow.closeEvent

        window = Window()
        self.addCleanup(window.deleteLater)
        window._closing = False
        window.setup = SimpleNamespace(maybe_save=Mock(return_value=True))
        proc = SimpleNamespace(running=lambda: False)
        window.sim = SimpleNamespace(proc=proc, checker=window.setup)
        window.dwba = SimpleNamespace(proc=proc, maybe_save=window.setup.maybe_save)
        window.res = self.tab
        self.write()
        self.load()
        f = self.tab._file
        with patch.object(f, "close", wraps=f.close) as close:
            window.close()
            close.assert_called_once()
        self.assertIsNone(self.tab.data)


if __name__ == "__main__":
    unittest.main()
