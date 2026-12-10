"""Delayed IAEA callback regressions without network requests or ROOT.

    .venv/bin/python -m unittest discover -s tests/solsim -p test_iaea.py -v
"""
import copy
import os
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "cleopatra"))

from PyQt6 import QtCore, QtWidgets
import solsim


class DelayedWorker(QtCore.QObject):
    finished_with = QtCore.pyqtSignal(object, object)

    def __init__(self, job, parent):
        super().__init__(parent)

    def start(self):
        pass


class IaeaTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.tab = solsim.KinematicsTab()
        self.addCleanup(self.tab.deleteLater)
        # Keep these tests independent of plotting, mass tables and config fixtures.
        for method in ("_fill_widgets", "_refresh_combo", "_update_status", "redraw"):
            setattr(self.tab, method, Mock())
        self.addCleanup(self.tab.redraw_timer.stop)
        reactions = [SimpleNamespace(name="first", heavyA=33, heavyZ=14, levels=[[0.0, 1, 1, 0.02]]),
                     SimpleNamespace(name="second", heavyA=31, heavyZ=13, levels=[[0.0, 1, 1, 0.01]])]
        self.tab.cfg = self.tab.dcfg = SimpleNamespace(reactions=reactions)
        self.tab.design = {"reactions": [{"light": "p"}, {"light": "3He"}]}
        self.tab.synced = copy.deepcopy(self.tab.design)
        self.tab.cmb.blockSignals(True)
        self.tab.cmb.addItems([r.name for r in reactions])
        self.tab.cmb.setCurrentIndex(0)
        self.tab.cmb.blockSignals(False)
        worker_patch = patch.object(solsim, "Worker", DelayedWorker)
        worker_patch.start()
        self.addCleanup(worker_patch.stop)
        warning_patch = patch.object(QtWidgets.QMessageBox, "warning")
        self.warning = warning_patch.start()
        self.addCleanup(warning_patch.stop)
        self.result = ("33Si", [SimpleNamespace(Ex=0.0, jp="1/2+"), SimpleNamespace(Ex=1.5, jp="3/2+")],
                       {"fetched": False, "path": "fake-cache"})

    def start(self):
        self.tab._load_iaea()
        self.assertFalse(self.tab.btn_iaea.isEnabled())
        return self.tab._worker

    def assert_discarded(self, worker, error=None):
        before = copy.deepcopy(self.tab.levels)
        worker.finished_with.emit(self.result, error)
        self.assertEqual(self.tab.levels, before)
        self.assertTrue(self.tab.btn_iaea.isEnabled())
        self.assertEqual(self.tab.btn_iaea.text(), "Load IAEA levels")
        self.assertIn("discarded", self.tab.lbl_lv.text())
        self.warning.assert_not_called()

    def test_selection_change_still_updates_original_reaction_and_merges_levels(self):
        worker = self.start()
        self.tab.cmb.setCurrentIndex(1)
        worker.finished_with.emit(self.result, None)
        self.assertEqual(set(self.tab.levels), {0})
        self.assertEqual(self.tab.levels[0], [[0.0, "1/2+", "config", solsim.TH_RZ, 0.02],
                                            [1.5, "3/2+", "IAEA", solsim.TH_RZ, 0.0]])
        self.assertTrue(self.tab.btn_iaea.isEnabled())
        self.warning.assert_not_called()

    def test_removed_reaction_discards_result(self):
        worker = self.start()
        self.tab.cmb.setCurrentIndex(0)
        with patch.object(solsim.configcheck, "load_text", return_value=SimpleNamespace(reactions=[])):
            self.tab._remove_reaction()
        self.assert_discarded(worker)

    def test_reordered_reactions_discard_result(self):
        worker = self.start()
        self.tab.dcfg.reactions.reverse()
        self.assert_discarded(worker)

    def test_same_nucleus_replacement_and_in_place_nucleus_edit_discard(self):
        worker = self.start()
        self.tab.dcfg.reactions[0] = copy.deepcopy(self.tab.dcfg.reactions[0])
        self.assert_discarded(worker)

        worker = self.start()
        self.tab.dcfg.reactions[0].heavyA += 1
        self.assert_discarded(worker)

    def test_config_replacement_same_nucleus_and_reset_discard(self):
        worker = self.start()
        replacement = copy.deepcopy(self.tab.cfg)
        self.tab.set_config(replacement)
        self.assert_discarded(worker)

        worker = self.start()
        self.tab.setup = SimpleNamespace(raw={"reactions": []}, path=Path("config.jsonc"))
        with patch.object(solsim.configcheck, "load_text", return_value=self.tab.cfg):
            self.tab.reset_design()
        self.assert_discarded(worker)

    def test_invalid_edit_discards_stale_errors_even_after_recovery(self):
        worker = self.start()
        original = self.tab.dcfg
        with patch.object(solsim.configcheck, "load_text", side_effect=solsim.jsonc.Error("design", 0, 0, "invalid")):
            self.tab._design_changed()
        self.assertIs(self.tab.dcfg, original)
        with patch.object(solsim.configcheck, "load_text", return_value=original):
            self.tab._design_changed()
        self.assert_discarded(worker, RuntimeError("old request failed"))

    def test_active_error_recovers_and_duplicate_callback_cannot_finish_new_request(self):
        worker = self.start()
        self.tab._load_iaea()
        self.assertIs(self.tab._worker, worker)
        worker.finished_with.emit(None, RuntimeError("provider failed"))
        self.warning.assert_called_once()
        self.assertTrue(self.tab.btn_iaea.isEnabled())
        newer = self.start()
        worker.finished_with.emit(self.result, None)
        self.assertFalse(self.tab.btn_iaea.isEnabled())
        self.assertEqual(self.tab.levels, {})
        newer.finished_with.emit(self.result, None)
        self.assertTrue(self.tab.btn_iaea.isEnabled())
        self.assertEqual(len(self.tab.levels[0]), 2)


if __name__ == "__main__":
    unittest.main()
