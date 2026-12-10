"""Setup validation and simulation input selection, without launching calculations."""
import os
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "cleopatra"))

from PyQt6 import QtCore, QtWidgets
import solsim


class SetupTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.original = (REPO / "working/config.jsonc").read_text()

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "config.jsonc"
        self.path.write_text(self.original)
        self.setup = solsim.SetupTab(self.path)
        self.sim = solsim.SimulateTab(self.setup, Mock())
        self.addCleanup(self.setup.deleteLater)
        self.addCleanup(self.sim.deleteLater)
        self.addCleanup(self.setup.timer.stop)
        self.addCleanup(self.sim._release_config)
        self.sim.proc.start = Mock()
        self.sim.proc.running = Mock(return_value=False)
        warning = patch.object(QtWidgets.QMessageBox, "warning")
        self.warning = warning.start()
        self.addCleanup(warning.stop)
        self.changed = solsim.configedit.set_value(self.original, str(self.path), ["beam", "E_MeVu"], "9.5")

    def edit(self, text):
        self.setup.editor.setPlainText(text)
        self.setup.editor.document().setModified(True)

    def choose(self, choice):
        self.sim._choose_config = Mock(return_value=choice)

    def test_validation_clears_stale_state_and_pending_timer(self):
        for text, has_raw in ((self.original.replace('"B_T"', '"B_TT"'), True), ("{", False)):
            with self.subTest(text=text[:20]):
                self.edit(text)
                self.setup.validate()
                self.assertIsNone(self.setup.cfg)
                self.assertEqual(self.setup.raw is not None, has_raw)
                self.assertFalse(self.setup.timer.isActive())
                self.assertEqual(self.setup.summary.toPlainText(), "")
                if not has_raw:
                    self.assertEqual(self.setup.tree.topLevelItemCount(), 0)
                self.edit(self.original)
                self.setup.validate()
                self.assertIsNotNone(self.setup.cfg)

    def test_immediate_run_rejects_invalid_editor_for_save_and_memory(self):
        for choice in ("save", "memory"):
            for bad in ("{", self.original.replace('"B_T"', '"B_TT"')):
                with self.subTest(choice=choice, bad=bad[:20]):
                    self.edit(bad)
                    self.choose(choice)
                    self.sim.run()
                    self.sim.proc.start.assert_not_called()
                    self.assertIsNone(self.setup.cfg)
                    self.assertEqual(self.path.read_text(), self.original)

    def test_run_choices_use_selected_snapshot_and_preserve_editor(self):
        for choice in ("save", "memory", "disk"):
            with self.subTest(choice=choice):
                self.path.write_text(self.original)
                self.edit(self.changed)
                self.choose(choice)
                self.sim.run()
                snapshot = self.sim._run_path
                expected = self.original if choice == "disk" else self.changed
                self.assertEqual(snapshot.read_text(), expected)
                self.assertEqual(snapshot.parent, self.path.parent)
                args, cwd = self.sim.proc.start.call_args.args
                self.assertIn(str(snapshot), args)
                self.assertEqual(cwd, self.path.parent)
                self.assertEqual(self.setup.editor.toPlainText(), self.changed)
                self.assertEqual(self.path.read_text(), self.changed if choice == "save" else self.original)
                self.assertEqual(self.setup.editor.document().isModified(), choice != "save")
                override = snapshot.with_name(f".{snapshot.stem}.solaris-sim.jsonc")
                override.write_text(expected)
                self.sim._done(1)
                self.assertFalse(snapshot.exists())
                self.assertFalse(override.exists())

    def test_disk_can_run_despite_invalid_unsaved_editor_but_rejects_bad_disk(self):
        self.edit("{")
        self.choose("disk")
        self.sim.run()
        self.assertEqual(self.sim._run_path.read_text(), self.original)
        self.assertEqual(self.setup.editor.toPlainText(), "{")
        self.sim._done(1)
        self.sim.proc.start.reset_mock()
        self.path.write_text("{")
        self.edit(self.changed)
        self.sim.run()
        self.sim.proc.start.assert_not_called()

    def test_cancel_save_failure_and_snapshot_failure_do_not_start(self):
        self.edit(self.changed)
        self.choose(None)
        self.sim.run()
        self.sim.proc.start.assert_not_called()
        self.choose("save")
        with patch.object(self.setup, "save", return_value=False):
            self.sim.run()
        self.sim.proc.start.assert_not_called()
        self.choose("memory")
        with patch.object(solsim.tempfile, "NamedTemporaryFile", side_effect=OSError("read only")):
            self.sim.run()
        self.sim.proc.start.assert_not_called()
        self.assertIsNone(self.sim._run_path)
        self.assertIsNone(self.sim.mode)

    def test_snapshot_survives_setup_changes_during_dwba_and_cleans_on_failure(self):
        self.edit(self.changed)
        self.choose("memory")
        with patch.object(self.sim, "_go", side_effect=lambda _: self.sim._busy("dwba")):
            self.sim.run()
        self.edit("{")
        self.setup.path = self.path.parent / "elsewhere" / "config.jsonc"
        self.sim.use_dwba(self.path.parent / "DWBA.root")
        self.assertEqual(self.sim.ed_dwba.text(), "DWBA.root")
        self.sim._sim()
        self.assertEqual(self.sim._run_path.read_text(), self.changed)
        self.assertEqual(self.sim._run_path.parent, self.path.parent)
        self.sim._done(1)
        self.assertEqual(list(self.path.parent.glob(".solsim-run-*")), [])
        self.sim._run_text = self.changed
        self.sim._busy("dwba")
        self.sim.dwba_tab._root.return_value = self.path.parent / "missing.root"
        self.sim._done(1)
        self.assertIsNone(self.sim._run_text)

    def test_dwba_matching_and_edits_use_selected_config(self):
        self.edit(self.changed)
        self.choose("disk")
        self.sim.chk_dwba.setChecked(True)
        self.sim.dwba_channels = Mock(return_value=([], "test", ""))
        match = SimpleNamespace(usable=False)
        with patch.object(solsim.dwbainput, "match", return_value=match) as matching:
            self.sim.run()
        self.assertEqual(matching.call_args.args[0].beam_E_MeVu,
                         solsim.configcheck.load_text(self.original, str(self.path)).beam_E_MeVu)
        self.sim._done(1)
        for choice in ("memory", "disk"):
            self.choose(choice)
            self.assertTrue(self.sim._prepare_config())
            modified = solsim.configedit.set_value(self.sim._run_text, str(self.path), ["beam", "E_MeVu"], "10")
            report = {"ex": 1, "levels": 0, "reactions": []}
            with patch.object(solsim.dwbainput, "apply_config", return_value=(modified, report)), \
                    patch.object(solsim.dwbainput, "dwba_edits_needed", return_value=False):
                self.assertEqual(self.sim._apply(match, {}, True), choice == "memory")
            if choice == "memory":
                self.assertEqual(self.sim._run_text, modified)
            self.assertEqual(self.path.read_text(), self.original)
            self.assertEqual(self.setup.editor.toPlainText(), self.changed)

    def test_write_actions_reject_pending_invalid_setup(self):
        for cls, method, extra in ((solsim.KinematicsTab, "_write", {"design": {}, "design_err": None}),
                                   (solsim.OptimizeTab, "write_config", {"selected": object()}),
                                   (solsim.ElasticTab, "write_config", {"cfg": object()})):
            with self.subTest(tab=cls.__name__):
                self.edit(self.original.replace('"B_T"', '"B_TT"'))
                tab = SimpleNamespace(setup=self.setup, **extra)
                getattr(cls, method)(tab)
                self.assertIsNone(self.setup.cfg)
                self.assertEqual(self.path.read_text(), self.original)

    def test_unsaved_dialog_exposes_all_choices_and_cancel(self):
        self.edit(self.changed)
        for label, expected in (("Save and run", "save"), ("Run from memory", "memory"),
                                ("Run saved file", "disk"), ("Cancel", None)):
            def click(label=label):
                box = self.app.activeModalWidget()
                for button in box.buttons():
                    if button.text().replace("&", "") == label:
                        button.click()
                        return
                box.reject()
            QtCore.QTimer.singleShot(0, click)
            self.assertEqual(self.sim._choose_config(), expected)


if __name__ == "__main__":
    unittest.main()
