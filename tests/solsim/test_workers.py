"""Thread lifetime, GUI delivery and cooperative shutdown without network/calculations."""
import os
import sys
import threading
import time
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "cleopatra"))

from PyQt6 import QtCore, QtWidgets, sip
import solsim


class Window(QtWidgets.QMainWindow):
    closeEvent = solsim.MainWindow.closeEvent
    _finish_close = solsim.MainWindow._finish_close


class WorkerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.app.setQuitOnLastWindowClosed(False)

    def wait(self, predicate, timeout=3):
        end = time.monotonic() + timeout
        while time.monotonic() < end:
            self.app.processEvents()
            QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)
            if predicate():
                return True
            time.sleep(0.002)
        return False

    def delayed(self, owner):
        release, started = threading.Event(), threading.Event()
        def work():
            started.set()
            release.wait(3)
            return "done"
        worker = solsim.Worker(work, owner)
        owner._worker = worker
        self.addCleanup(lambda: self.wait(lambda: worker not in solsim.Worker.active))
        self.addCleanup(release.set)
        worker.start()
        self.assertTrue(started.wait(1))
        return worker, release

    def window(self):
        window = Window()
        window._closing = False
        window.tabs = QtWidgets.QWidget(window)
        window.setCentralWidget(window.tabs)
        window.setup = SimpleNamespace(maybe_save=Mock(return_value=True))
        proc = SimpleNamespace(running=lambda: False, stop=Mock())
        window.sim = SimpleNamespace(proc=proc, checker=window.setup)
        window.dwba = SimpleNamespace(proc=proc, maybe_save=window.setup.maybe_save)
        window.res = Mock()
        window.show()
        self.addCleanup(window.deleteLater)
        return window

    def test_repeated_workers_deliver_on_gui_after_exit_and_are_deleted(self):
        owner = QtWidgets.QWidget()
        self.addCleanup(owner.deleteLater)
        for fail in (False, True, False):
            calls = []
            def work():
                if fail:
                    raise ValueError("test failure")
                return 42
            worker = solsim.Worker(work, owner)
            owner._worker = worker
            worker.finished_with.connect(lambda result, error: calls.append(
                (result, error, QtCore.QThread.currentThread() is self.app.thread(), worker.isRunning())))
            worker.start()
            self.assertTrue(self.wait(lambda: sip.isdeleted(worker)))
            self.assertEqual(len(calls), 1)
            self.assertEqual(calls[0][2:], (True, False))
            self.assertEqual(isinstance(calls[0][1], ValueError), fail)
            self.assertIsNone(owner._worker)
            self.assertNotIn(worker, solsim.Worker.active)

    def test_destroyed_owner_cannot_destroy_running_thread_or_receive_result(self):
        owner = QtWidgets.QWidget()
        worker, release = self.delayed(owner)
        callback = Mock()
        worker.finished_with.connect(callback)
        owner.deleteLater()
        self.assertTrue(self.wait(lambda: sip.isdeleted(owner)))
        self.assertTrue(worker.isRunning())
        release.set()
        self.assertTrue(self.wait(lambda: sip.isdeleted(worker)))
        callback.assert_not_called()

    def test_window_close_waits_responsively_and_save_cancel_leaves_work_alone(self):
        window = self.window()
        worker, release = self.delayed(window.tabs)
        callback = Mock()
        worker.finished_with.connect(callback)
        beats = []
        timer = QtCore.QTimer(interval=5)
        timer.timeout.connect(lambda: beats.append(1))
        timer.start()
        self.addCleanup(timer.stop)
        with patch.object(QtWidgets.QMessageBox, "question", return_value=QtWidgets.QMessageBox.StandardButton.Yes):
            window.setup.maybe_save.return_value = False
            window.close()
            self.assertFalse(worker.cancelled)
            self.assertFalse(window._closing)
            window.setup.maybe_save.return_value = True
            start = time.monotonic()
            window.close()
            self.assertLess(time.monotonic() - start, 0.2)
            self.assertTrue(window.isVisible())
            self.assertTrue(worker.cancelled)
            self.assertTrue(self.wait(lambda: len(beats) >= 3))
            release.set()
            self.assertTrue(self.wait(lambda: not window.isVisible()))
        callback.assert_not_called()
        window.res._clear_result.assert_called_once()

    def test_dialog_reject_blocks_late_callback_and_duplicate_load(self):
        parent = self.window()
        table = SimpleNamespace(tab=SimpleNamespace(setup=None))
        dialog = solsim.IaeaChannelsDialog(table, [], parent)
        self.addCleanup(dialog.deleteLater)
        dialog.show()
        worker, release = self.delayed(dialog)
        self.assertIs(worker.window, parent)
        callback = Mock()
        worker.finished_with.connect(callback)
        # A second load must return before touching the fake table/mass data.
        dialog.load()
        self.assertIs(dialog._worker, worker)
        dialog.reject()
        self.assertTrue(worker.cancelled)
        release.set()
        self.assertTrue(self.wait(lambda: sip.isdeleted(worker)))
        callback.assert_not_called()
        self.assertIsNone(dialog._worker)
        dialog.load()
        self.assertIsNone(dialog._worker)

    def test_levels_chain_releases_old_worker_without_clearing_new_one(self):
        tab = solsim.LevelsTab()
        self.addCleanup(tab.deleteLater)
        self.addCleanup(tab.timer.stop)
        tab.nuclei = Mock(return_value=[(33, 14), (31, 13)])
        tab.redraw = Mock()
        tab._last_draw = time.monotonic()
        import nucdata
        with patch.object(nucdata, "iaea_levels", return_value=[]):
            tab._load_next()
            first = tab._worker
            self.assertTrue(self.wait(lambda: len(tab.iaea) == 2 and tab._worker is None))
            self.assertTrue(sip.isdeleted(first))
            self.assertFalse(any(w.owner is tab for w in solsim.Worker.active))
        tab.redraw.assert_called_once()

    def test_levels_shutdown_prevents_chaining_another_nucleus(self):
        window = self.window()
        tab = solsim.LevelsTab(window.tabs)
        self.addCleanup(tab.timer.stop)
        tab.nuclei = Mock(return_value=[(33, 14), (31, 13)])
        tab._last_draw = time.monotonic()
        release, started = threading.Event(), threading.Event()
        def fetch(*args, **kwargs):
            started.set()
            release.wait(3)
            return []
        import nucdata
        with patch.object(nucdata, "iaea_levels", side_effect=fetch) as fetching:
            tab._load_next()
            worker = tab._worker
            self.addCleanup(lambda: self.wait(lambda: worker not in solsim.Worker.active))
            self.addCleanup(release.set)
            self.assertTrue(started.wait(1))
            with patch.object(QtWidgets.QMessageBox, "question", return_value=QtWidgets.QMessageBox.StandardButton.Yes):
                window.close()
            tab._load_next()
            release.set()
            self.assertTrue(self.wait(lambda: not window.isVisible()))
            self.assertEqual(fetching.call_count, 1)
        self.assertEqual(tab.iaea, {})
        self.assertIsNone(tab._worker)

    def optimizer(self, parent=None):
        tab = solsim.OptimizeTab()
        if parent is not None:
            tab.setParent(parent.tabs)
            parent.opt = tab
        self.addCleanup(tab.deleteLater)
        self.addCleanup(tab.poll.stop)
        tab.cfg = object()
        tab.ranges = Mock(return_value=((1, 2, 1), (3, 4, 1)))
        tab.select = Mock()
        tab.redraw = Mock()
        return tab

    def test_optimizer_snapshots_widgets_and_problem_on_gui_thread(self):
        tab = self.optimizer()
        gui = threading.get_ident()
        value_threads = []
        problem = Mock()
        problem.search.return_value = SimpleNamespace(front=[])
        tab.make_problem = Mock(return_value=problem)
        with patch.object(tab.sp_step, "value", side_effect=lambda: value_threads.append(threading.get_ident()) or 17):
            tab.run(wait=True)
        self.assertEqual(value_threads, [gui])
        self.assertEqual(problem.search.call_args.kwargs["step"], 17)
        self.assertIsNone(tab._job)

    def test_optimizer_shutdown_cancels_and_discards_result_without_blocking(self):
        window = self.window()
        tab = self.optimizer(window)
        started, release, cancelled = threading.Event(), threading.Event(), threading.Event()
        def search(*args, cancel, **kwargs):
            started.set()
            while not cancel() and not release.wait(0.005):
                pass
            if cancel():
                cancelled.set()
            release.wait(3)
            return SimpleNamespace(front=[object()])
        tab.make_problem = Mock(return_value=SimpleNamespace(search=search))
        self.addCleanup(lambda: self.wait(lambda: tab._job is None))
        self.addCleanup(release.set)
        tab.run()
        self.assertTrue(started.wait(1))
        with patch.object(QtWidgets.QMessageBox, "question", return_value=QtWidgets.QMessageBox.StandardButton.Yes):
            window.close()
        self.assertTrue(cancelled.wait(1))
        self.assertTrue(window.isVisible())
        release.set()
        self.assertTrue(self.wait(lambda: not window.isVisible()))
        tab.select.assert_not_called()
        self.assertIsNone(tab.result)

    def test_config_change_invalidates_active_optimizer_result(self):
        tab = self.optimizer()
        release = threading.Event()
        def search(*args, **kwargs):
            release.wait(3)
            return SimpleNamespace(front=[object()])
        tab.make_problem = Mock(return_value=SimpleNamespace(search=search))
        self.addCleanup(lambda: self.wait(lambda: tab._job is None))
        self.addCleanup(release.set)
        tab.run()
        tab.set_config(None)
        self.assertTrue(tab._job["cancel"])
        release.set()
        self.assertTrue(self.wait(lambda: tab._job is None))
        tab.select.assert_not_called()
        self.assertIsNone(tab.result)


if __name__ == "__main__":
    unittest.main()
