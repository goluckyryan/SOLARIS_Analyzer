"""Headless process lifecycle regressions; no ROOT build or network required.

    .venv/bin/python -m unittest discover -s tests/solsim -p test_process.py -v
"""
import os
import signal
import sys
import tempfile
import time
import types
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "cleopatra"))

from PyQt6 import QtCore, QtWidgets
import solsim


TREE_HELPER = '''
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

mode, folder = sys.argv[1], Path(sys.argv[2])
if mode != "wrapper":
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
(folder / (mode + ".pid")).write_text(str(os.getpid()))
if mode != "leaf":
    child = subprocess.Popen([sys.executable, __file__,
                              "child" if mode == "wrapper" else "leaf", str(folder)])
    child.wait()
else:
    with (folder / "writes").open("ab", buffering=0) as stream:
        while True:
            stream.write(b"x")
            time.sleep(0.02)
'''


@unittest.skipUnless(os.name == "posix", "managed calculations require Linux or macOS")
class ProcessTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.app.setQuitOnLastWindowClosed(False)

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="solsim_process_")
        self.addCleanup(self.tmp.cleanup)
        self.folder = Path(self.tmp.name)
        self.log = self.new_log()

    def wait(self, condition, seconds=8):
        deadline = time.monotonic() + seconds
        while not condition() and time.monotonic() < deadline:
            self.app.processEvents(QtCore.QEventLoop.ProcessEventsFlag.AllEvents, 20)
            time.sleep(0.005)
        return condition()

    def new_log(self):
        log = solsim.ProcessLog()

        def cleanup():
            log.stop()
            self.assertTrue(self.wait(lambda: not log.running()), "supervisor did not finish cleanup")
            log.deleteLater()
            self.app.processEvents()

        self.addCleanup(cleanup)
        return log

    def start_tree(self, log, name):
        folder = self.folder / name
        folder.mkdir()
        helper = folder / "helper.py"
        helper.write_text(TREE_HELPER)
        log.start([sys.executable, str(helper), "wrapper", str(folder)], folder)
        self.assertTrue(self.wait(lambda: (folder / "writes").exists()))
        pids = [int((folder / (mode + ".pid")).read_text()) for mode in ("wrapper", "child", "leaf")]
        return folder, pids

    def assert_gone(self, pids):
        def gone():
            for pid in pids:
                try:
                    os.kill(pid, 0)
                except ProcessLookupError:
                    continue
                return False
            return True

        self.assertTrue(self.wait(gone), f"unreaped processes: {pids}")

    def test_stop_reaps_descendants_without_blocking_or_touching_other_run(self):
        other = self.new_log()
        other.start([sys.executable, "-u", "-c", "import time; print('ready'); time.sleep(60)"], self.folder)
        self.assertTrue(self.wait(lambda: "ready" in other.log.toPlainText()))
        folder, pids = self.start_tree(self.log, "tree")
        done = []
        self.log.done.connect(done.append)
        ticks = []
        timer = QtCore.QTimer()
        timer.timeout.connect(lambda: ticks.append(time.monotonic()))
        timer.start(20)
        start = time.monotonic()
        self.log.stop()
        self.log.stop()
        self.assertLess(time.monotonic() - start, 0.2)
        self.assertTrue(self.log.running())
        self.assertTrue(self.wait(lambda: bool(done)))
        timer.stop()
        self.assertGreater(len(ticks), 10, "Qt event loop stalled during grace period")
        self.assertEqual(done, [-1])
        self.assert_gone(pids)
        size = (folder / "writes").stat().st_size
        time.sleep(0.1)
        self.assertEqual((folder / "writes").stat().st_size, size)
        self.assertTrue(other.running(), "cancellation affected an unrelated run")

    def test_wrapper_exit_still_cleans_up_orphaned_descendants(self):
        folder, pids = self.start_tree(self.log, "orphan")
        done = []
        self.log.done.connect(done.append)
        os.kill(pids[0], signal.SIGKILL)
        self.assertTrue(self.wait(lambda: bool(done)))
        self.assertNotEqual(done[0], 0)
        self.assert_gone(pids)
        size = (folder / "writes").stat().st_size
        time.sleep(0.1)
        self.assertEqual((folder / "writes").stat().st_size, size)

    def test_stop_during_start_and_restart_has_no_stale_cancellation(self):
        done = []
        self.log.done.connect(done.append)
        self.log.start([sys.executable, "-c", "import time; time.sleep(60)"], self.folder)
        self.log.stop()
        self.assertTrue(self.wait(lambda: len(done) == 1))
        self.assertEqual(done, [-1])
        self.log.start([sys.executable, "-c", "print('new run')"], self.folder)
        self.assertTrue(self.wait(lambda: len(done) == 2))
        self.assertEqual(done, [-1, 0])
        self.assertIn("new run", self.log.log.toPlainText())

    def test_normal_exit_output_failure_and_reentrant_restart(self):
        done, lines = [], []
        self.log.line.connect(lines.append)

        def finished(code):
            done.append(code)
            if len(done) == 1:
                self.log.start([str(self.folder / "missing-command")], self.folder)

        self.log.done.connect(finished)
        self.log.start([sys.executable, "-c", "import sys; print('tail', end=''); sys.exit(7)"], self.folder)
        self.assertTrue(self.wait(lambda: len(done) == 2))
        self.assertEqual(done, [7, 1])
        self.assertIn("tail", lines)
        self.assertIn("could not run command", self.log.log.toPlainText())

    def test_cancelled_zero_exit_is_not_success(self):
        done = []
        self.log.done.connect(done.append)
        code = "import signal, sys, time; signal.signal(signal.SIGTERM, lambda *_: sys.exit(0)); print('ready', flush=True); time.sleep(60)"
        self.log.start([sys.executable, "-c", code], self.folder)
        self.assertTrue(self.wait(lambda: "ready" in self.log.log.toPlainText()))
        self.log.stop()
        self.assertTrue(self.wait(lambda: bool(done)))
        self.assertEqual(done, [-1])

    def test_failed_supervisor_start_reports_completion_once(self):
        done = []
        self.log.done.connect(done.append)
        with patch.object(solsim.sys, "executable", str(self.folder / "missing-python")):
            self.log.start(["unused"], self.folder)
        self.assertTrue(self.wait(lambda: bool(done)))
        self.assertEqual(done, [-1])
        self.assertFalse(self.log.running())

    def test_window_close_waits_for_both_runs_and_respects_save_cancel(self):
        class Window(QtWidgets.QMainWindow):
            closeEvent = solsim.MainWindow.closeEvent
            _finish_close = solsim.MainWindow._finish_close

        window = Window()
        self.addCleanup(window.deleteLater)
        other = self.new_log()
        window._closing = False
        window.res = Mock()
        window.tabs = QtWidgets.QWidget(window)
        window.setCentralWidget(window.tabs)
        window.setup = types.SimpleNamespace(maybe_save=Mock(return_value=False))
        window.sim = types.SimpleNamespace(proc=self.log, checker=types.SimpleNamespace(maybe_save=Mock(return_value=True)))
        window.dwba = types.SimpleNamespace(proc=other, maybe_save=Mock(return_value=True))
        for log in (self.log, other):
            log.done.connect(window._finish_close)
        _, pids1 = self.start_tree(self.log, "one")
        _, pids2 = self.start_tree(other, "two")
        window.show()
        with patch.object(QtWidgets.QMessageBox, "question", return_value=QtWidgets.QMessageBox.StandardButton.Yes) as question:
            window.close()
            self.assertTrue(window.isVisible())
            self.assertFalse(window._closing)
            self.assertFalse(self.log._stopping)
            window.res._clear_result.assert_not_called()
            window.setup.maybe_save.return_value = True
            start = time.monotonic()
            window.close()
            self.assertLess(time.monotonic() - start, 0.2)
            self.assertTrue(window.isVisible())
            self.assertTrue(window._closing)
            self.assertFalse(window.tabs.isEnabled())
            self.assertTrue(self.wait(lambda: not window.isVisible()))
            self.assertEqual(question.call_count, 2)
        self.assertFalse(self.log.running() or other.running())
        window.res._clear_result.assert_called_once()
        self.assert_gone(pids1 + pids2)


if __name__ == "__main__":
    unittest.main()
