"""Own a SolSim command's POSIX process group until it has finished or been cancelled.

The GUI requests cancellation by closing stdin. Output is inherited unchanged.
Linux adopts orphaned descendants so even an abruptly exiting wrapper is reaped.
"""
import ctypes
import os
import select
import signal
import subprocess
import sys
import time

GRACE_SECONDS = 2.0


def _adopt_descendants():
    if sys.platform.startswith("linux"):
        libc = ctypes.CDLL(None, use_errno=True)
        # PR_SET_CHILD_SUBREAPER applies only to this supervisor, never the GUI.
        if libc.prctl(36, 1, 0, 0, 0) != 0:
            err = ctypes.get_errno()
            raise OSError(err, os.strerror(err))


def _signal_group(pgid, sig):
    try:
        os.killpg(pgid, sig)
    except ProcessLookupError:
        pass


def _group_exists(pgid):
    try:
        os.killpg(pgid, 0)
        return True
    except ProcessLookupError:
        return False


def supervise(args):
    if os.name != "posix":
        raise RuntimeError("SolSim managed runs require POSIX process groups (Linux or macOS)")
    _adopt_descendants()
    cancelled = False

    def cancel(signum, frame):
        nonlocal cancelled
        cancelled = True

    signal.signal(signal.SIGTERM, cancel)
    signal.signal(signal.SIGINT, cancel)
    child = subprocess.Popen(args, stdin=subprocess.DEVNULL, start_new_session=True)
    pgid = child.pid
    deadline = None
    input_open = True
    try:
        while True:
            while True:
                try:
                    pid, status = os.waitpid(-1, os.WNOHANG)
                except ChildProcessError:
                    break
                if pid == 0:
                    break
                if pid == child.pid:
                    child.returncode = os.waitstatus_to_exitcode(status)

            if child.returncode is not None and not _group_exists(pgid):
                return 130 if cancelled else child.returncode

            if input_open:
                ready, _, _ = select.select([sys.stdin.fileno()], [], [], 0.05)
                if ready:
                    os.read(sys.stdin.fileno(), 4096)
                    input_open = False
                    cancelled = True
            else:
                time.sleep(0.05)

            # Also clean up descendants left behind by a wrapper that exits early.
            if deadline is None and (cancelled or child.returncode is not None):
                _signal_group(pgid, signal.SIGTERM)
                deadline = time.monotonic() + GRACE_SECONDS
            if deadline is not None and time.monotonic() >= deadline:
                _signal_group(pgid, signal.SIGKILL)
    finally:
        _signal_group(pgid, signal.SIGKILL)
        child.wait()


def main():
    try:
        return supervise(sys.argv[1:])
    except (OSError, RuntimeError) as exc:
        print(f"[could not run command: {exc}]", file=sys.stderr, flush=True)
        return 1


if __name__ == "__main__":
    sys.exit(main())
