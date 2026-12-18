"""Deterministic native-exit barrier for GUI lifecycle tests.

QThread.finished is emitted before the native thread returns. A direct callback
holds that interval while releasing Python's GIL; owners must keep dispatching
GUI events and defer destruction until nonblocking wait(0) succeeds.
"""
import threading

from PySide6.QtCore import Qt


def hold_native_thread_exit(worker, timeout=5):
    entered, release = threading.Event(), threading.Event()

    def barrier():
        entered.set()
        assert release.wait(timeout), "Test failed to release the native-exit barrier"

    worker.finished.connect(barrier, Qt.ConnectionType.DirectConnection)
    return entered, release
