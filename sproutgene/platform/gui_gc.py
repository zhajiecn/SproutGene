"""Collect Python reference cycles on the Qt GUI thread.

CPython's automatic collector runs on whichever Python thread crosses its
allocation threshold. Cycles can contain PySide QObject wrappers, including
GUI-thread signal receivers. Their destruction must not race GUI event delivery.
This guard replaces automatic collection with GUI-owned, threshold-based
collection; reference counting and actual cycle reclamation remain enabled.
It is installed only by GUI startup, never by importing the scientific SDK.
"""
from __future__ import annotations

import gc

from PySide6.QtCore import QObject, QThread, QTimer, Slot
from PySide6.QtWidgets import QApplication


class GuiGarbageCollector(QObject):
    def __init__(self, app):
        super().__init__(app)
        self.enabled_before = gc.isenabled()
        self.active = True
        self._collecting = False
        self._app = app
        self._timer = QTimer(self)
        self._timer.setInterval(200)
        self._timer.timeout.connect(self.collect_due)
        app.aboutToQuit.connect(self.stop)
        gc.disable()
        self._timer.start()

    def _require_gui_thread(self):
        if QThread.currentThread() != self._app.thread():
            raise RuntimeError("Qt object reference cycles must be collected on the GUI thread")

    @Slot()
    def collect_due(self):
        self._require_gui_thread()
        if not self.active:
            return
        counts, thresholds = gc.get_count(), gc.get_threshold()
        # Respect the process's configured thresholds, including zero meaning
        # that automatic collection was deliberately disabled by its caller.
        if not self.enabled_before or thresholds[0] == 0 or counts[0] < thresholds[0]:
            return
        generation = 0
        if counts[1] >= thresholds[1]:
            generation = 1
            if counts[2] >= thresholds[2]:
                generation = 2
        self.collect(generation)

    def collect(self, generation=2):
        self._require_gui_thread()
        if self._collecting:
            return 0
        self._collecting = True
        try:
            return gc.collect(generation)
        finally:
            self._collecting = False

    @Slot()
    def stop(self):
        self._require_gui_thread()
        if not self.active:
            return
        self._timer.stop()
        self.active = False
        # A final collection still runs while Qt and the GUI thread exist.
        if self.enabled_before:
            self.collect(2)
            gc.enable()


def install_gui_gc(app=None):
    app = app or QApplication.instance()
    if not isinstance(app, QApplication):
        raise RuntimeError("QApplication must exist before GUI collection is installed")
    if QThread.currentThread() != app.thread():
        raise RuntimeError("GUI collection must be installed on the GUI thread")
    existing = getattr(app, "_sproutgene_gui_gc", None)
    if existing is not None and existing.active:
        return existing
    guard = GuiGarbageCollector(app)
    # The application retains the Python wrapper as well as its Qt child.
    app._sproutgene_gui_gc = guard
    return guard
