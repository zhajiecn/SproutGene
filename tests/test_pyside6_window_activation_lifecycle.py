"""Exercise Qt activation delivery and destruction without user settings or tasks.

These tests cover the window activation contract. They do not establish that a
passing lifecycle check fixes the separate template-worker crash reproducer.
"""

import gc
from pathlib import Path
import time

import pytest
from PySide6.QtCore import QCoreApplication, QEvent, QObject, QSettings, Qt, Signal
from PySide6.QtGui import QWindow
from PySide6.QtTest import QSignalSpy, QTest
from PySide6.QtWidgets import QApplication
from shiboken6 import Shiboken

from sproutgene.core.feature_template_store import FeatureTemplateStore
from sproutgene.ui.main_window import MainWindow
from sproutgene.utils import settings


def flush_deletes():
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


class FocusQueue(QObject):
    focus = Signal(QWindow)


def native_handle(window):
    window.winId()
    assert window.windowHandle() is not None
    return window.windowHandle()


def send_focus(window):
    """Deliver the application's Qt signal rather than calling its slot."""
    QApplication.instance().focusWindowChanged.emit(native_handle(window))


@pytest.fixture
def windows(tmp_path, monkeypatch, stable_qapplication):
    app = stable_qapplication
    assert app is QApplication.instance()
    previous_quit = app.quitOnLastWindowClosed()
    app.setQuitOnLastWindowClosed(False)
    settings_path = tmp_path / "settings.ini"

    def temporary_settings():
        configured = QSettings(str(settings_path), QSettings.Format.IniFormat)
        configured.setFallbacksEnabled(False)
        return configured

    monkeypatch.setattr(settings, "_settings", temporary_settings)
    store = FeatureTemplateStore(tmp_path / "library" / "templates.json")
    created = []

    def make(group=None):
        window = MainWindow(
            restore_session=False,
            recovery_root=str(tmp_path / "recovery"),
            window_group=group,
            feature_template_store=store,
        )
        created.append(window)
        assert not window._recovery_enabled
        assert window._feature_template_store is store
        assert Path(settings._settings().fileName()) == settings_path
        return window

    yield make

    for window in reversed(created):
        if not Shiboken.isValid(window):
            continue
        window._recovery_timer.stop()
        window.hide()
        if window in window._window_group.windows:
            assert window.close()
        window.deleteLater()
    flush_deletes()
    QApplication.processEvents()
    app.setQuitOnLastWindowClosed(previous_quit)
    assert all(not Shiboken.isValid(window) for window in created)
    assert not (tmp_path / "recovery").exists()


def test_application_focus_signal_updates_only_matching_live_window(windows):
    first = windows()
    second = windows(first._window_group)
    independent = windows()
    group = first._window_group

    send_focus(second)
    assert group.active is second
    assert independent._window_group.active is independent
    send_focus(first)
    assert group.active is first

    QApplication.instance().focusWindowChanged.emit(None)
    unrelated = QWindow()
    QApplication.instance().focusWindowChanged.emit(unrelated)
    assert group.active is first
    unrelated.deleteLater()


def test_queued_application_focus_signal_order_selects_last_live_window(windows):
    first = windows()
    second = windows(first._window_group)
    group = first._window_group

    queued = FocusQueue()
    queued.focus.connect(QApplication.instance().focusWindowChanged,
                         Qt.ConnectionType.QueuedConnection)
    queued.focus.emit(native_handle(first))
    queued.focus.emit(native_handle(second))
    QApplication.processEvents()
    assert group.active is second
    assert group.windows == [first, second]


def test_qt_native_focus_request_updates_active_window(windows):
    first = windows()
    second = windows(first._window_group)
    first.show()
    second.show()
    QApplication.processEvents()
    spy = QSignalSpy(QApplication.instance().focusWindowChanged)

    for target in (first, second, first):
        target.raise_()
        target.activateWindow()
        deadline = time.monotonic() + 1
        while QApplication.focusWindow() is not target.windowHandle() and time.monotonic() < deadline:
            QTest.qWait(5)
        assert QApplication.focusWindow() is target.windowHandle(), "Qt did not deliver the requested focus"
        assert target._window_group.active is target
    assert spy.count() >= 3


def test_closed_but_not_destroyed_window_ignores_late_focus_signal(windows):
    old = windows()
    peer = windows(old._window_group)
    group = old._window_group
    handle = native_handle(old)
    send_focus(old)
    assert old.close()
    assert Shiboken.isValid(old)
    assert group.windows == [peer] and group.active is peer

    QApplication.instance().focusWindowChanged.emit(handle)
    assert group.active is peer
    assert old not in group.windows


def test_queued_focus_slot_is_removed_on_receiver_destruction(windows):
    old = windows()
    peer = windows(old._window_group)
    group = old._window_group
    handle = native_handle(peer)
    queued = FocusQueue()
    queued.focus.connect(old._on_focus_window, Qt.ConnectionType.QueuedConnection)
    assert old.close()
    queued.focus.emit(handle)
    old.deleteLater()

    # Force destruction before the signal queue is drained; retain Python
    # wrappers to test the distinction between wrapper and C++ object lifetime.
    QCoreApplication.sendPostedEvents(old, QEvent.Type.DeferredDelete)
    assert not Shiboken.isValid(old)
    QApplication.instance().focusWindowChanged.emit(handle)
    QApplication.processEvents()
    assert group.windows == [peer] and group.active is peer


def test_repeated_create_focus_close_and_queued_delete(windows):
    keeper = windows()
    group = keeper._window_group
    retained_wrappers = []
    keeper_handle = native_handle(keeper)
    queued = FocusQueue()

    for _ in range(12):
        transient = windows(group)
        queued.focus.connect(transient._on_focus_window, Qt.ConnectionType.QueuedConnection)
        send_focus(transient)
        assert group.active is transient
        assert transient.close()
        assert group.active is keeper
        queued.focus.emit(keeper_handle)
        transient.deleteLater()
        QCoreApplication.sendPostedEvents(transient, QEvent.Type.DeferredDelete)
        retained_wrappers.append(transient)
        gc.collect()
        QApplication.processEvents()
        assert group.windows == [keeper] and group.active is keeper
        assert all(not Shiboken.isValid(window) for window in retained_wrappers)

    send_focus(keeper)
    assert group.active is keeper
