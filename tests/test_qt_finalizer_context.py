"""Finalizer retries belong to their QObject receiver and end on its deletion."""
from PySide6.QtCore import QObject, QTimer
from PySide6.QtTest import QTest
from shiboken6 import Shiboken

from sproutgene.core.tasks import CancellationToken
from tests.test_alignment_task_delivery import task_dialog
from tests.test_qthread_owner_lifecycle import owner_task


class NativeExitProbe:
    """No native thread is started or destroyed by this callback lifetime test."""
    def __init__(self):
        self.waits = []

    def wait(self, milliseconds):
        self.waits.append(milliseconds)
        return False


def test_tab_rewrap_is_cancelled_when_sequence_view_is_deleted(
        stable_qapplication, monkeypatch):
    from types import SimpleNamespace
    from sproutgene.ui.main_window import MainWindow

    calls = []

    class View(QObject):
        def rewrap(self):
            calls.append("rewrapped")

    view = View()
    owner = SimpleNamespace(_seq_view=view, _schedule_session_checkpoint=lambda: None)
    captured = _capture_timers(monkeypatch)
    MainWindow._on_tab_changed(owner, 1)
    assert len(captured) == 1 and captured[0][1] is view
    Shiboken.delete(view)
    QTest.qWait(25)
    assert calls == [], "A closed sequence view must not receive the delayed layout callback"


def _capture_timers(monkeypatch):
    captured = []
    original = QTimer.singleShot

    def single_shot(*args):
        captured.append(args)
        return original(*args)

    monkeypatch.setattr(QTimer, "singleShot", single_shot)
    return captured


def test_dialog_retry_has_explicit_context_and_is_cancelled_when_receiver_deleted(
        owner_task, stable_qapplication, monkeypatch):
    owner = owner_task["owner"]
    probe = NativeExitProbe()
    owner._worker = probe
    captured = _capture_timers(monkeypatch)
    owner._finalize_worker(probe)
    assert probe.waits == [0]
    assert len(captured) == 1
    assert len(captured[0]) == 3 and captured[0][0] == 1 and captured[0][1] is owner
    Shiboken.delete(owner)
    assert not Shiboken.isValid(owner)
    QTest.qWait(25)
    assert probe.waits == [0], "A timer must not invoke a deleted dialog's finalizer"
    assert len(captured) == 1


def test_delivery_retry_has_explicit_context_and_is_cancelled_when_receiver_deleted(
        task_dialog, stable_qapplication, monkeypatch):
    dialog = task_dialog["dialog"]
    probe = NativeExitProbe()
    worker = QObject(dialog)
    receiver = task_dialog["delivery_type"](dialog, worker, probe, CancellationToken())
    captured = _capture_timers(monkeypatch)
    receiver.thread_finished()
    assert probe.waits == [0]
    assert len(captured) == 1
    assert len(captured[0]) == 3 and captured[0][0] == 1 and captured[0][1] is receiver
    Shiboken.delete(receiver)
    assert not Shiboken.isValid(receiver)
    QTest.qWait(25)
    assert probe.waits == [0], "A timer must not invoke a deleted delivery receiver"
    assert len(captured) == 1
