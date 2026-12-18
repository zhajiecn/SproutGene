"""Real worker-thread delivery, cancellation windows, identity and cleanup."""
import threading
import time

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from PySide6.QtCore import QCoreApplication, QEvent, QObject, QThread, QTimer, Qt
from PySide6.QtWidgets import QMessageBox
from shiboken6 import Shiboken

from sproutgene.core.alignment import AlignmentRequest, AlignmentService
from sproutgene.core.multiple_alignment import MafftAdapter, MafftRunMetadata, MSAResult, MSASequence
from sproutgene.core.tasks import CancellationToken


def _pump_until(app, predicate, timeout=3):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        app.processEvents()
        if predicate():
            return
        time.sleep(.002)
    raise AssertionError("GUI task delivery timed out")


@pytest.fixture(params=["alignment", "mafft"])
def task_dialog(request, monkeypatch, stable_qapplication):
    entered, release = threading.Event(), threading.Event()
    computation_threads, delivery_threads, delivered = [], [], []
    messages = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *args: messages.append(args[1:]))
    if request.param == "alignment":
        from sproutgene.ui.alignment_dialog import AlignmentDialog, _AlignmentTaskDelivery
        result = AlignmentService().align(AlignmentRequest("ATGC", "ATGC"))
        dialog = AlignmentDialog()
        dialog._ref_input.setPlainText("ATGC")
        dialog._query_input.setPlainText("ATGC")
        start, cancel = dialog._run_pairwise, dialog._cancel_active_task
        method, service = "_on_alignment_succeeded", AlignmentService
        delivery_type = _AlignmentTaskDelivery
    else:
        from sproutgene.ui.mafft_dialog import MafftDialog, _MafftTaskDelivery
        result = MSAResult((MSASequence("one", "ATGC"), MSASequence("two", "ATGC")),
                          MafftRunMetadata("controlled-mafft", "MAFFT controlled lifecycle test", (),
                                           "a" * 64, "b" * 64, .001), {"one": 4, "two": 4})
        dialog = MafftDialog()
        dialog._append_records([SeqRecord(Seq("ATGC"), id="one"),
                                SeqRecord(Seq("ATGC"), id="two")], "synthetic lifecycle fixture")
        start, cancel = dialog._start, dialog._cancel_active
        method, service = "_on_succeeded", MafftAdapter
        delivery_type = _MafftTaskDelivery
    failure = [None]

    def computation(*args, **kwargs):
        computation_threads.append(QThread.currentThread())
        entered.set()
        assert release.wait(3), "Test did not release the computation"
        if failure[0]:
            raise RuntimeError(failure[0])
        return result

    monkeypatch.setattr(service, "align", computation)
    original = getattr(dialog, method)

    def receive(value):
        delivery_threads.append(QThread.currentThread())
        delivered.append(value)
        original(value)

    monkeypatch.setattr(dialog, method, receive)
    state = dict(kind=request.param, dialog=dialog, start=start, cancel=cancel, entered=entered,
                 release=release, result=result, failure=failure, messages=messages,
                 computation_threads=computation_threads, delivery_threads=delivery_threads,
                 delivered=delivered, delivery_type=delivery_type)
    yield state
    release.set()
    if dialog._thread is not None:
        cancel()
        _pump_until(stable_qapplication, lambda: dialog._thread is None)
    dialog.close()
    dialog.deleteLater()
    stable_qapplication.processEvents()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


def _start_queued(task):
    """Queue terminal results while the GUI deliberately does not dispatch."""
    task["entered"].clear()
    task["release"].clear()
    task["start"]()
    assert task["entered"].wait(3)
    dialog = task["dialog"]
    worker, thread, delivery = dialog._worker, dialog._thread, dialog._task_delivery
    computed = threading.Event()
    worker.finished.connect(computed.set, Qt.ConnectionType.DirectConnection)
    task["release"].set()
    assert computed.wait(3)
    assert Shiboken.isValid(worker) and thread.isRunning()
    return worker, thread, delivery


def _assert_cleaned(app, task, worker, thread, delivery):
    _pump_until(app, lambda: task["dialog"]._thread is None)
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    assert not Shiboken.isValid(worker)
    assert not Shiboken.isValid(thread)
    assert not Shiboken.isValid(delivery)
    assert task["dialog"]._worker is None and task["dialog"]._task_delivery is None


def _status(task):
    return (task["dialog"]._task_status if task["kind"] == "alignment" else task["dialog"]._status).text()


def test_gui_delayed_result_keeps_worker_alive_until_delivery_and_cleans_up(task_dialog, stable_qapplication):
    task = task_dialog
    worker, thread, delivery = _start_queued(task)
    assert not task["delivered"]
    _assert_cleaned(stable_qapplication, task, worker, thread, delivery)
    assert task["delivered"] == [task["result"]]
    assert task["delivery_threads"] == [stable_qapplication.thread()]
    assert task["computation_threads"] == [thread]
    assert "完成" in _status(task) and not task["messages"]


def test_cancel_after_computation_before_gui_delivery_rejects_late_success(task_dialog, stable_qapplication):
    task = task_dialog
    worker, thread, delivery = _start_queued(task)
    task["cancel"]()
    _assert_cleaned(stable_qapplication, task, worker, thread, delivery)
    assert not task["delivered"] and not task["messages"]
    assert "取消" in _status(task)
    if task["kind"] == "mafft":
        assert task["dialog"]._result is None and not task["dialog"]._export_button.isEnabled()


def test_failure_is_delivered_once_and_task_can_retry(task_dialog, stable_qapplication):
    task = task_dialog
    task["failure"][0] = "controlled worker failure"
    worker, thread, delivery = _start_queued(task)
    _assert_cleaned(stable_qapplication, task, worker, thread, delivery)
    assert len(task["messages"]) == 1 and "controlled worker failure" in task["messages"][0][-1]
    assert not task["delivered"]
    task["failure"][0] = None
    task["entered"].clear()
    worker, thread, delivery = _start_queued(task)
    _assert_cleaned(stable_qapplication, task, worker, thread, delivery)
    assert task["delivered"] == [task["result"]] and len(task["messages"]) == 1


def test_retired_task_callbacks_cannot_change_active_task(task_dialog, stable_qapplication):
    task = task_dialog
    task["start"]()
    assert task["entered"].wait(3)
    dialog = task["dialog"]
    active = dialog._worker, dialog._thread, dialog._task_delivery
    worker, thread = QObject(), QThread(dialog)
    retired = task["delivery_type"](dialog, worker, thread, CancellationToken())
    before = _status(task)
    retired.status("old status", 99)
    retired.succeeded(task["result"])
    retired.cancelled()
    retired.failed("old failure")
    retired.worker_finished()
    retired.thread_finished()
    assert (dialog._worker, dialog._thread, dialog._task_delivery) == active
    assert _status(task) == before and not task["delivered"] and not task["messages"]
    assert dialog._thread.isRunning()
    worker.deleteLater()
    task["release"].set()
    _assert_cleaned(stable_qapplication, task, *active)
    assert task["delivered"] == [task["result"]]


def test_running_task_keeps_owner_alive_and_gui_responsive_on_close(task_dialog, stable_qapplication):
    task = task_dialog
    dialog = task["dialog"]
    dialog.show()
    task["start"]()
    assert task["entered"].wait(3)
    active = dialog._worker, dialog._thread, dialog._task_delivery
    ticks = []
    timer = QTimer()
    timer.setInterval(10)
    timer.timeout.connect(lambda: ticks.append(1))
    timer.start()
    _pump_until(stable_qapplication, lambda: len(ticks) >= 3)
    timer.stop()
    dialog.close()
    assert dialog.isVisible() and active[1].isRunning()
    task["release"].set()
    _assert_cleaned(stable_qapplication, task, *active)
    assert not task["delivered"] and not task["messages"]
    if task["kind"] == "mafft":
        assert not dialog.isVisible()  # Existing MAFFT auto-close-after-cancel contract.
    else:
        assert dialog.isVisible()  # Existing pairwise cancel-and-review contract.


def test_pending_delivery_does_not_allow_second_task_to_replace_identity(task_dialog, stable_qapplication):
    task = task_dialog
    active = _start_queued(task)
    task["start"]()
    dialog = task["dialog"]
    assert (dialog._worker, dialog._thread, dialog._task_delivery) == active
    assert len(task["computation_threads"]) == 1
    _assert_cleaned(stable_qapplication, task, *active)
    assert task["delivered"] == [task["result"]]


def test_finished_signal_waits_for_actual_native_cleanup_without_blocking_gui(task_dialog, stable_qapplication):
    task = task_dialog
    worker, thread, delivery = _start_queued(task)
    cleanup_started, cleanup_release = threading.Event(), threading.Event()

    def cleanup():
        cleanup_started.set()
        assert cleanup_release.wait(3), "Test did not release native cleanup"

    worker.destroyed.connect(cleanup, Qt.ConnectionType.DirectConnection)
    try:
        _pump_until(stable_qapplication, cleanup_started.is_set)
        # Qt's finished signal is already delivered, but QObject destruction in
        # that native thread has not returned. GUI must retain its QThread owner.
        assert task["dialog"]._thread is thread and not thread.wait(0)
        ticks = []
        timer = QTimer()
        timer.setInterval(10)
        timer.timeout.connect(lambda: ticks.append(1))
        timer.start()
        _pump_until(stable_qapplication, lambda: len(ticks) >= 3)
        timer.stop()
        assert task["dialog"]._thread is thread
    finally:
        cleanup_release.set()
    _assert_cleaned(stable_qapplication, task, worker, thread, delivery)
    assert task["delivered"] == [task["result"]]
