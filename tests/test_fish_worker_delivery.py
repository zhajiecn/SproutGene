"""Exercise the real QThread delivery and dialog shutdown paths."""
import random
import sys
import threading
import time

import pytest
from PySide6.QtCore import QThread, Qt
from PySide6.QtGui import QCloseEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QDialog

from sproutgene.core.design_workspace import DesignWorkspace, FishTarget
from sproutgene.core.fish_candidates import generate_candidates
from sproutgene.core.sgene_format import export_sgene
from sproutgene.ui.fish_design_dialog import FishDesignDialog
from sproutgene.ui.main_window import MainWindow


def _target():
    rng = random.Random(926)
    return FishTarget.from_input(
        "".join(rng.choice("ACGU") for _ in range(100)), name="Thread fixture",
        source_kind="pasted_rna", representation="rna_u", transcript_id="target.1",
    )


def _pump_until(app, predicate, timeout=3):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        app.processEvents()
        if predicate():
            return
        time.sleep(0.002)
    raise AssertionError("Qt event delivery timed out")


def _stop(dialog, app):
    worker = dialog._worker
    if worker and worker.isRunning():
        worker.cancel()
        assert worker.wait(3000)
    app.processEvents()
    dialog.close()


def _blocked_screening(dialog, tmp_path, monkeypatch):
    entered = threading.Event()
    release = threading.Event()

    def screen(*args, cancellation_token, **kwargs):
        entered.set()
        assert release.wait(3), "Test did not release its worker"
        cancellation_token.raise_if_cancelled()
        raise AssertionError("The close or invalidation action did not cancel screening")

    monkeypatch.setattr("sproutgene.ui.fish_design_dialog.screen_probes", screen)
    manifest = tmp_path / "manifest.json"
    manifest.write_text("{}")
    dialog.manifest_edit.setText(str(manifest))
    dialog.blast_edit.setText(sys.executable)
    return entered, release


def test_worker_start_delivers_results_on_gui_thread(stable_qapplication, monkeypatch):
    dialog = FishDesignDialog([_target()], current_context=lambda: 1)
    computation_threads, delivery_threads = [], []
    original_accept = dialog._accept_results

    def generate(*args, **kwargs):
        computation_threads.append(QThread.currentThread())
        return generate_candidates(*args, **kwargs)

    def accept(*args):
        delivery_threads.append(QThread.currentThread())
        original_accept(*args)

    monkeypatch.setattr("sproutgene.ui.fish_design_dialog.generate_candidates", generate)
    monkeypatch.setattr(dialog, "_accept_results", accept)
    try:
        dialog.start()
        _pump_until(stable_qapplication, lambda: dialog.selection is not None)
        assert computation_threads == [dialog._worker]
        assert delivery_threads == [stable_qapplication.thread()]
        assert dialog._pages.currentIndex() == 3
    finally:
        _stop(dialog, stable_qapplication)


@pytest.mark.parametrize("change", ["rules", "document"])
def test_queued_results_do_not_overwrite_changed_inputs(stable_qapplication, change):
    context = [1]
    dialog = FishDesignDialog([_target()], current_context=lambda: context[0])
    try:
        dialog.start()
        # Finish computation without processing queued GUI callbacks yet.
        assert dialog._worker.wait(3000)
        if change == "rules":
            dialog.length_spin.setValue(21)
        else:
            context[0] = 2
        stable_qapplication.processEvents()
        assert dialog.f1 is None and dialog.selection is None
        assert "旧任务结果已丢弃" in dialog._status.text()
    finally:
        _stop(dialog, stable_qapplication)


@pytest.mark.parametrize("control,value", [
    ("length_spin", 21), ("count_spin", 49), ("minimum_spin", 25),
    ("gap_spin", 3), ("gc_min_spin", 36), ("gc_max_spin", 66),
    ("formamide_spin", 10), ("allow_edit", "1-80"),
    ("exclude_edit", "1-20"), ("model_box", 1),
])
def test_every_rule_control_invalidates_results(stable_qapplication, control, value):
    dialog = FishDesignDialog([_target()], current_context=lambda: 1)
    try:
        dialog.start()
        _pump_until(stable_qapplication, lambda: dialog.selection is not None)
        before = dialog._generation
        widget = getattr(dialog, control)
        if control.endswith("edit"):
            widget.setText(value)
        elif control.endswith("box"):
            widget.setCurrentIndex(value)
        else:
            widget.setValue(value)
        assert dialog._generation > before
        assert dialog.selection is None and dialog.f1 is None
        assert not dialog._save_button.isEnabled()
    finally:
        _stop(dialog, stable_qapplication)


@pytest.mark.parametrize("action", ["close", "escape", "done"])
def test_dialog_shutdown_waits_for_worker(stable_qapplication, tmp_path, monkeypatch, action):
    dialog = FishDesignDialog([_target()], current_context=lambda: 1)
    entered, release = _blocked_screening(dialog, tmp_path, monkeypatch)
    try:
        dialog.show()
        dialog.start()
        assert entered.wait(3)
        if action == "close":
            dialog.close()
        elif action == "escape":
            QTest.keyClick(dialog, Qt.Key.Key_Escape)
        else:
            dialog.done(QDialog.DialogCode.Accepted)
        assert dialog.isVisible(), "A running worker must keep its owner alive"
        assert dialog._closing_after_worker
        release.set()
        _pump_until(stable_qapplication, lambda: not dialog.isVisible())
        assert not dialog._worker.isRunning()
        assert dialog.f1 is None and dialog.selection is None
        if action == "done":
            assert dialog.result() == QDialog.DialogCode.Accepted
    finally:
        release.set()
        _stop(dialog, stable_qapplication)


def test_parent_close_cancels_even_hidden_design_worker(stable_qapplication, tmp_path, monkeypatch):
    parent = MainWindow()
    dialog = FishDesignDialog([_target()], current_context=lambda: 1, parent=parent)
    parent._fish_design_dialog = dialog
    entered, release = _blocked_screening(dialog, tmp_path, monkeypatch)
    try:
        dialog.start()
        assert entered.wait(3)
        assert not dialog.isVisible()
        event = QCloseEvent()
        parent.closeEvent(event)
        assert not event.isAccepted()
        release.set()
        _pump_until(stable_qapplication, lambda: not dialog._worker.isRunning())
        stable_qapplication.processEvents()
        assert "计算已取消" in dialog._status.text()
        assert dialog.selection is None
    finally:
        release.set()
        _stop(dialog, stable_qapplication)
        parent.close()


def test_old_worker_callbacks_do_not_finish_new_run(stable_qapplication, monkeypatch):
    dialog = FishDesignDialog([_target()], current_context=lambda: 1)
    entered, release = threading.Event(), threading.Event()
    try:
        dialog.start()
        _pump_until(stable_qapplication, lambda: dialog.selection is not None)
        old = dialog._worker
        assert old.wait(3000)
        stable_qapplication.processEvents()

        def generate(*args, **kwargs):
            entered.set()
            assert release.wait(3)
            return generate_candidates(*args, **kwargs)

        monkeypatch.setattr("sproutgene.ui.fish_design_dialog.generate_candidates", generate)
        dialog.start()
        assert entered.wait(3)
        dialog._status.setText("New run")
        old.phase.emit("Old phase")
        old.failed.emit("Old failure")
        old.cancelled.emit()
        old.finished.emit()
        assert dialog._status.text() == "New run"
        assert not dialog._progress.isHidden()
        assert not dialog._cancel.isHidden()
    finally:
        release.set()
        _stop(dialog, stable_qapplication)


@pytest.mark.parametrize("transition", ["sequence", "fish", "new_fish"])
def test_document_switch_retires_all_design_windows_and_cancels_hidden_worker(
        stable_qapplication, tmp_path, monkeypatch, transition):
    parent = MainWindow()
    assert parent._on_new_fish_workspace()
    active = FishDesignDialog([_target()], current_context=parent._design_context_token, parent=parent)
    idle = FishDesignDialog([_target()], current_context=parent._design_context_token, parent=parent)
    parent._fish_design_dialog = idle
    entered, release = _blocked_screening(active, tmp_path, monkeypatch)
    try:
        idle.show()
        active.start()
        assert entered.wait(3)
        assert not active.isVisible()
        if transition == "sequence":
            changed = parent._open_file("test_plasmid.gb")
        elif transition == "fish":
            path = tmp_path / "next.sgene"
            export_sgene(None, str(path), design_workspace=DesignWorkspace(fish_targets=(_target(),)))
            changed = parent._open_file(str(path))
        else:
            changed = parent._on_new_fish_workspace()
        assert changed and parent._fish_design_dialog is None
        assert not idle.isVisible()
        assert not idle._context_valid() and not active._context_valid()
        assert active._closing_after_worker
        release.set()
        _pump_until(stable_qapplication, lambda: not active._worker.isRunning())
        stable_qapplication.processEvents()
        assert not active.isVisible() and active.selection is None
    finally:
        release.set()
        _stop(active, stable_qapplication)
        idle.close()
        parent.close()
