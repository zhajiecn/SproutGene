"""Independent local Primer3 UI lifecycle and isolation checks."""
import time
from pathlib import Path

from PySide6.QtCore import QTimer

from sproutgene.core.tasks import TaskCancelled
from sproutgene.ui.primer3_worker import Primer3Worker


def settle(app, predicate, timeout=10):
    deadline = time.monotonic() + timeout
    while not predicate():
        app.processEvents()
        if time.monotonic() >= deadline:
            raise AssertionError("Qt task did not finish within test budget")
        time.sleep(0.002)
    app.processEvents()


def test_worker_keeps_gui_responsive(stable_qapplication):
    app = stable_qapplication
    ticks = []
    timer = QTimer()
    timer.setInterval(5)
    timer.timeout.connect(lambda: ticks.append(1))
    timer.start()
    def operation(token, progress):
        progress("正在计算")
        time.sleep(0.06)
        return {"ok": True}
    worker = Primer3Worker(operation, context=("window", "document", 1))
    worker.start()
    settle(app, lambda: worker.wait(0))
    timer.stop()
    assert len(ticks) >= 2
    assert worker.result == {"ok": True}
    assert worker.context == ("window", "document", 1)
    assert worker.error is None
    worker.deleteLater()


def test_worker_cancellation_drops_result(stable_qapplication):
    def operation(token, progress):
        while True:
            token.raise_if_cancelled()
            time.sleep(0.001)
    worker = Primer3Worker(operation)
    worker.start()
    worker.cancel()
    settle(stable_qapplication, lambda: worker.wait(0))
    assert worker.cancelled
    assert worker.result is None
    assert worker.error is None
    worker.deleteLater()


def test_worker_failure_never_reuses_previous_result(stable_qapplication):
    def operation(token, progress):
        raise ValueError("协议输出损坏")
    worker = Primer3Worker(operation)
    worker.start()
    settle(stable_qapplication, lambda: worker.wait(0))
    assert worker.result is None
    assert isinstance(worker.error, ValueError)
    assert not worker.cancelled
    worker.deleteLater()


def test_workers_have_independent_cancellation(stable_qapplication):
    def operation(token, progress):
        time.sleep(0.03)
        token.raise_if_cancelled()
        return "complete"
    first, second = Primer3Worker(operation), Primer3Worker(operation)
    first.start(); second.start()
    first.cancel()
    settle(stable_qapplication, lambda: first.wait(0) and second.wait(0))
    assert first.cancelled and first.result is None
    assert not second.cancelled and second.result == "complete"
    first.deleteLater(); second.deleteLater()

# Integrated cases are appended to tests/test_primer3_ui.py after PR3 passes.
import json
import threading
from types import SimpleNamespace

import pytest
from Bio.Seq import Seq
from PySide6.QtCore import QEvent, QCoreApplication
from PySide6.QtTest import QSignalSpy
from PySide6.QtWidgets import QMessageBox, QDialogButtonBox
from shiboken6 import Shiboken

from sproutgene.ui.primer_dialog import PrimerDesignDialog
from sproutgene.ui.primer3_engine_dialog import Primer3EngineDialog
from sproutgene.ui.sequence_navigation import SequenceSelectionInfoBar
from sproutgene.core.thermodynamics import TmEstimate, TmConditions
from sproutgene.utils import settings
from tests.qt_thread_barriers import hold_native_thread_exit


UI_TEMPLATE = "ACGT" * 100


@pytest.fixture(autouse=True)
def primer3_no_modal_messages(monkeypatch):
    calls = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **kw: calls.append(("warning", a)))
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **kw: calls.append(("information", a)))
    return calls


def ui_design_result(request, count=1, start=0):
    template = request.template
    raw = {"PRIMER_PAIR_NUM_RETURNED": count, "PRIMER_PAIR_EXPLAIN": "fixture complete"}
    for i in range(count):
        left, right, size = start + i, start + i + 100, 18
        raw.update({f"PRIMER_LEFT_{i}": [left, size], f"PRIMER_RIGHT_{i}": [right, size],
            f"PRIMER_LEFT_{i}_SEQUENCE": template[left:left + size],
            f"PRIMER_RIGHT_{i}_SEQUENCE": str(Seq(template[right - size + 1:right + 1]).reverse_complement()),
            f"PRIMER_PAIR_{i}_PRODUCT_SIZE": right - left + 1,
            f"PRIMER_LEFT_{i}_TM": 60., f"PRIMER_RIGHT_{i}_TM": 60.,
            f"PRIMER_LEFT_{i}_GC_PERCENT": 50., f"PRIMER_RIGHT_{i}_GC_PERCENT": 50.,
            f"PRIMER_PAIR_{i}_PENALTY": 1.})
    return SimpleNamespace(raw=raw, request=request, provenance={
        "engine_version": "isolated fixture", "parameters": {"PRIMER_MIN_SIZE": 18},
        "template_sha256": "fixture template hash"})


def close_primer_owner(owner, app):
    owner.close()
    settle(app, lambda: not owner.running)
    owner.close()
    owner.deleteLater()
    app.processEvents()


def test_design_runs_async_and_repeated_submission_is_blocked(monkeypatch, stable_qapplication):
    from sproutgene.core import primer3_service
    calls = []
    def design(request, **kwargs):
        calls.append(request)
        time.sleep(.06)
        return ui_design_result(request)
    monkeypatch.setattr(primer3_service, "design", design)
    d = PrimerDesignDialog(template_seq=UI_TEMPLATE)
    try:
        d._run(); d._run()
        assert d.running and not d._run_btn.isEnabled() and d._cancel_btn.isEnabled()
        settle(stable_qapplication, lambda: not d.running)
        assert len(calls) == 1 and d._row_data
        assert "返回 1 个候选" in d._status.text()
    finally:
        close_primer_owner(d, stable_qapplication)


def test_design_input_change_cancels_old_result(monkeypatch, stable_qapplication):
    from sproutgene.core import primer3_service
    entered, release = threading.Event(), threading.Event()
    def design(request, **kwargs):
        entered.set(); assert release.wait(3)
        return ui_design_result(request)
    monkeypatch.setattr(primer3_service, "design", design)
    d = PrimerDesignDialog(template_seq=UI_TEMPLATE)
    try:
        d._run(); assert entered.wait(3)
        d._product_max.setValue(600)
        release.set()
        settle(stable_qapplication, lambda: not d.running)
        assert not d._row_data and d.backfill_result() is None
        assert "结果不完整" in d._status.text()
    finally:
        release.set(); close_primer_owner(d, stable_qapplication)


def test_design_late_result_from_previous_document_is_rejected(monkeypatch, stable_qapplication):
    from sproutgene.core import primer3_service
    monkeypatch.setattr(primer3_service, "design", lambda request, **kw: ui_design_result(request))
    context = ["original"]
    d = PrimerDesignDialog(template_seq=UI_TEMPLATE, context_provider=lambda: context[0])
    try:
        d._run(); assert d._worker.wait(3000)
        context[0] = "another document"
        settle(stable_qapplication, lambda: not d.running)
        assert not d._row_data and not d._backfill_btn.isEnabled()
        assert "失效" in d._status.text()
    finally:
        close_primer_owner(d, stable_qapplication)


def test_design_cancel_after_native_exit_discards_queued_result(monkeypatch, stable_qapplication):
    from sproutgene.core import primer3_service
    monkeypatch.setattr(primer3_service, "design", lambda request, **kw: ui_design_result(request))
    d = PrimerDesignDialog(template_seq=UI_TEMPLATE)
    try:
        d._run(); assert d._worker.wait(3000)
        d.cancel()
        settle(stable_qapplication, lambda: not d.running)
        assert not d._row_data and d.backfill_result() is None
        assert "已取消" in d._status.text()
    finally:
        close_primer_owner(d, stable_qapplication)


@pytest.mark.parametrize("allow_backfill, change_template", [(False, False), (True, True)])
def test_local_or_changed_template_cannot_backfill(monkeypatch, stable_qapplication,
                                                   allow_backfill, change_template):
    from sproutgene.core import primer3_service
    monkeypatch.setattr(primer3_service, "design", lambda request, **kw: ui_design_result(request))
    d = PrimerDesignDialog(template_seq=UI_TEMPLATE, allow_backfill=allow_backfill)
    try:
        if change_template:
            d._template_input.setPlainText("T" + UI_TEMPLATE[1:])
        d._run(); settle(stable_qapplication, lambda: not d.running)
        assert d._row_data and not d._backfill_btn.isEnabled()
        d._result_table.selectRow(0); d._on_backfill()
        assert d.backfill_result() is None
    finally:
        close_primer_owner(d, stable_qapplication)


def test_complete_zero_candidates_is_not_failure(monkeypatch, stable_qapplication, primer3_no_modal_messages):
    from sproutgene.core import primer3_service
    monkeypatch.setattr(primer3_service, "design", lambda request, **kw: ui_design_result(request, 0))
    d = PrimerDesignDialog(template_seq=UI_TEMPLATE)
    try:
        d._run(); settle(stable_qapplication, lambda: not d.running)
        assert "完整完成" in d._status.text() and "未找到" in d._status.text()
        assert not d._row_data and not primer3_no_modal_messages
    finally:
        close_primer_owner(d, stable_qapplication)


@pytest.mark.parametrize("failure", [FileNotFoundError("引擎缺失"), TimeoutError("超时"),
                                     ValueError("损坏协议")])
def test_failed_design_is_incomplete_not_zero_candidates(monkeypatch, stable_qapplication, failure):
    from sproutgene.core import primer3_service
    def design(request, **kwargs):raise failure
    monkeypatch.setattr(primer3_service, "design", design)
    d = PrimerDesignDialog(template_seq=UI_TEMPLATE)
    try:
        d._run(); settle(stable_qapplication, lambda: not d.running)
        assert "结果不完整" in d._status.text() and "未找到" not in d._status.text()
        assert not d._row_data and not d._backfill_btn.isEnabled()
    finally:
        close_primer_owner(d, stable_qapplication)


@pytest.mark.parametrize("next_outcome", ["cancel", "input_changed", "error"])
def test_previous_real_design_source_disappears_during_retry_and_failure(
        monkeypatch, stable_qapplication, next_outcome):
    """Old valid provenance must not describe an in-flight or failed retry."""
    from sproutgene.core import primer3_service
    from tests.test_primer_backfill import TEMPLATE
    entered, release = threading.Event(), threading.Event()
    d = PrimerDesignDialog(template_seq=TEMPLATE)
    try:
        # Establish an actual independent-CLI result with real engine metadata.
        d._run(); settle(stable_qapplication, lambda: not d.running)
        assert d._row_data and d._backfill_btn.isEnabled()
        previous_source = json.loads(d._metadata.toolTip())
        assert previous_source["engine"]["engine_version"] == "2.6.1+sgcli1"
        assert previous_source["engine"]["build_id"]

        def retry(request, cancellation_token, **kwargs):
            entered.set()
            while not release.wait(.002):
                cancellation_token.raise_if_cancelled()
            if next_outcome == "error":
                raise ValueError("测试重试协议损坏")
            return ui_design_result(request)
        monkeypatch.setattr(primer3_service, "design", retry)
        d._run(); assert entered.wait(3)
        assert d.running and not d._row_data and not d._backfill_btn.isEnabled()
        assert "尚无有效设计结果" in d._metadata.text()
        assert d._metadata.toolTip() == ""
        if next_outcome == "cancel":
            d.cancel()
        elif next_outcome == "input_changed":
            d._product_max.setValue(d._product_max.value() + 1)
        else:
            release.set()
        settle(stable_qapplication, lambda: not d.running)
        assert not d._row_data and not d._backfill_btn.isEnabled()
        assert d.backfill_result() is None
        assert d._metadata.toolTip() == ""
        assert "结果不完整" in d._status.text()
    finally:
        release.set(); close_primer_owner(d, stable_qapplication)


def test_design_closing_waits_for_native_exit_without_blocking(monkeypatch, stable_qapplication):
    from sproutgene.core import primer3_service
    release = threading.Event()
    def design(request, **kwargs):
        assert release.wait(3)
        return ui_design_result(request)
    monkeypatch.setattr(primer3_service, "design", design)
    d = PrimerDesignDialog(template_seq=UI_TEMPLATE)
    d.show(); d._run()
    worker = d._worker
    entered, native_release = hold_native_thread_exit(worker)
    closed = QSignalSpy(d.finished)
    try:
        release.set(); assert entered.wait(3)
        d.close()
        assert d.isVisible() and closed.count() == 0 and not worker.wait(0)
        ticks = []; timer = QTimer(); timer.setInterval(5)
        timer.timeout.connect(lambda: ticks.append(1)); timer.start()
        settle(stable_qapplication, lambda: len(ticks) >= 3)
        timer.stop()
        assert d.isVisible() and Shiboken.isValid(worker)
    finally:
        native_release.set(); release.set()
    settle(stable_qapplication, lambda: not d.running)
    assert closed.count() == 1 and not d.isVisible() and not d._row_data
    d.deleteLater(); stable_qapplication.processEvents()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    assert not Shiboken.isValid(d) and not Shiboken.isValid(worker)


def test_tm_rapid_selection_keeps_latest_request_and_immediate_gc(monkeypatch, stable_qapplication):
    from sproutgene.ui import sequence_navigation
    calls = []
    def calculate(sequence, conditions, **kwargs):
        calls.append(sequence)
        return TmEstimate(float(len(sequence)), "SantaLucia 最近邻法")
    monkeypatch.setattr(sequence_navigation, "calculate_tm", calculate)
    bar = SequenceSelectionInfoBar()
    try:
        for end in range(3, 50):
            bar.set_selection(UI_TEMPLATE, 0, end, [], [])
        assert "49 bp" in bar._summary.text() and "GC " in bar._summary.text()
        assert "Tm 计算中" in bar._summary.text() and bar._copy_forward.isEnabled()
        settle(stable_qapplication, lambda: bar._tm_estimate is not None)
        assert calls == [UI_TEMPLATE[:49]] and "Tm 49.0 °C" in bar._summary.text()
    finally:
        bar.close(); settle(stable_qapplication, lambda: not bar.tm_running)


def test_tm_only_one_running_and_latest_pending_task(monkeypatch, stable_qapplication):
    from sproutgene.ui import sequence_navigation
    entered, release = threading.Event(), threading.Event()
    calls = []
    def calculate(sequence, conditions, **kwargs):
        calls.append(sequence)
        if len(calls) == 1:
            entered.set(); assert release.wait(3)
        return TmEstimate(float(len(sequence)), "SantaLucia 最近邻法")
    monkeypatch.setattr(sequence_navigation, "calculate_tm", calculate)
    bar = SequenceSelectionInfoBar()
    try:
        bar.set_selection(UI_TEMPLATE, 0, 20, [], [])
        bar._tm_timer.stop(); bar._start_tm(); assert entered.wait(3)
        old_worker = bar._tm_worker
        for end in range(21, 55):
            bar.set_selection(UI_TEMPLATE, 0, end, [], [])
        assert bar._tm_worker is old_worker and len(calls) == 1
        release.set()
        settle(stable_qapplication, lambda: bar._tm_estimate is not None)
        assert len(calls) == 2 and calls[-1] == UI_TEMPLATE[:54]
        assert "Tm 54.0 °C" in bar._summary.text()
    finally:
        release.set(); bar.close(); settle(stable_qapplication, lambda: not bar.tm_running)


def test_tm_clear_and_document_switch_drop_late_result(monkeypatch, stable_qapplication):
    from sproutgene.ui import sequence_navigation
    monkeypatch.setattr(sequence_navigation, "calculate_tm",
                        lambda sequence, conditions, **kw: TmEstimate(60., "SantaLucia 最近邻法"))
    context = [1]
    bar = SequenceSelectionInfoBar(context_provider=lambda: context[0])
    try:
        bar.set_selection(UI_TEMPLATE, 0, 20, [], [])
        bar._tm_timer.stop(); bar._start_tm(); assert bar._tm_worker.wait(3000)
        context[0] = 2; bar.clear()
        settle(stable_qapplication, lambda: not bar.tm_running)
        assert bar._tm_estimate is None and bar.isHidden()
    finally:
        bar.close()


def test_tm_tooltip_uses_actual_custom_nn_threshold(monkeypatch, stable_qapplication):
    from sproutgene.ui import sequence_navigation
    monkeypatch.setattr(sequence_navigation, "calculate_tm",
        lambda sequence, conditions, **kw: TmEstimate(60., "长选区经验式估算"))
    bar = SequenceSelectionInfoBar(tm_conditions=TmConditions(max_nn_length=30))
    try:
        bar.set_selection(UI_TEMPLATE, 0, 40, [], [])
        settle(stable_qapplication, lambda: bar._tm_estimate is not None)
        assert "超过 30 bp" in bar._summary.toolTip()
        assert "超过 60 bp" not in bar._summary.toolTip()
    finally:
        bar.close(); settle(stable_qapplication, lambda: not bar.tm_running)


def test_engine_configuration_saves_only_detected_path(monkeypatch, stable_qapplication):
    from sproutgene.core import primer3_engine
    saved = []
    monkeypatch.setattr(settings, "get_primer3_engine_directory", lambda: "old engine")
    monkeypatch.setattr(settings, "set_primer3_engine_directory", saved.append)
    monkeypatch.setattr(primer3_engine, "probe_engine", lambda *a, **kw: {"status": "verified"})
    d = Primer3EngineDialog()
    try:
        d._directory.setText("new engine")
        d.accept(); assert not saved
        d._start_probe(); settle(stable_qapplication, lambda: not d.running)
        assert d._buttons.button(QDialogButtonBox.StandardButton.Save).isEnabled()
        d.accept()
        assert saved == [str(Path("new engine").resolve())]
    finally:
        close_primer_owner(d, stable_qapplication)


def test_engine_configuration_cancel_preserves_old_settings(monkeypatch, stable_qapplication):
    from sproutgene.core import primer3_engine
    saved = []
    def probe(config, cancellation_token):
        while True:
            cancellation_token.raise_if_cancelled(); time.sleep(.001)
    monkeypatch.setattr(settings, "get_primer3_engine_directory", lambda: "old engine")
    monkeypatch.setattr(settings, "set_primer3_engine_directory", saved.append)
    monkeypatch.setattr(primer3_engine, "probe_engine", probe)
    d = Primer3EngineDialog()
    try:
        d._directory.setText("new engine"); d._start_probe(); d.cancel()
        settle(stable_qapplication, lambda: not d.running)
        d.accept()
        assert not saved and "取消" in d._status.text()
    finally:
        close_primer_owner(d, stable_qapplication)


def primer_window_pair(tmp_path):
    from Bio.SeqRecord import SeqRecord
    from sproutgene.core.sgene_format import export_sgene
    from sproutgene.ui.main_window import MainWindow
    paths = []
    for name in ("a", "b", "c"):
        path = tmp_path / f"{name}.sgene"
        record = SeqRecord(Seq(UI_TEMPLATE), id=name, name=name,
            annotations={"molecule_type": "DNA", "topology": "circular"})
        export_sgene(record, path)
        paths.append(path)
    first = MainWindow()
    first._open_file(str(paths[0])); first._open_file(str(paths[1]))
    second = first._window_group.new_window(first)
    second._open_file(str(paths[2]))
    return first, second


def start_window_tm(window):
    window._seq_view.set_selection(0, 20)
    window._selection_info_bar._tm_timer.stop()
    window._selection_info_bar._start_tm()
    assert window._selection_info_bar.tm_running


def drain_window_group(group, app):
    for window in list(group.windows):
        window._selection_info_bar.cancel_tasks()
    settle(app, lambda: not any(w._selection_info_bar.tm_running for w in group.windows))
    for window in list(group.windows):
        window.close(); window.deleteLater()
    app.processEvents()


def test_two_window_tm_close_and_quit_keep_cancellation_independent(monkeypatch, stable_qapplication, tmp_path):
    from sproutgene.ui import sequence_navigation
    def calculate(sequence, conditions, cancellation_token, **kwargs):
        while True:
            cancellation_token.raise_if_cancelled(); time.sleep(.001)
    monkeypatch.setattr(sequence_navigation, "calculate_tm", calculate)
    first, second = primer_window_pair(tmp_path)
    group = first._window_group
    try:
        start_window_tm(first); start_window_tm(second)
        assert not group.close_window(first, prompt=False)
        settle(stable_qapplication, lambda: not first._selection_info_bar.tm_running)
        assert second._selection_info_bar.tm_running
        assert len(group.windows) == 2 and first._sessions and second._sessions
        assert not group.quit_all()
        settle(stable_qapplication, lambda: not second._selection_info_bar.tm_running)
        assert group.quit_all() and not group.windows
    finally:
        drain_window_group(group, stable_qapplication)


def test_running_tm_prevents_unsafe_move_and_merge_then_succeeds(monkeypatch, stable_qapplication, tmp_path):
    from sproutgene.ui import sequence_navigation
    def calculate(sequence, conditions, cancellation_token, **kwargs):
        while True:
            cancellation_token.raise_if_cancelled(); time.sleep(.001)
    monkeypatch.setattr(sequence_navigation, "calculate_tm", calculate)
    first, second = primer_window_pair(tmp_path)
    group = first._window_group
    original = [(w, list(w._sessions)) for w in group.windows]
    try:
        start_window_tm(first); start_window_tm(second)
        with pytest.raises(ValueError, match="Primer3"):
            group.move_current(first)
        with pytest.raises(ValueError, match="Primer3"):
            group.merge_into(first)
        assert all(w._sessions == sessions for w, sessions in original)
        assert len(group.windows) == 2
        first._selection_info_bar.cancel_tasks(); second._selection_info_bar.cancel_tasks()
        settle(stable_qapplication, lambda: not first._selection_info_bar.tm_running and
                                          not second._selection_info_bar.tm_running)
        destination = group.move_current(first)
        assert len(group.windows) == 3 and destination._active_session.owner is destination
        # Debounced work has not started; it must be cancelled by document render.
        assert group.merge_into(second)
        assert group.windows == [second] and len(second._sessions) == 3
    finally:
        drain_window_group(group, stable_qapplication)


def test_real_cli_backfill_undo_save_reopen_without_engine_dependency(monkeypatch, stable_qapplication, tmp_path):
    from Bio.SeqRecord import SeqRecord
    from sproutgene.core.sgene_format import export_sgene
    from sproutgene.ui.main_window import MainWindow
    from tests.test_primer_backfill import TEMPLATE
    source, destination = tmp_path / "source.sgene", tmp_path / "设计来源.sgene"
    record = SeqRecord(Seq(TEMPLATE), id="primer-cli", name="primer-cli",
        annotations={"molecule_type": "DNA", "topology": "linear"})
    export_sgene(record, source)
    window = MainWindow()
    reopened = None
    dialog = None
    try:
        assert window._open_file(str(source))
        source_version = window._project_state.current.version_id
        source_id = window._active_session.session_id
        dialog = window._primer_design_dialog(TEMPLATE)
        dialog._run(); settle(stable_qapplication, lambda: not dialog.running)
        assert dialog._row_data
        dialog._result_table.selectRow(0); dialog._on_backfill()
        window._apply_dialog_backfill(dialog, "引物设计")
        assert len(window._design_workspace.primers) == 2 and window._is_modified()
        feature = window._record.features[-1]
        encoded = feature.qualifiers["sproutgene_primer3_provenance"][0]
        provenance = json.loads(encoded)
        assert provenance["is_complete"] and provenance["profile"] == "gui"
        assert provenance["engine"]["engine_version"] and provenance["engine"]["build_id"]
        assert provenance["source_document"]["document_id"] == source_id
        assert provenance["source_document"]["sequence_version"] == source_version
        assert len(provenance["selected_pair"]["primers"]) == 2
        assert set(provenance["primer_entity_ids"]) == {
            primer.primer_id for primer in window._design_workspace.primers}
        before_workspace = window._design_workspace
        window._on_undo()
        assert not window._design_workspace.primers and not window._record.features
        window._on_redo()
        assert window._design_workspace == before_workspace
        assert window._record.features[-1].qualifiers["sproutgene_primer3_provenance"] == [encoded]
        assert window._save_to_path(str(destination)) and not window._is_modified()
        assert window._close_document() and not window._sessions
        monkeypatch.setattr(settings, "get_primer3_engine_directory", lambda: str(tmp_path / "missing engine"))
        reopened = MainWindow()
        assert reopened._open_file(str(destination))
        assert reopened._design_workspace == before_workspace
        assert str(reopened._record.seq) == TEMPLATE
        assert reopened._record.features[-1].qualifiers["sproutgene_primer3_provenance"] == [encoded]
        tree = reopened._design_panel.tree
        primer_item = tree.topLevelItem(0).child(0)
        tree.setCurrentItem(primer_item)
        assert "原始设计引擎" in reopened._design_panel.details.toPlainText()
        assert provenance["engine"]["engine_version"] in reopened._design_panel.details.toPlainText()
        assert reopened._replace_sequence_range(0, 1, "T")
        reopened._on_undo()
        assert str(reopened._record.seq) == TEMPLATE
        assert reopened._design_workspace == before_workspace
    finally:
        if dialog is not None:close_primer_owner(dialog, stable_qapplication)
        for owner in (window, reopened):
            if owner is not None:
                drain_window_group(owner._window_group, stable_qapplication)


def test_historical_primer_is_explicit_without_fabricated_engine(monkeypatch, stable_qapplication):
    from sproutgene.core.design_workspace import DesignWorkspace, PrimerEntity
    from sproutgene.ui.design_objects_panel import DesignObjectsPanel
    panel = DesignObjectsPanel()
    try:
        primer = PrimerEntity("historical", "old primer", "ACGT", 0, 4, 1, "old-sequence-version")
        panel.refresh(DesignWorkspace(primers=(primer,)))
        panel.tree.setCurrentItem(panel.tree.topLevelItem(0).child(0))
        text = panel.details.toPlainText()
        assert "历史结果或手工对象，未记录引擎版本" in text
        assert "重开不自动重算" in text and "2.6.1" not in text
    finally:
        panel.close(); panel.deleteLater()


def test_gui_builtin_engine_ignores_sdk_environment(monkeypatch):
    from sproutgene.ui.primer3_worker import gui_engine_config
    from sproutgene.core.primer3_engine import default_engine_config, bundled_engine_config
    monkeypatch.setenv("SPROUTGENE_PRIMER3_ENGINE", "/sdk/external/fixture")
    monkeypatch.setattr(settings, "get_primer3_engine_directory", lambda: "")
    assert default_engine_config().directory == "/sdk/external/fixture"
    assert gui_engine_config() == bundled_engine_config()


def test_quit_requests_cancellation_for_all_primer3_windows(monkeypatch, stable_qapplication, tmp_path):
    from sproutgene.ui import sequence_navigation
    def calculate(sequence, conditions, cancellation_token, **kwargs):
        while True:
            cancellation_token.raise_if_cancelled(); time.sleep(.001)
    monkeypatch.setattr(sequence_navigation, "calculate_tm", calculate)
    first, second = primer_window_pair(tmp_path)
    group = first._window_group
    try:
        start_window_tm(first); start_window_tm(second)
        first_worker, second_worker = first._selection_info_bar._tm_worker, second._selection_info_bar._tm_worker
        assert not group.quit_all()
        assert first_worker.token.is_cancelled and second_worker.token.is_cancelled
        settle(stable_qapplication, lambda: not first._selection_info_bar.tm_running and
                                          not second._selection_info_bar.tm_running)
        assert group.quit_all()
    finally:
        drain_window_group(group, stable_qapplication)


@pytest.mark.parametrize("kind", ["engine", "tm"])
def test_engine_or_tm_owner_defers_close_until_native_exit(monkeypatch, stable_qapplication, kind):
    release = threading.Event()
    if kind == "engine":
        from sproutgene.core import primer3_engine
        def probe(*args, **kwargs):
            assert release.wait(3)
            return {"passed": True}
        monkeypatch.setattr(primer3_engine, "probe_engine", probe)
        owner = Primer3EngineDialog()
        owner.show(); owner._start_probe()
        worker = owner._worker
        running = lambda: owner.running
    else:
        from sproutgene.ui import sequence_navigation
        def calculate(*args, **kwargs):
            assert release.wait(3)
            return TmEstimate(60., "SantaLucia 最近邻法")
        monkeypatch.setattr(sequence_navigation, "calculate_tm", calculate)
        owner = SequenceSelectionInfoBar()
        owner.set_selection(UI_TEMPLATE, 0, 20, [], [])
        owner._tm_timer.stop(); owner._start_tm()
        worker = owner._tm_worker
        running = lambda: owner.tm_running
    native_entered, native_release = hold_native_thread_exit(worker)
    try:
        release.set(); assert native_entered.wait(3)
        owner.close()
        assert owner.isVisible() and not worker.wait(0)
        ticks = []; timer = QTimer(); timer.setInterval(5)
        timer.timeout.connect(lambda: ticks.append(1)); timer.start()
        settle(stable_qapplication, lambda: len(ticks) >= 3)
        timer.stop()
        assert owner.isVisible() and Shiboken.isValid(worker)
    finally:
        native_release.set(); release.set()
    settle(stable_qapplication, lambda: not running())
    assert not owner.isVisible()
    owner.deleteLater(); stable_qapplication.processEvents()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    assert not Shiboken.isValid(owner) and not Shiboken.isValid(worker)


@pytest.mark.parametrize("match", [True, False, None])
def test_engine_settings_reports_release_build_comparison(monkeypatch, stable_qapplication, match):
    from sproutgene.core import primer3_engine
    identity = SimpleNamespace(manifest_sha256="release-manifest", build_id="release-build",
                               parameter_sha256="release-parameters")
    report = dict(passed=True, manifest_sha256="release-manifest" if match else "external-manifest",
                  build_id="release-build" if match else "external-build",
                  parameter_sha256="release-parameters" if match else "external-parameters")
    monkeypatch.setattr(primer3_engine, "probe_engine", lambda *a, **kw: report)
    if match is None:
        def missing(*args):raise primer3_engine.Primer3EngineError("测试随附引擎不可用")
        monkeypatch.setattr(primer3_engine, "inspect_engine", missing)
    else:
        monkeypatch.setattr(primer3_engine, "inspect_engine", lambda *a: identity)
    d = Primer3EngineDialog()
    try:
        d._start_probe(); settle(stable_qapplication, lambda: not d.running)
        assert d._validation["matches_release_build"] is match
        assert ("与随附验收构建一致" if match is True else
                "与随附验收版本不同" if match is False else "无法核对随附验收构建") in d._status.text()
        assert d._buttons.button(QDialogButtonBox.StandardButton.Save).isEnabled()
        assert "matches_release_build" in d._details.toPlainText()
    finally:
        close_primer_owner(d, stable_qapplication)
