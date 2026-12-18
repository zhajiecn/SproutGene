"""统一双序列比对服务的语义与 UI 接入测试。"""

import time

import pytest
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from sproutgene.align import align_pairwise
from sproutgene.core.alignment import (
    AlignmentRequest,
    AlignmentService,
    AlignmentValidationError,
)
from sproutgene.core.tasks import CancellationToken, TaskCancelled


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


def _wait_until(qapp, predicate, timeout_ms: int = 3_000):
    deadline = time.monotonic() + timeout_ms / 1_000
    while time.monotonic() < deadline:
        qapp.processEvents()
        if predicate():
            return
        QTest.qWait(10)
    raise AssertionError("后台任务未在限定时间内结束")


def test_global_result_exposes_recomputable_statistics_and_coordinates():
    result = AlignmentService().align(
        AlignmentRequest("ATGCGTAC", "ATGCGGTAC", reference_id="ref", query_id="query")
    )

    assert result.status == "ok"
    assert result.ref == "ATGCG-TAC"
    assert result.query == "ATGCGGTAC"
    assert result.cigar == "5=1I3="
    assert result.matches == 8
    assert result.mismatches == 0
    assert result.insertions == 1
    assert result.deletions == 0
    assert result.overlap_length == 8
    assert result.identity_pct == 100.0
    assert result.reference_coverage_pct == 100.0
    assert result.query_coverage_pct == 100.0
    assert result.blocks[0].reference_start == 0
    assert result.blocks[-1].query_end == 9


def test_local_no_hit_is_an_explicit_result_instead_of_index_error():
    result = align_pairwise("AAAA", "CCCC", mode="local")

    assert result.status == "no_hit"
    assert result.length == 0
    assert result.identity_pct == 0.0
    assert result.reference_start is None
    assert result.query_start is None


def test_local_result_uses_original_coordinates_and_coverage():
    result = align_pairwise("TTATGCAA", "ATGC", mode="local")

    assert result.status == "ok"
    assert (result.reference_start, result.reference_end) == (2, 6)
    assert (result.query_start, result.query_end) == (0, 4)
    assert result.identity_pct == 100.0
    assert result.reference_coverage_pct == 50.0
    assert result.query_coverage_pct == 100.0
    assert result.overlap_coverage_pct == 100.0


def test_ambiguous_iupac_bases_are_not_reported_as_confirmed_identity():
    result = align_pairwise("NNNN", "NNNN")

    assert result.matches == 0
    assert result.unknowns == 4
    assert result.identity_pct == 0.0
    assert result.cigar == "4?"


@pytest.mark.parametrize(
    "alignment_request, match",
    [
        (AlignmentRequest("", "ATGC"), "均不能为空"),
        (AlignmentRequest("ATGU", "ATGU"), "DNA 序列包含不支持的字符"),
        (AlignmentRequest("ATGC", "ATGC", mode="semi-global"), "mode 必须"),
        (AlignmentRequest("ATGC", "ATGC", max_sequence_length=0), "必须为正整数"),
        (AlignmentRequest("ATGC", "ATGC", max_alignment_cells=0), "必须为正整数"),
        (AlignmentRequest("A" * 10, "A" * 10, max_alignment_cells=99), "比对矩阵需要 100"),
    ],
)
def test_invalid_requests_have_deterministic_errors(alignment_request, match):
    with pytest.raises(AlignmentValidationError, match=match):
        AlignmentService().align(alignment_request)


def test_rna_and_multiple_optima_are_reported_explicitly():
    rna_result = align_pairwise("AUGC", "AUGC", alphabet="RNA")
    tied_result = align_pairwise("A", "AA")

    assert rna_result.matches == 4
    assert tied_result.multiple_optimal_solutions is True


def test_pre_cancelled_request_stops_before_alignment():
    token = CancellationToken()
    token.cancel()

    with pytest.raises(TaskCancelled):
        AlignmentService().align(AlignmentRequest("ATGC", "ATGC"), token)


def test_worker_emits_cancelled_for_a_pre_cancelled_task(qapp):
    from sproutgene.ui.alignment_worker import AlignmentWorker

    token = CancellationToken()
    token.cancel()
    worker = AlignmentWorker(AlignmentRequest("ATGC", "ATGC"), token)
    states = []
    worker.cancelled.connect(lambda: states.append("cancelled"))
    worker.succeeded.connect(lambda result: states.append("succeeded"))

    worker.run()

    assert states == ["cancelled"]


def test_manual_dialog_uses_shared_alignment_service(qapp, monkeypatch):
    from sproutgene.ui.alignment_dialog import AlignmentDialog

    dialog = AlignmentDialog()
    dialog._ref_input.setPlainText("ATGC")
    dialog._query_input.setPlainText("ATGC")
    captured = {}
    original_align = AlignmentService.align

    def recording_align(service, request, cancellation_token=None):
        captured["request"] = request
        return original_align(service, request, cancellation_token)

    monkeypatch.setattr(AlignmentService, "align", recording_align)
    dialog._run_pairwise()

    _wait_until(qapp, lambda: dialog._thread is None)
    assert captured["request"].alphabet == "DNA"
    assert captured["request"].mode == "global"
    rendered = dialog._alignment_view.toPlainText()
    assert "严格一致: 4/4 (100.0%)" in rendered
    assert "参考覆盖: 100.0%" in rendered
    dialog.close()


def test_manual_dialog_handles_unexpected_errors_without_terminating(qapp, monkeypatch):
    from sproutgene.ui.alignment_dialog import AlignmentDialog, QMessageBox

    dialog = AlignmentDialog()
    dialog._ref_input.setPlainText("ATGC")
    dialog._query_input.setPlainText("ATGC")
    messages = []

    def fail_alignment(service, request, cancellation_token=None):
        raise RuntimeError("simulated renderer failure")

    monkeypatch.setattr(AlignmentService, "align", fail_alignment)
    monkeypatch.setattr(
        QMessageBox,
        "warning",
        lambda parent, title, message: messages.append((title, message)),
    )

    dialog._run_pairwise()

    _wait_until(qapp, lambda: dialog._thread is None)
    assert messages == [("比对失败", "比对未完成，程序仍可继续使用。\n\n错误详情: simulated renderer failure")]
    dialog.close()


def test_alignment_view_marks_ambiguous_columns_as_unknown(qapp):
    from sproutgene.ui.alignment_view import AlignmentView

    result = align_pairwise("NN", "NN")
    view = AlignmentView()
    view.show_result(result)

    assert "模糊: 2" in view.toPlainText()
    assert "??" in view.toPlainText()
    view.close()


def test_alignment_view_windows_results_and_maps_source_coordinates(qapp):
    from sproutgene.ui.alignment_view import AlignmentView

    result = align_pairwise("A" * 2_000, "A" * 2_000)
    view = AlignmentView()
    view.show_result(result)

    assert (view.window_start, view.window_end) == (0, 1_600)
    assert view.source_coordinates_at(1_599) == (1_599, 1_599)
    view.next_window()
    assert (view.window_start, view.window_end) == (400, 2_000)
    assert "显示比对列: 401–2,000 / 2,000" in view.toPlainText()
    view.close()

    indel_view = AlignmentView()
    indel_view.show_result(align_pairwise("ATGCGTAC", "ATGCGGTAC"))
    assert indel_view.source_coordinates_at(5) == (None, 5)
    indel_view.close()
