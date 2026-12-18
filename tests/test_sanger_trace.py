"""Sanger trace 数据契约与峰图交互测试。"""
from __future__ import annotations

import pytest
from types import SimpleNamespace
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from PySide6.QtCore import QPoint, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from sproutgene.align import align_pairwise
from sproutgene.core.sanger_trace import (
    reverse_complement_bases,
    trace_from_seqrecord,
)
from sproutgene.core.alignment import AlignmentRequest
from sproutgene.core.tasks import CancellationToken


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


def _mock_abi_record() -> SeqRecord:
    record = SeqRecord(Seq("ACGT"), id="mock", name="mock-read")
    record.letter_annotations["phred_quality"] = [5, 25, 15, 35]
    record.annotations["abif_raw"] = {
        "FWO_1": b"GATC",
        "DATA9": (1, 3, 8, 2, 1, 2, 1, 3, 2, 4, 7, 3),   # G
        "DATA10": (2, 4, 1, 3, 8, 2, 3, 1, 4, 2, 2, 1),  # A
        "DATA11": (1, 2, 3, 1, 2, 4, 1, 2, 8, 3, 2, 4),  # T
        "DATA12": (2, 1, 2, 4, 3, 8, 2, 1, 2, 3, 1, 9),  # C
        "PLOC2": (2, 5, 8, 11),
    }
    return record


def test_trace_record_keeps_quality_peak_locations_and_canonical_channels():
    trace = trace_from_seqrecord(_mock_abi_record())

    assert trace.bases == "ACGT"
    assert trace.sample_name == "mock-read"
    assert trace.qualities == (5, 25, 15, 35)
    assert trace.peak_locations == (2, 5, 8, 11)
    assert trace.channels["G"][2] == 8
    assert trace.channels["A"][5] == 2
    assert trace.channels["T"][8] == 8
    assert trace.channels["C"][11] == 9
    assert trace.quality_available and trace.peak_locations_available
    assert trace.channels_available and trace.sample_count == 12
    assert trace.low_quality_indices() == (0, 2)
    assert trace.trim_suggestion() == (1, 4)
    assert trace.warnings == ()

    fallback = _mock_abi_record()
    fallback.annotations["abif_raw"]["PLOC1"] = fallback.annotations["abif_raw"].pop("PLOC2")
    assert trace_from_seqrecord(fallback).peak_locations == (2, 5, 8, 11)


def test_trace_record_degrades_explicitly_when_abi_fields_are_missing_or_invalid():
    incomplete = SeqRecord(Seq("AC"), id="incomplete")
    trace = trace_from_seqrecord(incomplete)
    assert not trace.quality_available
    assert not trace.peak_locations_available
    assert not trace.channels_available
    assert "文件未提供 Phred 质量" in trace.warnings
    assert "文件未提供碱基峰位置" in trace.warnings
    assert "文件未提供完整的 A/C/G/T 峰图通道" in trace.warnings

    raw = dict(_mock_abi_record().annotations["abif_raw"])
    raw["PLOC2"] = (1,)
    raw["DATA12"] = (1, 2)
    invalid = SimpleNamespace(
        seq=Seq("ACGT"),
        name="invalid",
        id="invalid",
        letter_annotations={"phred_quality": [10]},
        annotations={"abif_raw": raw},
    )
    invalid_trace = trace_from_seqrecord(invalid)
    assert not invalid_trace.quality_available
    assert not invalid_trace.peak_locations_available
    assert not invalid_trace.channels_available
    assert any("不一致" in warning for warning in invalid_trace.warnings)


def test_trace_quality_and_mixed_peak_helpers_keep_prompt_and_conclusion_separate():
    trace = trace_from_seqrecord(_mock_abi_record())

    assert trace.mixed_peak_indices(0.48) == (1, 2)
    with pytest.raises(ValueError, match="质量阈值"):
        trace.low_quality_indices(-1)
    with pytest.raises(ValueError, match="比例"):
        trace.mixed_peak_indices(1)


def test_reverse_read_is_compared_as_reverse_complement_when_it_scores_better(qapp):
    from sproutgene.ui.alignment_worker import AlignmentWorker

    assert reverse_complement_bases("ACGTRYSWKMBDHVN") == "NBDHVKMWSRYACGT"
    forward = AlignmentRequest("ATGC", "GCAT", query_id="read")
    reverse = AlignmentRequest("ATGC", "ATGC", query_id="read (反向互补)")
    worker = AlignmentWorker(forward, CancellationToken(), alternate_request=reverse)
    results = []
    worker.succeeded.connect(results.append)

    worker.run()

    assert len(results) == 1
    assert results[0].request.query_id == "read (反向互补)"
    assert results[0].matches == 4


def test_trace_view_click_selects_the_nearest_base(qapp):
    from sproutgene.ui.trace_view import TraceView

    trace = trace_from_seqrecord(_mock_abi_record())
    view = TraceView()
    view.resize(600, 220)
    view.set_trace(trace)
    view.show()
    qapp.processEvents()
    chosen = []
    view.base_selected.connect(chosen.append)
    start, end = view._sample_window(trace.sample_count)
    plot = view.rect().adjusted(42, 24, -12, -38)
    x = round(view._x_for_sample(trace.peak_locations[2], start, end, plot))
    QTest.mouseClick(view, Qt.MouseButton.LeftButton, pos=QPoint(x, 100))

    assert chosen == [2]
    assert view.selected_base == 2
    view.close()


def test_trace_selection_moves_to_the_corresponding_alignment_column(qapp):
    from sproutgene.ui.alignment_dialog import AlignmentDialog

    dialog = AlignmentDialog()
    dialog._set_trace_record(trace_from_seqrecord(_mock_abi_record()))
    dialog._on_alignment_succeeded(align_pairwise("ACGT", "ACGT"))
    dialog._on_trace_base_selected(2)

    assert dialog._column_spin.value() == 3
    assert "查询: 3" in dialog._coordinate_label.text()
    dialog.close()


def test_reverse_trace_selection_uses_original_trace_coordinates(qapp):
    from sproutgene.ui.alignment_dialog import AlignmentDialog

    trace = trace_from_seqrecord(_mock_abi_record())
    dialog = AlignmentDialog()
    dialog._set_trace_record(trace)
    result = align_pairwise(
        "ACGT", reverse_complement_bases(trace.bases), query_id="mock-read (反向互补)"
    )
    dialog._on_alignment_succeeded(result)
    dialog._on_trace_base_selected(0)

    assert dialog._column_spin.value() == 4
    assert dialog._trace_view.selected_base == 0
    dialog.close()
