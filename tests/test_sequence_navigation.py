"""N12 阶段 3：CDS 阅读框、选区信息条和全长概览回归。"""

import pytest
from Bio.SeqFeature import FeatureLocation, SeqFeature
from PySide6.QtWidgets import QApplication, QGraphicsSimpleTextItem

from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.sequence_editor import SequenceViewer
from sproutgene.ui.sequence_navigation import SequenceOverview, SequenceSelectionInfoBar
from sproutgene.core.thermodynamics import TmConditions
from tests.test_primer3_ui import settle


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def _cds(start, end, strand=1, label="reporter"):
    feature = SeqFeature(FeatureLocation(start, end, strand=strand), type="CDS")
    feature.qualifiers["label"] = label
    return feature


def test_cds_translation_tracks_align_to_codon_starts_and_stop_codons(qapp):
    view = SequenceViewer()
    view.resize(700, 400)
    # ATG AAA TAA：M、K、终止；每个字符锚定在对应三联体首碱基列。
    feature = _cds(0, 9)
    view.set_sequence("ATGAAATAA" + "C" * 120, [feature])
    assert view._cds[0]["frame"] == "+1"
    assert view._cds[0]["positions"] == [0, 3, 6]
    assert view._translation_lane_count == 1
    texts = [item.text() for item in view.scene().items()
             if isinstance(item, QGraphicsSimpleTextItem)]
    assert {"M", "K", "*"} <= set(texts)


def test_negative_cds_translation_uses_reverse_strand_coordinates(qapp):
    view = SequenceViewer()
    feature = _cds(0, 12, strand=-1)
    # 负链第一密码子应落在 end - 3，不应错误地从 start 向负方向计算。
    view.set_sequence("TTATTTCATGGG" + "C" * 120, [feature])
    assert view._cds[0]["frame"] == "-1"
    assert view._cds[0]["positions"][:3] == [9, 6, 3]


def test_reading_frame_toggle_removes_only_translation_tracks(qapp):
    view = SequenceViewer()
    feature = _cds(0, 9)
    view.set_sequence("ATGAAATAA" + "C" * 120, [feature])
    with_translation = view._block_height
    view.set_translation_frames(set())
    assert view._translation_lane_count == 0
    assert view._block_height == with_translation - 18
    assert view._features == [feature]
    view.set_translation_frames({"+1"})
    assert view._translation_lane_count == 1


def test_selection_info_bar_reports_gc_sequences_features_and_enzymes(qapp):
    feature = _cds(1, 5, label="capsid")
    view = SequenceViewer()
    view.set_sequence("AGCGTAAA", [feature], cut_sites=[("EcoRI", [3])])
    bar = SequenceSelectionInfoBar()
    bar.set_selection(view._seq, 0, 5, view._features, view._cut_site_infos)
    settle(qapp, lambda: bar._tm_estimate is not None)
    assert "1–5" in bar._summary.text()
    assert "GC 60.0%" in bar._summary.text()
    assert "Tm -18.4 °C" in bar._summary.text()
    assert "capsid" in bar._summary.text()
    assert "不是建议 PCR 退火温度" in bar._summary.toolTip()
    assert "一价盐 50 mM" in bar._summary.toolTip()
    assert bar._forward_sequence == "AGCGT"
    assert bar._reverse_sequence == "ACGCT"
    assert bar._copy_forward.isEnabled()


def test_selection_info_bar_marks_long_tm_and_explains_unavailable_tm(qapp):
    bar = SequenceSelectionInfoBar()
    bar.set_selection("ATGC" * 20, 0, 80, [], [])
    settle(qapp, lambda: bar._tm_estimate is not None)

    assert "Tm 81.5 °C†" in bar._summary.text()
    assert "长选区经验式估算" in bar._summary.toolTip()
    assert "超过 60 bp" in bar._summary.toolTip()

    bar.set_color_scheme(True)
    assert "Tm 81.5 °C†" in bar._summary.text()
    bar.set_selection("ATGCN", 0, 5, [], [])
    settle(qapp, lambda: bar._tm_estimate is not None)
    assert "Tm —" in bar._summary.text()
    assert "非 A/T/C/G 碱基" in bar._summary.toolTip()


def test_selection_info_bar_recalculates_current_selection_when_conditions_change(qapp):
    bar = SequenceSelectionInfoBar(tm_conditions=TmConditions(mv_conc=50))
    sequence = "ATGCGTACGTTACGATCGTA"
    bar.set_selection(sequence, 0, len(sequence), [], [])
    settle(qapp, lambda: bar._tm_estimate is not None)
    previous_summary = bar._summary.text()

    bar.set_tm_conditions(TmConditions(mv_conc=100))
    settle(qapp, lambda: bar._tm_estimate is not None)

    assert bar.tm_conditions.mv_conc == 100
    assert bar._summary.text() != previous_summary
    assert "一价盐 100 mM" in bar._summary.toolTip()


def test_overview_maps_clicks_and_keeps_viewport_selection_state(qapp):
    overview = SequenceOverview()
    overview.resize(500, 44)
    overview.set_data(1_000, [], [])
    overview.set_viewport(200, 350)
    overview.set_selection(240, 270)
    got = []
    overview.navigate_requested.connect(got.append)
    overview._navigate(overview._position_to_x(700))
    assert got and abs(got[-1] - 700) <= 2
    assert overview._viewport == (200, 350)
    assert overview._selection == (240, 270)


def test_main_window_syncs_selection_info_and_overview(qapp):
    window = MainWindow()
    try:
        window._open_file("test_plasmid.gb")
        window._seq_view.set_selection(20, 50)
        assert not window._selection_info_bar.isHidden()
        assert "Tm " in window._selection_info_bar._summary.text()
        assert "不是建议 PCR 退火温度" in window._selection_info_bar._summary.toolTip()
        assert window._sequence_overview._selection == (20, 50)
        assert window._sequence_overview._length == len(window._record.seq)
        window._seq_view.scroll_to_base(400)
        assert window._sequence_overview._viewport[0] >= 0
    finally:
        window.close()
