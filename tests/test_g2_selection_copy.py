"""G2 第四批：坐标边界、跨原点方向、CDS 科学语义及文档完整性。"""
from copy import deepcopy

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import BeforePosition, CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from PySide6.QtWidgets import QApplication, QDialog, QDialogButtonBox

from sproutgene.core.selection_copy import (
    dna_copy_text, selection_from_coordinates, translate_cds, translate_selection,
)
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.selection_copy_dialog import CoordinateSelectionDialog, TranslationCopyDialog
from sproutgene.ui.sequence_editor import SequenceViewer
from sproutgene.ui.sequence_navigation import SequenceSelectionInfoBar


@pytest.fixture
def qapp(stable_qapplication):
    return stable_qapplication


def cds(start, end, strand=1, **qualifiers):
    return SeqFeature(FeatureLocation(start, end, strand=strand), type="CDS",
                      qualifiers={key: [str(value)] for key, value in qualifiers.items()})


@pytest.mark.parametrize("start,end,circular,length,ranges", [
    (1, 1, False, 1, ((0, 1),)), (8, 8, True, 1, ((7, 8),)),
    (1, 8, False, 8, ((0, 8),)), (3, 6, True, 4, ((2, 6),)),
    (7, 2, True, 4, ((6, 8), (0, 2))), (8, 1, True, 2, ((7, 8), (0, 1))),
])
def test_closed_coordinate_boundaries(start, end, circular, length, ranges):
    selection = selection_from_coordinates("AaCGtTGC", start, end, circular=circular)
    assert selection.length == length
    assert selection.ranges == ranges
    assert len(dna_copy_text(selection)) == length


@pytest.mark.parametrize("start,end,circular", [(0, 2, True), (1, 9, True),
    (9, 2, True), (7, 2, False), (1.0, 3, True), (True, 3, True)])
def test_invalid_coordinates_rejected(start, end, circular):
    with pytest.raises(ValueError):
        selection_from_coordinates("ATGCATGC", start, end, circular=circular)


def test_direction_coordinates_case_and_wrap_are_consistent():
    selected = selection_from_coordinates("AaCGtTGC", 7, 2, circular=True)
    assert dna_copy_text(selected) == "GCAa"
    assert dna_copy_text(selected, reverse=True) == "tTGC"
    assert dna_copy_text(selected, with_coordinates=True).splitlines()[1:] == ["7  GC  8", "1  Aa  2"]
    assert dna_copy_text(selected, reverse=True, with_coordinates=True).splitlines()[1:] == ["2  tT  1", "8  GC  7"]
    assert dna_copy_text(selected, reverse=True, with_coordinates=True, width=1).splitlines()[1:] == ["2  t  2", "1  T  1", "8  G  8", "7  C  7"]


@pytest.mark.parametrize("frame,peptide,offset,trailing", [
    (1, "MK*", 0, 2), (2, "*NK", 1, 1), (3, "EIN", 2, 0),
    (-1, "VYF", 0, 2), (-2, "FIS", 1, 1), (-3, "LFH", 2, 0),
])
def test_six_frames_relative_to_selection(frame, peptide, offset, trailing):
    selected = selection_from_coordinates("ATGAAATAAAC", 1, 11, circular=False)
    result = translate_selection(selected, frame)
    assert result.amino_acids == peptide
    assert (result.skipped_bases, result.trailing_bases) == (offset, trailing)


def test_cross_origin_translation_joins_before_reading_codons():
    selected = selection_from_coordinates("AAATAACCCCCATG", 12, 6, circular=True)
    assert selected.sequence_5_to_3 == "ATGAAATAA"
    assert translate_selection(selected).amino_acids == "MK*"
    assert translate_selection(selected, -1).amino_acids == "LFH"


def test_genetic_code_ambiguity_stop_and_short_input():
    selected = selection_from_coordinates("ATATGATAGNNN", 1, 12, circular=False)
    assert translate_selection(selected).amino_acids == "I**X"
    assert translate_selection(selected, table=2).amino_acids == "MW*X"
    with pytest.raises(ValueError, match="完整密码子"):
        translate_selection(selection_from_coordinates("AT", 1, 2, circular=False))
    with pytest.raises(ValueError):
        translate_selection(selected, frame=0)
    with pytest.raises(ValueError):
        translate_selection(selected, table=999)
    with pytest.raises(ValueError, match="缺口"):
        translate_selection(selection_from_coordinates("AT-", 1, 3, circular=False))


def test_cds_reverse_offset_table_and_alternative_start():
    feature = cds(0, 10, -1, codon_start=2, transl_table=2)
    assert translate_cds(str(Seq("CATATGATAG").reverse_complement()), feature).amino_acids == "MW*"
    alternate = cds(0, 9, transl_table=11)
    assert translate_cds("GTGAAATAA", alternate).amino_acids == "MK*"
    assert translate_selection(selection_from_coordinates("GTGAAATAA", 1, 9, circular=False), table=11).amino_acids == "VK*"


def test_cds_join_uses_segments_excluding_introns_and_origin():
    feature = SeqFeature(CompoundLocation([
        FeatureLocation(9, 12, strand=1), FeatureLocation(0, 6, strand=1),
    ]), type="CDS")
    assert translate_cds("AAATAACCCATG", feature).amino_acids == "MK*"
    reverse = SeqFeature(CompoundLocation([
        FeatureLocation(3, 6, strand=-1), FeatureLocation(9, 15, strand=-1),
    ]), type="CDS")
    assert translate_cds("CCCCATCCC TTATTT".replace(" ", ""), reverse).amino_acids == "MK*"


@pytest.mark.parametrize("feature", [
    cds(0, 9, None), cds(0, 9, codon_start=4), cds(0, 9, transl_table=999),
    cds(0, 9, transl_except="(pos:1..3,aa:Sec)"), cds(0, 9, exception="ribosomal slippage"),
    cds(0, 10), SeqFeature(FeatureLocation(BeforePosition(0), 9, strand=1), type="CDS"),
    SeqFeature(FeatureLocation(0, 9, strand=1, ref="OTHER"), type="CDS"),
])
def test_cds_unreliable_annotations_refused(feature):
    with pytest.raises(ValueError):
        translate_cds("ATGAAATAA", feature)


def test_partial_and_mismatch_cds_have_explanations_without_mutation():
    feature = cds(0, 8, codon_start=2, translation="BAD", pseudo="")
    original = deepcopy(feature)
    result = translate_cds("AATGAAAC", feature)
    assert result.amino_acids == "MK"
    assert result.trailing_bases == 1
    assert any("完整 CDS" in n for n in result.notices)
    assert any("不一致" in n for n in result.notices)
    assert any("假基因" in n for n in result.notices)
    assert feature == original


def test_coordinate_dialog_preview_linear_refusal_and_single_base(qapp):
    dialog = CoordinateSelectionDialog("ATGCATGC", circular=False)
    dialog._start.setValue(7)
    dialog._end.setValue(2)
    assert not dialog._buttons.button(QDialogButtonBox.StandardButton.Ok).isEnabled()
    dialog._end.setValue(7)
    assert dialog.selection().length == 1
    assert dialog._buttons.button(QDialogButtonBox.StandardButton.Ok).isEnabled()
    circular = CoordinateSelectionDialog("ATGCATGC", circular=True)
    circular._start.setValue(7)
    circular._end.setValue(2)
    assert "跨越原点" in circular._preview.text()
    assert circular.selection().ranges == ((6, 8), (0, 2))


def test_translation_dialog_source_conditions_and_clipboard(qapp):
    sequence = "ATATGATAG"
    selected = selection_from_coordinates(sequence, 1, 9, circular=False)
    dialog = TranslationCopyDialog(sequence, selection=selected, feature=cds(0, 9, transl_table=2))
    assert dialog._source.currentData() == "cds"
    assert dialog.result.amino_acids == "MW*"
    assert not dialog._frame.isEnabled() and not dialog._table.isEnabled()
    dialog._copy.click()
    assert QApplication.clipboard().text() == "MW*"
    dialog._source.setCurrentIndex(0)
    assert dialog._table.currentData() == 1 and dialog.result.amino_acids == "I**"
    dialog._table.setCurrentIndex(dialog._table.findData(2))
    assert dialog.result.amino_acids == "MW*"
    dialog._source.setCurrentIndex(1)
    dialog._source.setCurrentIndex(0)
    assert dialog._table.currentData() == 2
    dialog._frame.setCurrentIndex(5)
    assert dialog.result.amino_acids == "IM"
    short = TranslationCopyDialog("AT", selection=selection_from_coordinates("AT", 1, 2, circular=False))
    assert short.result is None and not short._copy.isEnabled()


def test_sequence_and_info_render_both_physical_segments(qapp):
    view = SequenceViewer()
    view.resize(1000, 500)
    view.set_sequence("ATGC" * 10)
    view.set_bases_per_line(40)
    view.set_selection(36, 44)
    assert len(view._sel_items) == 2
    view.copy()
    assert QApplication.clipboard().text() == "ATGCATGC"
    bar = SequenceSelectionInfoBar()
    bar.set_selection(view._seq, 36, 44, [], [])
    assert "37–40 + 1–4" in bar._summary.text()
    assert "8 bp" in bar._summary.text() and "GC 50.0%" in bar._summary.text()
    assert bar._forward_sequence == "ATGCATGC"
    assert bar._reverse.text().startswith("反向互补 5′")


def test_main_sync_clipboard_save_reopen_project_switch(qapp, tmp_path):
    window = MainWindow()
    try:
        assert window._open_file("tests/fixtures/circular_cross_origin.gb")
        before = deepcopy(window._record)
        selected = window._set_coordinate_selection(181, 20)
        assert window._seq_view._selection == (180, 220)
        assert window._plasmid_view.selection == selected
        assert window._sequence_overview._selection == (180, 220)
        assert "40 bp" in window._selection_info_bar._summary.text()
        assert not window._replace_sequence_action.isEnabled()
        assert window._translation_copy_action.isEnabled()
        window._copy_selection(True, True)
        assert QApplication.clipboard().text() == dna_copy_text(selected, reverse=True, with_coordinates=True)
        window._fill_sequence_search_from_selection()
        assert window._sequence_search_bar._input.toPlainText() == selected.sequence_5_to_3
        assert window._record.seq == before.seq and window._record.features == before.features
        assert not window._is_modified()
        output = tmp_path / "copy.sgene"
        assert window._save_to_path(str(output))
        assert window._open_file(str(output))
        assert window._record.features == before.features
        assert window._seq_view._selection == (180, 220)
        assert len(window._sessions) == 1
        assert window._translation_copy_action.isEnabled()
        assert all(action.isEnabled() for action in window._dna_copy_actions)
        window._set_selected_feature(window._record.features[-1])
        assert window._translation_copy_action.isEnabled()
        window._on_new_fish_workspace()
        assert not window._coordinate_selection_action.isEnabled()
        assert not window._translation_copy_action.isEnabled()
    finally:
        window.close()


def test_coordinate_entry_cancel_accept_and_map_drag(qapp, monkeypatch):
    window = MainWindow()
    try:
        window._open_file("tests/fixtures/circular_cross_origin.gb")
        window._set_coordinate_selection(1, 10)
        monkeypatch.setattr(CoordinateSelectionDialog, "exec", lambda self: QDialog.DialogCode.Rejected)
        window._select_by_coordinates()
        assert window._seq_view._selection == (0, 10)
        def accept(self):
            self._start.setValue(195)
            self._end.setValue(6)
            return QDialog.DialogCode.Accepted
        monkeypatch.setattr(CoordinateSelectionDialog, "exec", accept)
        window._select_by_coordinates()
        assert window._seq_view._selection == (194, 206)
        window._plasmid_view.show_region(180, 220)
        window._on_plasmid_region_selected(180, 220)
        assert window._seq_view._selection == (180, 220)
        assert window._selection_info_bar._forward_sequence == "ACGT" * 10
        window._tab_widget.setCurrentIndex(2)
        window._on_copy()
        assert QApplication.clipboard().text() == "ACGT" * 10
        window._on_select_all()
        assert window._seq_view._selection == (0, 200)
    finally:
        window.close()


def test_linear_record_selection_and_edit_refresh_translation(qapp, tmp_path):
    rec = SeqRecord(Seq("ATGAAATAA"), id="linear", name="linear",
                    annotations={"molecule_type": "DNA", "topology": "linear"}, features=[cds(0, 9)])
    input_path = tmp_path / "linear.gb"
    SeqIO.write(rec, input_path, "genbank")
    window = MainWindow()
    try:
        window._open_file(str(input_path))
        with pytest.raises(ValueError, match="线性"):
            window._set_coordinate_selection(8, 2)
        window._set_coordinate_selection(1, 9)
        assert window._replace_sequence_action.isEnabled()
        assert translate_cds(str(window._record.seq), window._record.features[0]).amino_acids == "MK*"
        window._replace_sequence_range(3, 6, "CCC")
        assert window._plasmid_view.selection == window._current_dna_selection()
        assert translate_cds(str(window._record.seq), window._record.features[0]).amino_acids == "MP*"
        window._on_undo()
        assert translate_cds(str(window._record.seq), window._record.features[0]).amino_acids == "MK*"
    finally:
        window._saved_sequence = str(window._record.seq)
        window.close()


def test_cds_track_agrees_with_copy_for_nonstandard_table(qapp):
    view = SequenceViewer()
    feature = cds(0, 9, transl_table=2)
    view.set_sequence("ATATGATAG", [feature])
    assert view._cds[0]["aa"] == translate_cds(view._seq, feature).amino_acids == "MW*"


def test_open_shorter_document_after_selection_near_long_document_end(qapp, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMessageBox
    short = SeqRecord(Seq("ATGAAATAA"), id="short", name="short",
                      annotations={"molecule_type": "DNA", "topology": "linear"})
    path = tmp_path / "short.gb"
    SeqIO.write(short, path, "genbank")
    def no_warning(parent, title, text, *args, **kwargs):
        pytest.fail(f"Unexpected modal warning: {title}: {text}")
    monkeypatch.setattr(QMessageBox, "warning", no_warning)
    window = MainWindow()
    try:
        assert window._open_file("tests/fixtures/circular_cross_origin.gb")
        window._set_coordinate_selection(181, 20)
        assert window._open_file(str(path))
        assert len(window._record.seq) == 9
        assert window._seq_view._selection is None
        assert not any(action.isEnabled() for action in window._dna_copy_actions)
        assert window._selection_info_bar.isHidden()
    finally:
        window.close()


def test_history_snapshot_refresh_limits_order_clear_and_jump(qapp):
    from PySide6.QtCore import QModelIndex
    from PySide6.QtTest import QSignalSpy
    from sproutgene.ui.history_panel import HistoryPanel
    panel = HistoryPanel()
    model = panel._model
    inserted, removed, reset = QSignalSpy(model.rowsInserted), QSignalSpy(model.rowsRemoved), QSignalSpy(model.modelReset)
    jumped = QSignalSpy(panel.history_jumped)
    for number in range(130):
        panel.add_entry(f"entry {number}")
    assert model.rowCount() == len(panel._history) == 100
    assert model.data(model.index(0)).endswith("entry 129")
    assert model.data(model.index(99)).endswith("entry 30")
    assert model.rowCount(model.index(0)) == 0
    assert model.data(QModelIndex()) is None
    assert inserted.count() == 0 and removed.count() == 0 and reset.count() == 130
    panel._on_item_double_clicked(model.index(2))
    assert [jumped.at(i) for i in range(jumped.count())] == [[2]]
    panel.clear()
    assert model.rowCount() == 0 and not panel._history
    assert inserted.count() == 0 and removed.count() == 0 and reset.count() == 131
    panel.clear()
    assert reset.count() == 131


def test_translation_close_logs_through_snapshot_model(qapp, monkeypatch):
    window = MainWindow()
    try:
        window._open_file("tests/fixtures/circular_cross_origin.gb")
        window._set_coordinate_selection(1, 12)
        def close_preview(self):
            return QDialog.DialogCode.Rejected
        monkeypatch.setattr(TranslationCopyDialog, "exec", close_preview)
        for _ in range(12):
            window._show_translation_copy()
        assert window._history_panel._model.data(window._history_panel._model.index(0)).find("查看翻译") >= 0
        assert not window._is_modified()
    finally:
        window.close()
