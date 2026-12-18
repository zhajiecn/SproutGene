"""N11 阶段 4：环形选区对象及上下文操作回归。"""

import os

import pytest
from Bio import SeqIO
from Bio.SeqFeature import CompoundLocation
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import QApplication

from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.feature_dialog import CreateFeatureDialog
from sproutgene.ui.plasmid_view import PlasmidSelection, PlasmidView


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


class TestPlasmidSelection:
    def test_cross_origin_sequence_preserves_5_to_3_order(self):
        selection = PlasmidSelection(8, 13, 10, "ABCDEFGHIJ")
        assert selection.length == 5
        assert selection.crosses_origin is True
        assert selection.ranges == ((8, 10), (0, 3))
        assert selection.sequence_5_to_3 == "IJABC"
        assert selection.coordinate_preview == "9–10 + 1–3（跨越原点）"

    def test_linear_selection_has_single_range(self):
        selection = PlasmidSelection(2, 6, 10, "ABCDEFGHIJ")
        assert selection.ranges == ((2, 6),)
        assert selection.sequence_5_to_3 == "CDEF"
        assert selection.crosses_origin is False

    def test_view_exposes_selection_with_real_sequence(self, qapp):
        view = PlasmidView()
        view.set_plasmid(10, [], seq="ABCDEFGHIJ")
        selection = view.show_region(8, 13)
        assert view.selection == selection
        assert selection.sequence_5_to_3 == "IJABC"
        assert view._selection_length == 5

    def test_feature_dialog_exposes_coordinates_and_spec(self, qapp):
        selection = PlasmidSelection(8, 13, 10, "ABCDEFGHIJ")
        dialog = CreateFeatureDialog(selection)
        try:
            assert "9–10 + 1–3" in dialog._preview.text()
            dialog._name_input.setText("origin marker")
            dialog._type_combo.setCurrentText("gene")
            dialog._strand_combo.setCurrentIndex(1)
            assert dialog.feature_spec() == {
                "name": "origin marker", "type": "gene", "strand": -1,
            }
        finally:
            dialog.close()
            dialog.deleteLater()


class TestPlasmidSelectionActions:
    def _open_cross_origin_window(self):
        window = MainWindow()
        window._open_file("tests/fixtures/circular_cross_origin.gb")
        return window

    def test_copy_and_fragment_tab_use_cross_origin_sequence(self, qapp):
        window = self._open_cross_origin_window()
        try:
            sequence = str(window._record.seq)
            selection = PlasmidSelection(180, 220, len(sequence), sequence)
            window._copy_plasmid_selection(selection)
            assert QGuiApplication.clipboard().text() == selection.sequence_5_to_3

            before = window._tab_widget.count()
            window._open_plasmid_selection_fragment(selection)
            assert window._tab_widget.count() == before + 1
            fragment_view = window._tab_widget.currentWidget().findChild(PlasmidView)
            assert fragment_view is None
            viewer = window._tab_widget.currentWidget().findChild(
                type(window._seq_view)
            )
            assert viewer is not None
            assert viewer._seq == selection.sequence_5_to_3
        finally:
            window.close()
            window.deleteLater()

    def test_primer_dialog_receives_selection_sequence(self, qapp, monkeypatch):
        window = self._open_cross_origin_window()
        seen = {}

        class FakePrimerDialog:
            def __init__(self, parent, template_seq, **kwargs):
                seen["parent"] = parent
                seen["template"] = template_seq
                seen["options"] = kwargs

            def setWindowTitle(self, title):
                seen["title"] = title

            def exec(self):
                return 0

            def deleteLater(self):
                seen["disposed"] = True

        monkeypatch.setattr("sproutgene.ui.main_window.PrimerDesignDialog", FakePrimerDialog)
        try:
            sequence = str(window._record.seq)
            selection = PlasmidSelection(180, 220, len(sequence), sequence)
            window._design_primers_for_plasmid_selection(selection)
            assert seen["options"]["allow_backfill"] is False
            assert seen["options"]["source_context"]["source_ranges"] == [[180, 200], [0, 20]]
            assert seen["disposed"]
            assert seen["template"] == selection.sequence_5_to_3
            assert seen["title"] == "图谱选区引物设计"
        finally:
            window.close()
            window.deleteLater()

    def test_create_cross_origin_feature_is_undoable_and_marks_dirty(self, qapp):
        window = self._open_cross_origin_window()
        try:
            sequence = str(window._record.seq)
            selection = PlasmidSelection(180, 220, len(sequence), sequence)
            original_count = len(window._record.features)
            feature = window._add_plasmid_selection_feature(
                selection, name="origin marker", type="misc_feature", strand=-1
            )

            assert len(window._record.features) == original_count + 1
            assert feature is window._record.features[-1]
            assert isinstance(feature.location, CompoundLocation)
            assert [(int(part.start), int(part.end)) for part in feature.location.parts] == [
                (180, 200), (0, 20)
            ]
            assert feature.location.strand == -1
            assert feature.qualifiers["label"] == ["origin marker"]
            assert window._seq_view._features[-1] is feature
            assert window._plasmid_view.selection == selection
            assert window._is_modified() is True

            window._on_undo()
            assert len(window._record.features) == original_count
            assert window._is_modified() is False

            window._on_redo()
            assert len(window._record.features) == original_count + 1
            assert window._record.features[-1].qualifiers["label"] == ["origin marker"]
            assert window._is_modified() is True
        finally:
            window.close()
            window.deleteLater()

    def test_save_after_feature_creation_resets_dirty_state(self, qapp, monkeypatch, tmp_path):
        window = self._open_cross_origin_window()
        output = tmp_path / "cross-origin-feature.gb"
        monkeypatch.setattr(
            "sproutgene.ui.main_window.QFileDialog.getSaveFileName",
            lambda *args, **kwargs: (str(output), "GenBank (*.gb)"),
        )
        try:
            sequence = str(window._record.seq)
            selection = PlasmidSelection(180, 220, len(sequence), sequence)
            window._add_plasmid_selection_feature(
                selection, name="saved marker", type="gene", strand=1
            )
            assert window._is_modified()
            window._on_save_as()
            saved = SeqIO.read(output, "genbank")
            assert saved.features[-1].qualifiers["label"] == ["saved marker"]
            assert window._is_modified() is False
        finally:
            window.close()
            window.deleteLater()
            if output.exists():
                os.unlink(output)
