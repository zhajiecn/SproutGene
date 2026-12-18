"""特征删除入口、撤销/重做和视图同步回归。"""

import pytest
from Bio.SeqFeature import CompoundLocation
from PySide6.QtWidgets import QApplication

from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.plasmid_view import PlasmidSelection


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


class TestFeatureDeletion:
    @staticmethod
    def _open_window():
        window = MainWindow()
        window._open_file("tests/fixtures/circular_cross_origin.gb")
        return window

    def test_track_selection_enables_delete_and_undo_restores_original(self, qapp):
        window = self._open_window()
        try:
            feature = window._record.features[0]
            original_count = len(window._record.features)

            window._on_track_feature_clicked(feature)
            assert window._selected_feature is feature
            assert window._delete_feature_action.isEnabled()

            window._delete_selected_feature()
            assert len(window._record.features) == original_count - 1
            assert all(item is not feature for item in window._record.features)
            assert all(item is not feature for item in window._seq_view._features)
            assert window._selected_feature is None
            assert not window._delete_feature_action.isEnabled()
            assert window._is_modified()
            assert window._undo_stack.undo_description == (
                f"删除特征: {window._extract_feature_label(feature) or feature.type}"
            )

            window._on_undo()
            assert any(item is feature for item in window._record.features)
            assert any(item is feature for item in window._seq_view._features)
            assert not window._is_modified()

            window._on_redo()
            assert all(item is not feature for item in window._record.features)
            assert window._is_modified()
        finally:
            window.close()
            window.deleteLater()

    def test_created_cross_origin_feature_can_be_deleted_and_restored(self, qapp):
        window = self._open_window()
        try:
            sequence = str(window._record.seq)
            selection = PlasmidSelection(180, 220, len(sequence), sequence)
            original_count = len(window._record.features)
            feature = window._add_plasmid_selection_feature(
                selection, name="temporary origin marker", type="gene", strand=-1
            )
            assert isinstance(feature.location, CompoundLocation)
            assert len(window._record.features) == original_count + 1

            window._set_selected_feature(feature)
            window._delete_selected_feature()
            assert len(window._record.features) == original_count
            assert all(item is not feature for item in window._seq_view._features)
            assert window._undo_stack.undo_description == (
                f"删除特征: {window._extract_feature_label(feature) or feature.type}"
            )

            window._on_undo()
            restored = window._record.features[-1]
            assert restored is feature
            assert isinstance(restored.location, CompoundLocation)
            assert [(int(part.start), int(part.end)) for part in restored.location.parts] == [
                (180, 200), (0, 20)
            ]

            window._on_undo()
            assert len(window._record.features) == original_count
            assert not window._is_modified()
        finally:
            window.close()
            window.deleteLater()

    def test_delete_action_is_disabled_for_stale_feature(self, qapp):
        window = self._open_window()
        try:
            stale = window._record.features[0]
            window._open_file("test_plasmid.gb")
            window._set_selected_feature(stale)
            assert window._selected_feature is None
            assert not window._delete_feature_action.isEnabled()
        finally:
            window.close()
            window.deleteLater()

    def test_feature_navigation_selects_feature_for_deletion(self, qapp):
        window = self._open_window()
        try:
            window._navigate_feature(1)
            assert window._selected_feature is not None
            assert window._delete_feature_action.isEnabled()
        finally:
            window.close()
            window.deleteLater()

    def test_track_feature_selection_is_independent_from_base_selection(self, qapp):
        window = self._open_window()
        try:
            feature = window._record.features[1]
            window._seq_view.set_selection(10, 20)
            window._on_track_feature_clicked(feature)

            assert window._selected_feature is feature
            assert window._seq_view._selected_feature is feature
            assert window._seq_view._selection is None
            assert window._delete_feature_action.isEnabled()
        finally:
            window.close()
            window.deleteLater()
