"""G2 首批：特征编辑和复制的撤销、复合位置及保存往返。"""

from Bio.SeqFeature import CompoundLocation
from sproutgene.ui.main_window import MainWindow


def _window():
    window = MainWindow()
    assert window._open_file("tests/fixtures/circular_cross_origin.gb")
    return window


def test_edit_feature_round_trip_and_undo(tmp_path):
    window = _window()
    try:
        original = window._record.features[2]
        original_qualifiers = dict(original.qualifiers)
        window._set_selected_feature(original)
        assert window._edit_feature_action.isEnabled()

        assert window._edit_feature(
            original, name="rewritten promoter", type="promoter",
            strand=-1, start=54, end=101,
        )
        edited = window._selected_feature
        assert edited is not original
        assert (int(edited.location.start), int(edited.location.end), edited.location.strand) == (54, 101, -1)
        assert edited.qualifiers["label"] == ["rewritten promoter"]
        assert any(item is edited for item in window._seq_view._features)
        assert window._is_modified()

        saved = tmp_path / "feature_edit.sgene"
        assert window._save_to_path(str(saved))
        assert not window._is_modified()
        reopened = MainWindow()
        try:
            assert reopened._open_file(str(saved))
            loaded = reopened._record.features[2]
            assert loaded.qualifiers["label"] == ["rewritten promoter"]
            assert (int(loaded.location.start), int(loaded.location.end), loaded.location.strand) == (54, 101, -1)
        finally:
            reopened.close()
            reopened.deleteLater()

        window._on_undo()
        assert window._selected_feature is original
        assert original.qualifiers == original_qualifiers
        window._on_redo()
        assert window._selected_feature is edited
    finally:
        window.close()
        window.deleteLater()


def test_copy_compound_feature_is_independent_and_undoable(tmp_path):
    window = _window()
    try:
        original = window._record.features[1]
        assert isinstance(original.location, CompoundLocation)
        window._set_selected_feature(original)
        count = len(window._record.features)
        copied = window._copy_feature(original)
        assert copied is not original
        assert copied.location is not original.location
        assert copied.location == original.location
        assert copied.qualifiers["label"] == ["origin_spanning_feature copy"]
        assert len(window._record.features) == count + 1
        assert any(item is copied for item in window._seq_view._features)
        assert window._is_modified()

        saved = tmp_path / "feature_copy.sgene"
        assert window._save_to_path(str(saved))
        reopened = MainWindow()
        try:
            assert reopened._open_file(str(saved))
            assert len(reopened._record.features) == count + 1
            assert isinstance(reopened._record.features[2].location, CompoundLocation)
        finally:
            reopened.close()
            reopened.deleteLater()

        window._on_undo()
        assert len(window._record.features) == count
        assert window._selected_feature is original
        window._on_redo()
        assert len(window._record.features) == count + 1
        assert window._selected_feature is copied
    finally:
        window.close()
        window.deleteLater()


def test_stale_feature_cannot_be_edited_or_copied():
    window = _window()
    try:
        stale = window._record.features[1]
        assert window._open_file("test_plasmid.gb")
        assert window._copy_feature(stale) is None
        assert not window._edit_feature(
            stale, name="bad", type="gene", strand=1, start=0, end=2
        )
    finally:
        window.close()
        window.deleteLater()
