"""N10 等长度序列编辑、刷新、撤销和保存回归测试。"""

import os

import pytest
from Bio import SeqIO
from PySide6.QtWidgets import QApplication

from sproutgene.core.sequence_editing import normalize_dna, replace_sequence_segment
from sproutgene.ui.main_window import MainWindow


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


class TestSequenceEditingCore:
    def test_normalize_dna_and_equal_length_replacement(self):
        assert normalize_dna(" atc\n g ") == "ATCG"
        assert replace_sequence_segment("AAAACCCC", 2, 6, " tgca ") == "AATGCACC"

    @pytest.mark.parametrize(
        "replacement, message",
        [("", "不能为空"), ("AUG", "非 DNA"), ("AT", "等长度")],
    )
    def test_replacement_validation(self, replacement, message):
        with pytest.raises(ValueError, match=message):
            replace_sequence_segment("AAAACCCC", 2, 6, replacement)

    def test_invalid_interval_is_rejected(self):
        with pytest.raises(ValueError, match="编辑区间"):
            replace_sequence_segment("AAAACCCC", 4, 4, "A")


class TestMainWindowSequenceEditing:
    def _open_window(self):
        window = MainWindow()
        window._open_file("test_plasmid.gb")
        return window

    def test_replace_refreshes_record_views_and_undo_redo(self, qapp):
        window = self._open_window()
        original = str(window._record.seq)
        start = original.find("GAATTC")
        assert start >= 0, "test plasmid 应含 EcoRI 位点"
        end = start + 6

        assert window._replace_sequence_range(start, end, "GACTTC") is True
        edited = str(window._record.seq)
        assert edited[start:end] == "GACTTC"
        assert window._seq_view._seq == edited
        assert window._plasmid_view._last[-1] == edited
        assert window._enzyme_panel._seq == edited
        assert "EcoRI" not in dict(window._find_common_enzymes(window._record))
        assert window._is_modified() is True
        assert window.windowTitle().endswith(" *")
        assert window._undo_action.isEnabled()

        window._on_undo()
        assert str(window._record.seq) == original
        assert window._seq_view._seq == original
        assert window._is_modified() is False
        assert not window.windowTitle().endswith(" *")
        assert window._redo_action.isEnabled()

        window._on_redo()
        assert str(window._record.seq) == edited
        assert window._is_modified() is True

    def test_noop_replacement_does_not_create_undo_entry(self, qapp):
        window = self._open_window()
        original = str(window._record.seq)
        assert window._replace_sequence_range(0, 3, original[:3]) is False
        assert not window._undo_action.isEnabled()
        assert not window._is_modified()

    def test_selection_enables_edit_action_and_reopening_same_path_preserves_it(self, qapp):
        window = self._open_window()
        assert not window._replace_sequence_action.isEnabled()
        window._seq_view.set_selection(0, 3)
        assert window._replace_sequence_action.isEnabled()
        window._open_file("test_plasmid.gb")
        assert window._replace_sequence_action.isEnabled()
        assert len(window._sessions) == 1

    def test_save_as_writes_edited_sequence_and_clears_dirty_marker(
        self, qapp, monkeypatch, tmp_path
    ):
        window = self._open_window()
        original = str(window._record.seq)
        window._replace_sequence_range(0, 3, "CCC" if original[:3] != "CCC" else "AAA")
        output = tmp_path / "edited.gb"
        monkeypatch.setattr(
            "sproutgene.ui.main_window.QFileDialog.getSaveFileName",
            lambda *args, **kwargs: (str(output), "GenBank (*.gb)"),
        )

        window._on_save_as()
        try:
            saved = SeqIO.read(output, "genbank")
            assert str(saved.seq) == str(window._record.seq)
            assert window._is_modified() is False
            assert not window.windowTitle().endswith(" *")
        finally:
            if output.exists():
                os.unlink(output)
