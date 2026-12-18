"""UI 层修复回归测试（2026-08-07：0-based 坐标、.sgene 打开、错误路径）"""

import os
import tempfile

import pytest
from Bio import SeqIO
from PySide6.QtCore import QPointF, Qt
from PySide6.QtWidgets import QApplication

from sproutgene.core.sgene_format import export_sgene
from sproutgene.ui.main_window import MainWindow


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


class TestMainWindowFixes:
    def test_common_enzymes_zero_based(self, qapp):
        w = MainWindow()
        w._open_file("test_plasmid.gb")
        positions = dict(w._find_common_enzymes(w._record))
        assert positions["EcoRI"] == [220]  # 0-based
        assert 221 not in positions["EcoRI"]

    def test_open_sgene(self, qapp):
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        with tempfile.NamedTemporaryFile(suffix=".sgene", delete=False) as f:
            tmp = f.name
        try:
            export_sgene(rec, tmp)
            w = MainWindow()
            w._open_file(tmp)
            assert w._record is not None
            assert len(w._record.seq) == len(rec.seq)
            assert len(w._record.features) == len(rec.features)
        finally:
            os.unlink(tmp)

    def test_missing_file_raises_file_not_found(self, qapp):
        w = MainWindow()
        with pytest.raises(FileNotFoundError):
            w._load_sequence_record("/nonexistent/plasmid.gb")

    def test_alignment_coordinate_selects_the_active_reference(self, qapp):
        w = MainWindow()
        w._open_file("test_plasmid.gb")

        w._on_alignment_reference_coordinate(100)

        assert w._seq_view._selection == (100, 101)
        assert w._tab_widget.currentIndex() == 1


class TestSequenceViewerTrackLayout:
    def test_base_x_mapping_uses_char_width(self, qapp):
        from sproutgene.ui.sequence_editor import SequenceViewer

        w = SequenceViewer()
        w._seq_length = 400
        w._bases_per_line = 80
        w._char_width = 10.0
        assert w._base_at(QPointF(w._sequence_x() + 35 * 10, 0)) == 35
        assert w._base_at(QPointF(w._sequence_x() + 79 * 10, 0)) == 79

    def test_bases_per_line_fits_viewport(self, qapp):
        from sproutgene.ui.sequence_editor import SequenceViewer

        w = SequenceViewer()
        w.resize(1000, 600)
        bpl = w._compute_bases_per_line()
        assert bpl >= 10
        assert bpl % 10 == 0
        assert bpl * w._char_width <= w.viewport().width()

    def test_set_sequence_builds_track_scene(self, qapp):
        from sproutgene.ui.sequence_editor import SequenceViewer

        w = SequenceViewer()
        w.set_sequence("ATCG" * 100)
        assert w._seq_length == 400
        assert len(w.scene().items()) > 0
        assert w._block_height > 0


class TestViewerStyle:
    def test_palette_and_font_helpers(self, qapp):
        from sproutgene.ui import plasmid_view
        from sproutgene.ui.viewer_style import mono_font, selected_pen, viewer_palette

        assert viewer_palette(True).background != viewer_palette(False).background
        assert viewer_palette(True).selected_pen != viewer_palette(False).selected_pen
        assert selected_pen(True).color() == viewer_palette(True).selected_pen
        assert not hasattr(plasmid_view, "SELECTED_PEN")
        assert mono_font(12).pointSize() == 12


class TestMainWindowM4:
    def test_complement_action_toggles_sequence_view(self, qapp):
        w = MainWindow()
        w._open_file("test_plasmid.gb")
        assert w._seq_view._show_complement is True
        assert w._show_complement_action.isChecked()
        w._show_complement_action.trigger()
        assert w._seq_view._show_complement is False
        w._show_complement_action.trigger()
        assert w._seq_view._show_complement is True

    def test_sequence_line_width_menu_sets_fixed_and_adaptive_modes(self, qapp):
        w = MainWindow()
        w._open_file("test_plasmid.gb")
        w._sequence_line_width_actions[80].trigger()
        assert w._seq_view._bases_per_line == 80
        assert w._seq_view._bases_per_line_override == 80
        w._sequence_line_width_actions[None].trigger()
        assert w._seq_view._bases_per_line_override is None


class TestThemeModes:
    def test_theme_mode_setting_roundtrip_and_legacy_api(self, qapp):
        from sproutgene.utils import settings

        original_mode = settings.get_theme_mode()
        try:
            for mode in settings.THEME_MODES:
                settings.set_theme_mode(mode)
                assert settings.get_theme_mode() == mode
            settings.set_dark_theme(True)
            assert settings.get_theme_mode() == "dark"
            assert settings.get_dark_theme() is True
            settings.set_dark_theme(False)
            assert settings.get_theme_mode() == "light"
            assert settings.get_dark_theme() is False
            with pytest.raises(ValueError, match="主题模式"):
                settings.set_theme_mode("sepia")
        finally:
            settings.set_theme_mode(original_mode)

    def test_system_mode_applies_and_updates_mocked_color_scheme(self, qapp, monkeypatch):
        from sproutgene.utils import settings

        original_mode = settings.get_theme_mode()
        try:
            settings.set_theme_mode("system")
            monkeypatch.setattr(MainWindow, "_system_is_dark", lambda self: True)
            w = MainWindow()
            assert w._theme_actions["system"].isChecked()
            assert w._seq_view._dark is True
            assert w._plasmid_view._dark is True
            w._on_system_color_scheme_changed(Qt.ColorScheme.Light)
            assert settings.get_theme_mode() == "system"
            assert w._seq_view._dark is False
            assert w._plasmid_view._dark is False
        finally:
            settings.set_theme_mode(original_mode)

    def test_explicit_theme_mode_selection_updates_views_and_setting(self, qapp):
        from sproutgene.utils import settings

        original_mode = settings.get_theme_mode()
        try:
            w = MainWindow()
            w._on_theme_mode_selected("light")
            assert settings.get_theme_mode() == "light"
            assert w._seq_view._dark is False
            assert w._theme_actions["light"].isChecked()
            w._on_theme_mode_selected("dark")
            assert settings.get_theme_mode() == "dark"
            assert w._seq_view._dark is True
            assert w._theme_actions["dark"].isChecked()
        finally:
            settings.set_theme_mode(original_mode)

    def test_system_notification_does_not_override_explicit_mode(self, qapp):
        from sproutgene.utils import settings

        original_mode = settings.get_theme_mode()
        try:
            settings.set_theme_mode("light")
            w = MainWindow()
            w._on_system_color_scheme_changed(Qt.ColorScheme.Dark)
            assert settings.get_theme_mode() == "light"
            assert w._seq_view._dark is False
        finally:
            settings.set_theme_mode(original_mode)
