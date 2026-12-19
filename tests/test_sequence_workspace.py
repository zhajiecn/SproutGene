"""N12 阶段 4：专注阅读、定位快捷操作及自适应工作区回归。"""

import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QInputDialog

from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.sequence_editor import SequenceViewer


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def test_focus_reading_hides_and_restores_dock_panels(qapp):
    window = MainWindow()
    try:
        window.show()
        window._open_file("test_plasmid.gb")
        qapp.processEvents()
        assert window._enzyme_panel.isHidden()
        window._enzyme_panel.toggleViewAction().trigger()
        assert not window._enzyme_panel.isHidden()
        window._set_focus_reading(True)
        assert window._focus_reading is True
        assert window._enzyme_panel.isHidden()
        assert window._history_panel.isHidden()
        assert window._tab_widget.currentIndex() == 1
        window._set_focus_reading(False)
        assert not window._enzyme_panel.isHidden()
        assert window._tab_widget.currentIndex() == 2
        window._restore_default_workspace()
        assert window._focus_reading is False
        assert window._enzyme_panel.isHidden()
        assert window._history_panel.isHidden()
    finally:
        window.close()


def test_feature_navigation_uses_feature_selection_while_base_navigation_uses_range(qapp, monkeypatch):
    window = MainWindow()
    try:
        window._open_file("test_plasmid.gb")
        window._seq_view.set_selection(0, 1)
        window._navigate_feature(1)
        assert window._selected_feature is not None
        assert window._seq_view._selected_feature is window._selected_feature
        assert window._seq_view._selection is None
        first_feature = window._selected_feature
        window._navigate_feature(-1)
        assert window._selected_feature is not None
        assert window._selected_feature is not first_feature
        assert window._seq_view._selection is None
        window._navigate_cut_site(1)
        assert window._seq_view._selection[1] - window._seq_view._selection[0] == 1

        monkeypatch.setattr(QInputDialog, "getInt", staticmethod(
            lambda *args, **kwargs: (101, True)
        ))
        window._jump_to_coordinate()
        assert window._seq_view._selection == (100, 101)
    finally:
        window.close()


def test_narrow_fixed_width_uses_horizontal_scroll_and_keeps_selection(qapp):
    view = SequenceViewer()
    view.resize(320, 280)
    view.set_sequence("ATGC" * 500)
    view.set_bases_per_line(130)
    view.set_selection(110, 145)
    view.zoom_in()
    assert view.horizontalScrollBarPolicy() == Qt.ScrollBarPolicy.ScrollBarAsNeeded
    assert view._selection == (110, 145)
    assert view._sel_items


def test_dark_mode_updates_sequence_navigation_surfaces(qapp):
    window = MainWindow()
    try:
        window._open_file("test_plasmid.gb")
        window._seq_view.set_selection(20, 50)
        window._apply_effective_theme(True)
        assert window._seq_view._dark is True
        assert window._selection_info_bar._dark is True
        assert window._sequence_overview._dark is True
        window._apply_effective_theme(False)
        assert window._selection_info_bar._dark is False
    finally:
        window.close()


def test_sequence_navigation_actions_expose_keyboard_shortcuts(qapp):
    window = MainWindow()
    try:
        assert window._focus_reading_action.shortcut().toString()
        navigation_menu = next(
            action.menu() for action in window.menuBar().actions()
            if action.text().startswith("视图")
        )
        assert navigation_menu is not None
        assert window._sequence_display_menu is not None
    finally:
        window.close()
