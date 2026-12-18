"""A4：主窗口必须把序列、视图、撤销栈和 .sgene 绑定到同一项目版本。"""

import os

import pytest
from PySide6.QtWidgets import QApplication

from sproutgene.core.sgene_format import export_sgene
from sproutgene.ui.main_window import MainWindow


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


def test_sequence_edit_undo_redo_restores_project_version_and_every_view(qapp):
    window = MainWindow()
    try:
        window._open_file("test_plasmid.gb")
        original = str(window._record.seq)
        root_version = window._project_state.current.version_id
        start = original.find("GAATTC")
        assert start >= 0

        assert window._replace_sequence_range(start, start + 6, "GACTTC")
        edited_version = window._project_state.current.version_id
        assert edited_version != root_version
        assert window._project_state.current.sequence == str(window._record.seq)
        assert window._seq_view._seq == window._project_state.current.sequence
        assert window._plasmid_view._last[-1] == window._project_state.current.sequence
        assert window._enzyme_panel._seq == window._project_state.current.sequence

        window._on_undo()
        assert window._project_state.current.version_id == root_version
        assert window._project_state.current.sequence == original
        assert str(window._record.seq) == original
        assert window._seq_view._seq == original

        window._on_redo()
        assert window._project_state.current.version_id == edited_version
        assert str(window._record.seq) == window._project_state.current.sequence
    finally:
        window.close()


def test_sgene_reopen_restores_saved_project_version(qapp, tmp_path):
    window = MainWindow()
    reopened = MainWindow()
    target = tmp_path / "project-state.sgene"
    try:
        window._open_file("test_plasmid.gb")
        original = str(window._record.seq)
        start = original.find("GAATTC")
        assert window._replace_sequence_range(start, start + 6, "GACTTC")
        saved_project = window._project_state
        export_sgene(window._record, target, project=saved_project)

        reopened._open_file(os.fspath(target))
        assert reopened._project_state == saved_project
        assert str(reopened._record.seq) == saved_project.current.sequence
        assert reopened._seq_view._seq == saved_project.current.sequence
        assert reopened._plasmid_view._last[-1] == saved_project.current.sequence
    finally:
        window.close()
        reopened.close()
