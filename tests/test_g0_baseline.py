"""G0：数据安全、批量转换及环状酶切搜索回归。"""

import os

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from PySide6.QtWidgets import QApplication, QMessageBox

from sproutgene.ui.main_window import MainWindow


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def _loaded_window():
    window = MainWindow()
    assert window._open_file("test_plasmid.gb")
    return window


def _make_dirty(window):
    original = str(window._record.seq)
    replacement = "CCC" if original[:3] != "CCC" else "AAA"
    assert window._replace_sequence_range(0, 3, replacement)
    assert window._is_modified()


def test_open_preserves_old_session_and_invalid_input_preserves_active_document(qapp, monkeypatch, tmp_path):
    window = _loaded_window()
    try:
        _make_dirty(window)
        current = window._current_file
        edited = str(window._record.seq)
        monkeypatch.setattr(
            "sproutgene.ui.main_window.QMessageBox.question",
            lambda *args, **kwargs: QMessageBox.StandardButton.Cancel,
        )
        original_session = window._active_session
        assert window._open_file("tests/fixtures/circular_cross_origin.gb")
        assert len(window._sessions) == 2 and original_session.dirty
        window._activate_document(original_session)
        assert window._current_file == current
        assert str(window._record.seq) == edited
        assert window._undo_action.isEnabled()

        warnings = []
        monkeypatch.setattr(
            "sproutgene.ui.main_window.QMessageBox.warning",
            lambda *args: warnings.append(args),
        )
        assert not window._open_file(os.fspath(tmp_path / "missing.gb"))
        assert warnings
        assert window._current_file == current
        assert str(window._record.seq) == edited
    finally:
        window.close()


def test_save_as_changes_target_and_subsequent_save(qapp, monkeypatch, tmp_path):
    window = _loaded_window()
    try:
        _make_dirty(window)
        target = tmp_path / "project.sgene"
        monkeypatch.setattr(
            "sproutgene.ui.main_window.QFileDialog.getSaveFileName",
            lambda *args, **kwargs: (os.fspath(target), "SproutGene项目 (*.sgene)"),
        )
        assert window._on_save_as()
        assert window._current_file == os.fspath(target)
        assert target.name in window.windowTitle()
        assert os.fspath(target) in window._info_view.toPlainText()
        assert not window._is_modified()
        _make_dirty(window)
        assert window._on_save()
        assert not window._is_modified()
        reopened = MainWindow()
        try:
            assert reopened._open_file(os.fspath(target))
            assert str(reopened._record.seq) == str(window._record.seq)
        finally:
            reopened.close()
    finally:
        window.close()


def test_fasta_export_and_failed_save_leave_dirty(qapp, monkeypatch, tmp_path):
    window = _loaded_window()
    try:
        _make_dirty(window)
        original_path = window._current_file
        output = tmp_path / "sequence.fasta"
        monkeypatch.setattr(
            "sproutgene.ui.main_window.QFileDialog.getSaveFileName",
            lambda *args, **kwargs: (os.fspath(output), "FASTA序列导出 (*.fasta)"),
        )
        assert not window._on_save_as()
        assert output.exists()
        assert window._current_file == original_path
        assert window._is_modified()

        warnings = []
        monkeypatch.setattr(
            "sproutgene.ui.main_window.QMessageBox.warning",
            lambda *args: warnings.append(args),
        )
        monkeypatch.setattr(
            "sproutgene.ui.main_window.sproutgene.save",
            lambda *args, **kwargs: (_ for _ in ()).throw(OSError("disk full")),
        )
        assert not window._on_save()
        assert warnings
        assert window._current_file == original_path
        assert window._is_modified()
    finally:
        window.close()


def test_close_cancel_and_failed_save_keep_visible_window(qapp, monkeypatch):
    window = _loaded_window()
    try:
        window.show()
        qapp.processEvents()
        _make_dirty(window)
        monkeypatch.setattr(
            "sproutgene.ui.main_window.QMessageBox.question",
            lambda *args, **kwargs: QMessageBox.StandardButton.Cancel,
        )
        assert not window.close()
        assert window.isVisible()
        monkeypatch.setattr(
            "sproutgene.ui.main_window.QMessageBox.question",
            lambda *args, **kwargs: QMessageBox.StandardButton.Save,
        )
        monkeypatch.setattr(window, "_on_save", lambda: False)
        assert not window.close()
        assert window.isVisible()
    finally:
        window.hide()
        window.close()


def test_circular_origin_site_respects_topology():
    # EcoRI 识别序列 GAATTC 横跨末端/开端，仅环状分子可识别。
    record = SeqRecord(Seq("TTC" + "A" * 10 + "GAA"), id="origin")
    record.annotations["topology"] = "linear"
    assert "EcoRI" not in dict(MainWindow._find_common_enzymes(record))
    record.annotations["topology"] = "circular"
    assert dict(MainWindow._find_common_enzymes(record))["EcoRI"] == [15]


def test_batch_conversion_handles_collision_failure_and_skip(
    qapp, monkeypatch, tmp_path,
):
    first_dir = tmp_path / "first"
    second_dir = tmp_path / "second"
    output_dir = tmp_path / "out"
    for directory in (first_dir, second_dir, output_dir):
        directory.mkdir()
    first = first_dir / "same.gb"
    second = second_dir / "same.gb"
    invalid = first_dir / "bad.gb"
    first.write_text("source one")
    second.write_text("source two")
    invalid.write_text("bad")
    existing = output_dir / "same.gb"
    existing.write_text("old")
    files = [os.fspath(first), os.fspath(second), os.fspath(invalid)]
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QFileDialog.getOpenFileNames",
        lambda *args, **kwargs: (files, ""),
    )
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QFileDialog.getExistingDirectory",
        lambda *args, **kwargs: os.fspath(output_dir),
    )
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QInputDialog.getItem",
        lambda *args, **kwargs: ("genbank", True),
    )
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QMessageBox.question",
        lambda *args, **kwargs: QMessageBox.StandardButton.No,
    )
    reports = []
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QMessageBox.information",
        lambda *args: reports.append(args),
    )
    monkeypatch.setattr(
        "sproutgene.ui.main_window.sproutgene.load",
        lambda path: (_ for _ in ()).throw(ValueError("bad record")),
    )
    window = MainWindow()
    try:
        window._on_batch_convert()
        assert existing.read_text() == "old"
        assert reports and "成功转换 0/3" in reports[-1][2]
        assert "输出文件名与另一输入冲突" in reports[-1][2]
        assert "bad record" in reports[-1][2]
    finally:
        window.close()


def test_batch_conversion_fasta_warning_and_cancel_preserve_outputs(
    qapp, monkeypatch, tmp_path,
):
    source = tmp_path / "source.gb"
    source.write_text("placeholder")
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    existing = output_dir / "source.fasta"
    existing.write_text("existing")
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QFileDialog.getOpenFileNames",
        lambda *args, **kwargs: ([os.fspath(source)], ""),
    )
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QFileDialog.getExistingDirectory",
        lambda *args, **kwargs: os.fspath(output_dir),
    )
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QInputDialog.getItem",
        lambda *args, **kwargs: ("fasta", True),
    )
    prompts = []

    def cancel(*args, **kwargs):
        prompts.append(args[1])
        return QMessageBox.StandardButton.Cancel

    monkeypatch.setattr(
        "sproutgene.ui.main_window.QMessageBox.question", cancel,
    )
    window = MainWindow()
    try:
        window._on_batch_convert()
        assert prompts == ["FASTA仅导出序列"]
        assert existing.read_text() == "existing"

        def accept_fasta_cancel_overwrite(*args, **kwargs):
            prompts.append(args[1])
            return (QMessageBox.StandardButton.Yes
                    if args[1] == "FASTA仅导出序列"
                    else QMessageBox.StandardButton.Cancel)

        monkeypatch.setattr(
            "sproutgene.ui.main_window.QMessageBox.question",
            accept_fasta_cancel_overwrite,
        )
        window._on_batch_convert()
        assert prompts[-2:] == ["FASTA仅导出序列", "输出文件已存在"]
        assert existing.read_text() == "existing"
    finally:
        window.close()


def test_batch_conversion_same_input_output_never_overwrites(
    qapp, monkeypatch, tmp_path,
):
    source = tmp_path / "same.gb"
    source.write_text("original")
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QFileDialog.getOpenFileNames",
        lambda *args, **kwargs: ([os.fspath(source)], ""),
    )
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QFileDialog.getExistingDirectory",
        lambda *args, **kwargs: os.fspath(tmp_path),
    )
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QInputDialog.getItem",
        lambda *args, **kwargs: ("genbank", True),
    )
    reports = []
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QMessageBox.information",
        lambda *args: reports.append(args[2]),
    )
    window = MainWindow()
    try:
        window._on_batch_convert()
        assert source.read_text() == "original"
        assert "输入与输出是同一文件" in reports[-1]
    finally:
        window.close()


def test_batch_conversion_keeps_valid_output_on_partial_failure(
    qapp, monkeypatch, tmp_path,
):
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    invalid = tmp_path / "invalid.gb"
    invalid.write_text("not a genbank file")
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QFileDialog.getOpenFileNames",
        lambda *args, **kwargs: (["test_plasmid.gb", os.fspath(invalid)], ""),
    )
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QFileDialog.getExistingDirectory",
        lambda *args, **kwargs: os.fspath(output_dir),
    )
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QInputDialog.getItem",
        lambda *args, **kwargs: ("genbank", True),
    )
    reports = []
    monkeypatch.setattr(
        "sproutgene.ui.main_window.QMessageBox.information",
        lambda *args: reports.append(args[2]),
    )
    window = MainWindow()
    try:
        window._on_batch_convert()
        assert "成功转换 1/2" in reports[-1]
        assert "invalid.gb" in reports[-1]
        converted = SeqIO.read(output_dir / "test_plasmid.gb", "genbank")
        original = SeqIO.read("test_plasmid.gb", "genbank")
        assert converted.seq == original.seq
        assert len(converted.features) == len(original.features)
    finally:
        window.close()
