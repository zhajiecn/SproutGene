"""HT4 source UI: historical, plain, isolated evidence and document safety."""
from copy import deepcopy
from pathlib import Path
import hashlib
import shutil

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from PySide6.QtWidgets import QDialog, QFileDialog, QMessageBox, QPlainTextEdit

import sproutgene
from sproutgene.core.document_session import DocumentSession
from sproutgene.ui.html_import_source_dialog import (
    HISTORY_NOTICE, HtmlImportSourceDialog, SOURCE_KEY, source_summary,
)
from sproutgene.ui.main_window import MainWindow


FIXTURES = Path(__file__).parent / "fixtures/html_text"


@pytest.fixture
def snapshot():
    xml = '<Notes><Description>&lt;b&gt;中文&lt;/b&gt;</Description></Notes>'
    return {
        "schema_version": 1, "rule_version": "sg-html-text-v1",
        "upstream_reader": {"version": "0.1.23", "maintenance_version": "sg1",
                            "source_sha256": "a" * 64},
        "source_file_sha256": "b" * 64,
        "raw_xml_packets": [{"packet_index": 2, "kind": 6,
                             "sha256": hashlib.sha256(xml.encode("utf-8")).hexdigest(),
                             "raw_xml": xml}],
        "text_fields": [
            {"path": "Notes/Description", "raw_text": '<b>中文 &amp; α</b><script>danger()</script>',
             "core_text": "中文 & α", "converted_text": "中文 & α", "diagnostics": ["omitted:script"]},
            {"path": "Features/Feature[0]/@name", "raw_text": "<ATCG> &amp;lt;b&amp;gt;",
             "core_text": "<ATCG> &lt;b&gt;", "converted_text": "<ATCG> &lt;b&gt;",
             "diagnostics": ["preserved:unknown_tag:atcg"]},
        ],
        "support_boundaries": ["Import-time evidence; later editing does not rewrite source."],
    }


@pytest.fixture
def windows(monkeypatch, tmp_path):
    warnings = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: warnings.append(a[2]))
    opened = []
    def create(window_group=None):
        window = MainWindow(recovery_root=str(tmp_path / f"recovery{len(opened)}"), window_group=window_group)
        opened.append(window)
        return window
    yield create, warnings
    for window in opened:
        window._confirm_discard_changes = lambda: True
        window._recovery_timer.stop()
        window.close()
        window.deleteLater()


def add_record(window, snapshot=None, name="fixture"):
    record = SeqRecord(Seq("ACGTTGACCGATGCTAGCCT"), id=name, name=name,
        annotations={"molecule_type": "DNA", "topology": "linear"})
    if snapshot is not None:
        record.annotations[SOURCE_KEY] = deepcopy(snapshot)
    project = window._new_project_for_record(record)
    session = DocumentSession(record=record, project=project, saved_project=project,
        saved_sequence=str(record.seq), saved_features=window._feature_signature(record.features))
    window._add_document(session)
    return session


def state(window):
    session = window._active_session
    return (session, str(window._record.seq), deepcopy(window._record.annotations),
            window._seq_view._selection, session.dirty, session.project,
            tuple(session.undo_stack._undo_stack), tuple(session.undo_stack._redo_stack),
            tuple(window._sessions))


def test_source_dialog_uses_full_readonly_plain_text_without_mutating_snapshot(snapshot):
    original = deepcopy(snapshot)
    dialog = HtmlImportSourceDialog(None, snapshot, document_name="中文项目", current_modified=True)
    try:
        assert HISTORY_NOTICE in dialog._notice.text() and "未保存编辑" in dialog._notice.text()
        assert dialog._raw_view.toPlainText() == original["text_fields"][0]["raw_text"]
        assert "<script>danger()</script>" in dialog._raw_view.toPlainText()
        assert dialog._converted_view.toPlainText() == "中文 & α"
        assert dialog._diagnostics_view.toPlainText() == "omitted:script"
        assert all(view.isReadOnly() for view in dialog.findChildren(QPlainTextEdit))
        dialog._field_table.setCurrentCell(1, 0)
        assert dialog._raw_view.toPlainText() == original["text_fields"][1]["raw_text"]
        assert dialog._core_view.toPlainText() == original["text_fields"][1]["core_text"]
        assert dialog._diagnostics_view.toPlainText() == "preserved:unknown_tag:atcg"
        assert dialog._xml_view.toPlainText() == original["raw_xml_packets"][0]["raw_xml"]
        assert original["upstream_reader"]["source_sha256"] in dialog._metadata_view.toPlainText()
        assert snapshot == original
        snapshot["text_fields"][1]["raw_text"] = "subsequent change"
        assert dialog._raw_view.toPlainText() == original["text_fields"][1]["raw_text"]
        dialog.reject()
        assert dialog.result() == QDialog.DialogCode.Rejected
    finally:
        dialog.deleteLater()


@pytest.mark.parametrize("kind", ["version", "missing", "diagnostic", "packet"])
def test_invalid_source_is_reported_without_silent_conversion(snapshot, kind):
    if kind == "version": snapshot["schema_version"] = 2
    elif kind == "missing": del snapshot["text_fields"][0]["raw_text"]
    elif kind == "diagnostic": snapshot["text_fields"][0]["diagnostics"] = "broken"
    else: snapshot["raw_xml_packets"][0]["raw_xml"] = None
    original = deepcopy(snapshot)
    with pytest.raises(ValueError):
        HtmlImportSourceDialog(None, snapshot)
    assert snapshot == original
    assert "损坏" in source_summary(snapshot) or "不支持" in source_summary(snapshot)


def test_empty_conversion_source_still_exposes_full_metadata_and_xml(snapshot):
    snapshot["text_fields"] = []
    snapshot["raw_xml_packets"] = []
    dialog = HtmlImportSourceDialog(None, snapshot)
    try:
        assert "没有执行文字转换" in dialog._raw_view.toPlainText()
        assert "没有 Notes" in dialog._xml_view.toPlainText()
        assert "sg-html-text-v1" in dialog._metadata_view.toPlainText()
    finally:
        dialog.deleteLater()


@pytest.mark.parametrize("kind", ["rule", "file_hash", "reader_hash", "xml_hash_format",
                                  "xml_tamper", "xml_hash_tamper", "duplicate_packet",
                                  "duplicate_path", "negative_packet", "unknown_packet",
                                  "empty_path", "xml_unicode"])
def test_inconsistent_source_evidence_is_rejected_without_mutation(snapshot, kind):
    if kind == "rule": snapshot["rule_version"] = "sg-html-text-future"
    elif kind == "file_hash": snapshot["source_file_sha256"] = "g" * 64
    elif kind == "reader_hash": snapshot["upstream_reader"]["source_sha256"] = "a" * 63
    elif kind == "xml_hash_format": snapshot["raw_xml_packets"][0]["sha256"] = "invalid"
    elif kind == "xml_tamper": snapshot["raw_xml_packets"][0]["raw_xml"] += " changed"
    elif kind == "xml_hash_tamper": snapshot["raw_xml_packets"][0]["sha256"] = "0" * 64
    elif kind == "duplicate_packet": snapshot["raw_xml_packets"].append(deepcopy(snapshot["raw_xml_packets"][0]))
    elif kind == "duplicate_path": snapshot["text_fields"].append(deepcopy(snapshot["text_fields"][0]))
    elif kind == "negative_packet": snapshot["raw_xml_packets"][0]["packet_index"] = -1
    elif kind == "unknown_packet": snapshot["raw_xml_packets"][0]["kind"] = 1
    elif kind == "empty_path": snapshot["text_fields"][0]["path"] = " \t"
    else: snapshot["raw_xml_packets"][0]["raw_xml"] = "\ud800"
    original = deepcopy(snapshot)
    with pytest.raises(ValueError):
        HtmlImportSourceDialog(None, snapshot)
    assert snapshot == original
    summary = source_summary(snapshot)
    assert "损坏" in summary or "不支持" in summary
    assert "导入文字来源（历史快照）" not in summary


def test_valid_uppercase_xml_digest_checks_internal_content_only(snapshot, monkeypatch):
    snapshot["raw_xml_packets"][0]["sha256"] = snapshot["raw_xml_packets"][0]["sha256"].upper()
    def forbid_external_open(*args, **kwargs):
        pytest.fail("historical source inspection must not re-open external files")
    monkeypatch.setattr("builtins.open", forbid_external_open)
    dialog = HtmlImportSourceDialog(None, snapshot)
    try:
        assert "XML 包的内部摘要一致性" in dialog._metadata_view.toPlainText()
        assert "未重新读取外部文件验证" in dialog._metadata_view.toPlainText()
        assert "导入时记录" in dialog._metadata_view.toPlainText()
    finally:
        dialog.deleteLater()


def test_xml_derived_path_uses_plain_view_without_auto_rich_tooltip(snapshot):
    path = 'Notes/<b>literal</b>/<img src="https://example.invalid/source">'
    snapshot["text_fields"][0]["path"] = path
    dialog = HtmlImportSourceDialog(None, snapshot)
    try:
        assert dialog._field_table.item(0, 0).text() == path
        assert dialog._field_table.item(0, 0).toolTip() == ""
        assert dialog._path_view.isReadOnly() and dialog._path_view.toPlainText() == path
        assert dialog._notice.textFormat().name == "PlainText"
    finally:
        dialog.deleteLater()


def test_menu_follows_current_document_and_readonly_cancel_keeps_edits(
        windows, snapshot, monkeypatch):
    make, warnings = windows
    window = make()
    assert not window._html_import_source_action.isEnabled()
    a = add_record(window, snapshot, "A")
    assert window._html_import_source_action.isEnabled()
    assert "导入文字来源（历史快照）" in window._info_view.toPlainText()
    assert window._replace_sequence_range(0, 1, "T")
    window._seq_view.set_selection(2, 8)
    before = state(window)
    seen = []
    def inspect_and_cancel(dialog):
        seen.append((dialog.windowTitle(), dialog._snapshot, dialog._notice.text()))
        return QDialog.DialogCode.Rejected
    show = HtmlImportSourceDialog.show
    def check_show(dialog):
        show(dialog)
        assert not dialog.isModal()
        inspect_and_cancel(dialog)
    monkeypatch.setattr(HtmlImportSourceDialog, "show", check_show)
    window._html_import_source_action.trigger()
    assert state(window) == before
    assert "A" in seen[-1][0] and "未保存编辑" in seen[-1][2]
    b = add_record(window, name="B")
    assert not window._html_import_source_action.isEnabled()
    window._activate_document(a)
    assert window._html_import_source_action.isEnabled()
    window._html_import_source_action.trigger()
    assert seen[-1][1] == snapshot
    before_other_window = state(window)
    other = make(window._window_group)
    source_b = deepcopy(snapshot)
    source_b["source_file_sha256"] = "d" * 64
    add_record(other, source_b, "another window")
    other._html_import_source_action.trigger()
    assert seen[-1][1]["source_file_sha256"] == "d" * 64
    assert state(window) == before_other_window and b.record.annotations.get(SOURCE_KEY) is None
    assert not warnings


def test_bad_source_action_warns_and_preserves_document(windows, snapshot):
    make, warnings = windows
    window = make()
    snapshot["schema_version"] = 99
    add_record(window, snapshot)
    before = state(window)
    assert window._html_import_source_action.isEnabled()
    window._html_import_source_action.trigger()
    assert state(window) == before and "不支持" in warnings[-1]


@pytest.mark.parametrize("kind", ["xml", "digest", "rule", "duplicate"])
def test_source_menu_rejects_tampered_evidence_without_changing_current_state(windows, snapshot, kind):
    make, warnings = windows
    window = make()
    if kind == "xml": snapshot["raw_xml_packets"][0]["raw_xml"] += " altered"
    elif kind == "digest": snapshot["raw_xml_packets"][0]["sha256"] = "0" * 64
    elif kind == "rule": snapshot["rule_version"] = '<img src="https://example.invalid/rule">'
    else:
        snapshot["text_fields"][0]["path"] = '<b>duplicate</b>'
        snapshot["text_fields"].append(deepcopy(snapshot["text_fields"][0]))
    add_record(window, snapshot)
    assert window._replace_sequence_range(0, 1, "T")
    window._seq_view.set_selection(2, 8)
    before = state(window)
    window._html_import_source_action.trigger()
    assert state(window) == before
    assert "损坏" in warnings[-1] or "不支持" in warnings[-1]
    assert "<" not in warnings[-1]  # Error dialogs must not receive raw markup.


@pytest.mark.parametrize("suffix", [".dna", ".DNA"])
def test_gui_dna_loading_uses_unified_io_entry(windows, monkeypatch, tmp_path, suffix):
    make, _ = windows
    window = make()
    actual = sproutgene.io.load
    calls = []
    def load(path):
        calls.append(path)
        return actual(path)
    monkeypatch.setattr(sproutgene.io, "load", load)
    source = tmp_path / ("fixture" + suffix)
    shutil.copyfile(FIXTURES / "synthetic_linear_rich.dna", source)
    path = str(source)
    record, project, workspace = window._load_document(path)
    assert calls == [path] and project is None
    assert len(record) == 200 and SOURCE_KEY in record.annotations
    assert record.features[0].qualifiers["note"] == ["'启动子' α & β", "color: #4caf50"]


@pytest.mark.parametrize("filename", ["truncated_header.dna", "truncated_packet.dna", "invalid_xml.dna", "wrong_magic.dna"])
def test_failed_import_preserves_current_session_selection_and_undo(windows, snapshot, filename):
    make, warnings = windows
    window = make()
    add_record(window, snapshot)
    assert window._replace_sequence_range(0, 1, "T")
    window._seq_view.set_selection(2, 8)
    before = state(window)
    assert not window._open_file(str(FIXTURES / filename))
    assert state(window) == before and warnings


def test_open_chooser_cancel_does_not_dirty_or_change_active_state(windows, snapshot, monkeypatch):
    make, _ = windows
    window = make()
    add_record(window, snapshot)
    before = state(window)
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a, **k: ("", ""))
    window._on_open_file()
    assert state(window) == before


def test_actual_save_close_reopen_snapshot_survives_removed_dna_and_edit_undo(windows, tmp_path):
    make, warnings = windows
    window = make()
    source = tmp_path / "input.dna"
    shutil.copyfile(FIXTURES / "synthetic_linear_rich.dna", source)
    assert window._open_file(str(source))
    original_record = deepcopy(window._record)
    snapshot = deepcopy(original_record.annotations[SOURCE_KEY])
    destination = tmp_path / "saved.sgene"
    assert window._save_to_path(str(destination))
    assert window._close_document()
    source.unlink()
    assert window._open_file(str(destination))
    assert window._record.seq == original_record.seq
    assert window._record.features == original_record.features
    assert window._record.annotations[SOURCE_KEY] == snapshot
    assert window._html_import_source_action.isEnabled()
    assert window._replace_sequence_range(0, 1, "T")
    assert window._record.annotations[SOURCE_KEY] == snapshot and window._is_modified()
    window._on_undo()
    assert window._record.annotations[SOURCE_KEY] == snapshot and not window._is_modified()
    window._on_redo()
    assert window._record.annotations[SOURCE_KEY] == snapshot
    assert not warnings
