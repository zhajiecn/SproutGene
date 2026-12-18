"""G2 enzyme groups, zero-cut filtering, persistence and transaction regression."""
from copy import deepcopy
from dataclasses import replace
import json

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from PySide6.QtTest import QSignalSpy
from PySide6.QtWidgets import QFileDialog, QMessageBox, QInputDialog
import pytest

from sproutgene.core.enzyme_groups import (
    EnzymeGroup, ENZYME_NAMES, FORMAT, decode_groups, encode_groups,
    export_groups, import_groups, matches_filter,
)
from sproutgene.ui.enzyme_panel import EnzymePanel
from sproutgene.ui.enzyme_groups_dialog import EnzymeGroupsDialog
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.sequence_editor import SequenceDisplayOptions
from sproutgene.ui.plasmid_view import PlasmidDisplayOptions
from sproutgene.utils import settings


@pytest.fixture(autouse=True)
def clean_group_preferences():
    s = settings._settings()
    keys = [key for key in s.allKeys() if key.startswith("enzyme_panel/")]
    before = {key: s.value(key) for key in keys}
    s.remove("enzyme_panel")
    yield
    s.remove("enzyme_panel")
    for key, value in before.items():
        s.setValue(key, value)


def _record(circular=False):
    sequence = "TTCTTTTTTTTTTGAA"  # EcoRI crosses the circular origin.
    record = SeqRecord(Seq(sequence), id="groups", name="groups")
    record.annotations = {"molecule_type": "DNA", "topology": "circular" if circular else "linear"}
    return record


def _panel():
    record = _record(True)
    panel = EnzymePanel()
    panel.set_enzyme_data(MainWindow._find_common_enzymes(record, include_noncutters=True),
                          len(record.seq), str(record.seq), circular=True)
    return panel


def _filter(panel, mode):
    panel._filter_combo.setCurrentIndex(panel._filter_combo.findData(mode))


def test_json_and_csv_round_trip_preserve_named_selection_rules(tmp_path):
    groups = (EnzymeGroup('克隆,"甲"', ("EcoRI", "BamHI"), "noncutting", "i"),
              EnzymeGroup("二组", ("BsaI",), "unique"))
    assert decode_groups(encode_groups(groups)) == groups
    for suffix in ("json", "csv"):
        path = tmp_path / f"groups.{suffix}"
        export_groups(path, groups)
        assert import_groups(path) == groups


@pytest.mark.parametrize("change", [
    {"version": 2}, {"version": True}, {"format": "other"},
    {"groups": [{"name": "bad", "enzymes": ["Unknown"], "filter_mode": "all", "query": ""}]},
    {"groups": [{"name": "bad", "enzymes": [], "filter_mode": "all", "query": ""}]},
    {"groups": [{"name": "bad", "enzymes": ["EcoRI", "EcoRI"], "filter_mode": "all", "query": ""}]},
    {"groups": [{"name": "bad", "enzymes": ["EcoRI"], "filter_mode": "invalid", "query": ""}]},
])
def test_invalid_or_future_json_rejected(change):
    data = json.loads(encode_groups([EnzymeGroup("test", ("EcoRI",))]))
    data.update(change)
    with pytest.raises(ValueError):
        decode_groups(json.dumps(data))


def test_bad_csv_conflicting_rules_and_duplicate_members_rejected(tmp_path):
    path = tmp_path / "bad.csv"
    prefix = f"format,version,group,enzyme,filter_mode,query\n{FORMAT},1,g,EcoRI,all,\n"
    path.write_text(prefix + f"{FORMAT},1,g,BamHI,noncutting,\n")
    with pytest.raises(ValueError, match="冲突"):
        import_groups(path)
    path.write_text(prefix + f"{FORMAT},1,g,EcoRI,all,\n")
    with pytest.raises(ValueError, match="重复"):
        import_groups(path)
    path.write_text("group,enzyme\ng,EcoRI\n")
    with pytest.raises(ValueError, match="列名"):
        import_groups(path)
    path.write_text(" " * (1024 * 1024 + 1))
    with pytest.raises(ValueError, match="1 MB"):
        import_groups(path)


def test_noncutters_are_calculated_with_current_topology_and_unknown_excluded():
    linear = dict(MainWindow._find_common_enzymes(_record(), include_noncutters=True))
    circular = dict(MainWindow._find_common_enzymes(_record(True), include_noncutters=True))
    assert set(linear) == set(circular) == set(ENZYME_NAMES)
    assert linear["EcoRI"] == [] and circular["EcoRI"] == [15]
    assert matches_filter("EcoRI", linear["EcoRI"], "noncutting")
    assert not matches_filter("EcoRI", circular["EcoRI"], "noncutting")
    assert not matches_filter("EcoRI", None, "noncutting")
    assert not matches_filter("EcoRI", [], "noncutting", "Bam")


def test_zero_unique_search_filters_do_not_change_digest_selection():
    panel = _panel()
    try:
        selected = panel.selected_enzyme_names()
        fragments = list(panel.available_fragments())
        spy = QSignalSpy(panel.enzyme_selection_changed)
        _filter(panel, "noncutting")
        assert "EcoRI" not in panel.visible_enzyme_names()
        assert len(panel.visible_enzyme_names()) == 22
        assert panel.selected_enzyme_names() == selected
        assert panel.available_fragments() == fragments
        assert "隐藏 1" in panel._list_status.text()
        assert spy.count() == 0  # Filtering never requests another digest or changes selection.
        panel._search_input.setText("Bam")
        assert panel.visible_enzyme_names() == {"BamHI"}
        panel._search_input.clear()
        _filter(panel, "unique")
        assert panel.visible_enzyme_names() == {"EcoRI"}
    finally:
        panel.close()


def test_select_visible_clear_all_and_group_application_each_emit_once():
    panel = _panel()
    try:
        _filter(panel, "noncutting")
        spy = QSignalSpy(panel.enzyme_selection_changed)
        digestion = QSignalSpy(panel.digest_requested)
        panel._toggle_all(True)
        assert spy.count() == digestion.count() == 1
        assert len(panel.selected_enzyme_names()) == 23  # Hidden EcoRI remains selected.
        panel._toggle_all(False)
        assert spy.count() == 2 and not panel.selected_enzyme_names()
        panel._toggle_all(True)
        assert len(panel.selected_enzyme_names()) == 22
        assert not panel.available_fragments()
        assert "DNA 未切开" in panel._fragment_label.text()
        before = spy.count()
        panel.apply_group("Type IIS（常用）")
        assert spy.count() == before + 1
        assert panel.selected_enzyme_names() == {"BsaI", "BbsI", "BsmBI"}
    finally:
        panel.close()


def test_named_group_reopens_with_rules_and_recomputes_for_new_record():
    panel = _panel()
    reopened = None
    try:
        panel._toggle_all(False)
        panel._checkboxes["EcoRI"].setChecked(True)
        _filter(panel, "noncutting")
        panel._search_input.setText("Eco")
        group = panel.save_group("拓扑核对")
        assert group.enzymes == ("EcoRI",)
        reopened = EnzymePanel()
        record = _record()
        reopened.set_enzyme_data(MainWindow._find_common_enzymes(record, include_noncutters=True),
                                 len(record.seq), str(record.seq), circular=False)
        assert reopened._active_group == "拓扑核对"
        assert reopened._filter_mode == "noncutting" and reopened._search_input.text() == "Eco"
        assert reopened.selected_enzyme_names() == {"EcoRI"}
        assert reopened.visible_enzyme_names() == {"EcoRI"}
        assert not reopened.available_fragments()
        record = _record(True)
        reopened.set_enzyme_data(MainWindow._find_common_enzymes(record, include_noncutters=True),
                                 len(record.seq), str(record.seq), circular=True)
        assert reopened.selected_enzyme_names() == {"EcoRI"}
        assert not reopened.visible_enzyme_names()
        assert len(reopened.available_fragments()) == 1
        assert reopened.available_fragments()[0].length == 16
    finally:
        panel.close()
        if reopened:
            reopened.close()


def test_management_rename_delete_import_conflict_is_atomic(tmp_path, monkeypatch):
    panel = _panel()
    dialog = None
    try:
        group = panel.save_group("test")
        dialog = EnzymeGroupsDialog(panel)
        monkeypatch.setattr(QInputDialog, "getText", lambda *a, **kw: ("renamed", True))
        dialog._rename()
        assert panel._active_group == "renamed"
        assert panel._groups == (replace(group, name="renamed"),)
        original = settings.get_enzyme_groups()
        path = tmp_path / "conflict.json"
        export_groups(path, [replace(group, name="renamed")])
        monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a, **kw: (str(path), ""))
        warnings = []
        monkeypatch.setattr(QMessageBox, "warning", lambda *a: warnings.append(a[-1]))
        dialog._import()
        assert warnings and "重复" in warnings[-1]
        assert settings.get_enzyme_groups() == original == panel._groups
        export_groups(path, [replace(group, name="imported")])
        dialog._import()
        assert {g.name for g in panel._groups} == {"renamed", "imported"}
        monkeypatch.setattr(QMessageBox, "question", lambda *a: QMessageBox.StandardButton.Yes)
        selected = panel.selected_enzyme_names()
        dialog._list.setCurrentRow(0)
        dialog._delete()
        assert panel.selected_enzyme_names() == selected and not panel._active_group
        assert {g.name for g in panel._groups} == {"imported"}
    finally:
        if dialog:
            dialog.close()
        panel.close()


def test_duplicate_save_and_bad_import_leave_existing_library_intact(tmp_path):
    panel = _panel()
    try:
        panel.save_group("test")
        original = settings.get_enzyme_groups()
        with pytest.raises(ValueError, match="存在"):
            panel.save_group("test")
        with pytest.raises(ValueError, match="内置"):
            panel.save_group("全部常用酶")
        assert settings.get_enzyme_groups() == panel._groups == original
        panel._toggle_all(False)
        with pytest.raises(ValueError, match="至少"):
            panel.save_group("empty")
        path = tmp_path / "bad.json"
        path.write_text('{"version":999}')
        with pytest.raises(ValueError):
            import_groups(path)
        assert settings.get_enzyme_groups() == original
    finally:
        panel.close()


def test_main_window_views_follow_group_but_list_filter_and_save_do_not_mutate_document(tmp_path, monkeypatch):
    before = settings.get_sequence_display_options(), settings.get_plasmid_display_options()
    settings.set_sequence_display_options(SequenceDisplayOptions(enzyme_filter="selected").as_dict())
    settings.set_plasmid_display_options(PlasmidDisplayOptions(enzyme_filter="selected").as_dict())
    monkeypatch.setattr(MainWindow, "_confirm_discard_changes", lambda self: True)
    window = MainWindow()
    reopened = None
    try:
        assert window._open_file("test_plasmid.gb")
        record = deepcopy(window._record)
        panel = window._enzyme_panel
        panel._toggle_all(False)
        panel._checkboxes["EcoRI"].setChecked(True)
        group = panel.save_group("EcoRI group")
        assert {i.name for i in window._seq_view._visible_cut_site_infos} == {"EcoRI"}
        assert window._plasmid_view.display_stats["cut_site_visible"] == 1
        _filter(panel, "noncutting")
        assert window._plasmid_view.display_stats["cut_site_visible"] == 1
        assert {i.name for i in window._seq_view._visible_cut_site_infos} == {"EcoRI"}
        panel.apply_group(group.name)
        target = tmp_path / "full.sgene"
        assert window._save_to_path(str(target))
        assert not window._is_modified()
        assert str(window._record.seq) == str(record.seq)
        assert window._feature_signature(window._record.features) == window._feature_signature(record.features)
        reopened = MainWindow()
        assert reopened._open_file(str(target))
        assert reopened._enzyme_panel._active_group == group.name
        assert reopened._enzyme_panel.selected_enzyme_names() == {"EcoRI"}
        assert str(reopened._record.seq) == str(record.seq)
        assert reopened._open_file("tests/fixtures/circular_cross_origin.gb")
        assert reopened._enzyme_panel.selected_enzyme_names() == {"EcoRI"}  # Zero site is still a group member.
        assert reopened._plasmid_view.display_stats["cut_site_visible"] == 0
        assert reopened._on_new_fish_workspace()
        assert not reopened._enzyme_panel._enzyme_data
        assert not reopened._enzyme_panel.available_fragments()
    finally:
        if reopened:
            reopened.close()
        window.close()
        settings.set_sequence_display_options(before[0])
        settings.set_plasmid_display_options(before[1])


def test_sequence_edit_and_undo_recompute_zero_cut_filter(tmp_path, monkeypatch):
    monkeypatch.setattr(MainWindow, "_confirm_discard_changes", lambda self: True)
    path = tmp_path / "linear.gb"
    record = _record()
    SeqIO.write(record, path, "genbank")
    window = MainWindow()
    try:
        assert window._open_file(str(path))
        panel = window._enzyme_panel
        _filter(panel, "noncutting")
        panel._search_input.setText("Eco")
        assert panel.visible_enzyme_names() == {"EcoRI"}
        # Existing equal-length edit service recomputes sites.
        assert window._replace_sequence_range(0, 6, "GAATTC")
        assert not panel.visible_enzyme_names()
        window._on_undo()
        assert panel.visible_enzyme_names() == {"EcoRI"}
        window._on_redo()
        assert not panel.visible_enzyme_names()
    finally:
        window.close()


def test_unknown_analysis_and_filter_reveal_does_not_change_selection():
    panel = EnzymePanel()
    try:
        panel.set_enzyme_data([("EcoRI", [2])], 20, "GAATTC" + "A" * 14)
        _filter(panel, "noncutting")
        assert not panel.visible_enzyme_names()  # Other 22 enzymes are unanalysed, not zero.
        panel.reveal_enzyme("EcoRI")
        assert panel.visible_enzyme_names() == {"EcoRI"}
        assert panel.selected_enzyme_names() == {"EcoRI"}
    finally:
        panel.close()


def test_export_failure_preserves_existing_file_and_cleans_temporary(tmp_path, monkeypatch):
    from sproutgene.core import enzyme_groups
    path = tmp_path / "groups.json"
    path.write_text("existing file")
    monkeypatch.setattr(enzyme_groups.os, "replace", lambda *a: (_ for _ in ()).throw(OSError("disk error")))
    with pytest.raises(OSError):
        export_groups(path, [EnzymeGroup("test", ("EcoRI",))])
    assert path.read_text() == "existing file"
    assert list(tmp_path.iterdir()) == [path]


def test_repeated_group_and_filters_refresh_without_accumulating_fragments():
    panel = _panel()
    try:
        panel.save_group("one")
        for _ in range(16):
            panel.apply_group("Type IIS（常用）")
            assert not panel.available_fragments() and panel._fragment_table.rowCount() == 0
            _filter(panel, "noncutting")
            assert "EcoRI" not in panel.visible_enzyme_names()
            panel.apply_group("one")
            assert panel._fragment_table.rowCount() == len(panel.available_fragments()) == 1
            assert len(panel._checkboxes) == 23
            assert panel._enzyme_list_layout.count() == 24
            assert sum(f.length for f in panel.available_fragments()) == 16
    finally:
        panel.close()


def test_group_combo_selection_changes_do_not_remove_model_rows_or_leave_stale_keys():
    panel = _panel()
    try:
        model = panel._group_combo.model()
        removed = QSignalSpy(model.rowsRemoved)
        reset = QSignalSpy(model.modelReset)
        panel._toggle_all(False)
        panel._toggle_all(True)
        _filter(panel, "noncutting")
        panel._search_input.setText("Eco")
        assert removed.count() == 0 and reset.count() == 0  # Selection/rules only update current index.
        panel._search_input.clear()
        group = panel.save_group("model-reset")
        assert reset.count() == 1 and removed.count() == 0
        assert panel._group_combo.currentData() == group.name
        panel.replace_groups([])
        assert reset.count() == 2 and removed.count() == 0
        assert panel._group_combo.findData(group.name) == -1
        assert panel._group_combo.currentData() == "__custom__"
        assert model is panel._group_combo.model()
    finally:
        panel.close()
