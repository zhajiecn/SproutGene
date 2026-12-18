"""G2 type filtering: shared UI, annotation preservation and lifecycle regression."""

from copy import deepcopy

import pytest
from Bio import SeqIO
from Bio.SeqFeature import FeatureLocation, SeqFeature
from PySide6.QtWidgets import QMessageBox

from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.plasmid_view import PlasmidDisplayOptions
from sproutgene.ui.sequence_editor import AnnotationBarItem, SequenceDisplayOptions
from sproutgene.utils import settings


@pytest.fixture
def window(monkeypatch):
    before = (settings.get_hidden_feature_types(), settings.get_sequence_display_options(),
              settings.get_plasmid_display_options())
    settings.set_hidden_feature_types(set())
    settings.set_sequence_display_options(SequenceDisplayOptions().as_dict())
    settings.set_plasmid_display_options(PlasmidDisplayOptions().as_dict())
    monkeypatch.setattr(MainWindow, "_confirm_discard_changes", lambda self: True)
    view = MainWindow()
    assert view._open_file("tests/fixtures/circular_cross_origin.gb")
    yield view
    view.close()
    view.deleteLater()
    settings.set_hidden_feature_types(before[0])
    settings.set_sequence_display_options(before[1])
    settings.set_plasmid_display_options(before[2])


def _assert_visible(window, types):
    expected = {id(f) for f in window._record.features if f.type in types}
    assert {id(f) for f in window._seq_view.visible_features} == expected
    assert {id(f) for f in window._sequence_overview.visible_features} == expected
    assert {id(f) for f in window._plasmid_view._visible_features} == expected
    assert {id(item._feat) for item in window._seq_view.scene().items()
            if isinstance(item, AnnotationBarItem)} == expected
    assert {id(item.feature) for item in window._plasmid_view._arc_items} == expected
    assert window._seq_view.display_stats["feature_visible"] == len(expected)
    assert window._plasmid_view.display_stats["feature_visible"] == len(expected)


def test_shared_menu_toggle_all_none_preserves_annotations(window):
    record = window._record
    signature = window._feature_signature(record.features)
    sequence = str(record.seq)
    assert set(window._feature_type_actions) == {"CDS", "source", "misc_feature", "promoter"}
    assert len(window._feature_type_menus) == 3
    assert len({id(menu) for menu in window._feature_type_menus}) == 3
    for parent in (window._sequence_display_menu, window._plasmid_display_menu):
        menu = next(action.menu() for action in parent.actions()
                    if action.text() == "特征类型显隐")
        assert menu is not window._feature_type_menu
        assert menu.actions() == window._feature_type_menu.actions()
    window._feature_type_actions["CDS"].trigger()
    _assert_visible(window, {"source", "misc_feature", "promoter"})
    assert not window._seq_view._cds
    window._feature_type_none_action.trigger()
    _assert_visible(window, set())
    window._feature_type_actions["CDS"].trigger()
    _assert_visible(window, {"CDS"})
    assert window._seq_view._cds
    window._feature_type_all_action.trigger()
    _assert_visible(window, {"source", "CDS", "misc_feature", "promoter"})
    assert window._record is record and str(record.seq) == sequence
    assert window._feature_signature(record.features) == signature
    assert not window._is_modified()
    assert not window._undo_stack.can_undo


def test_hidden_feature_selection_cleared_but_dna_navigation_kept(window):
    promoter = window._record.features[2]
    window._set_selected_feature(promoter)
    window._seq_view.set_selection(50, 90)
    window._plasmid_view.zoomIn()
    transform = window._plasmid_view.transform()
    selection = window._plasmid_view.selection
    cut_sites = list(window._seq_view._cut_site_infos)
    window._feature_type_actions["promoter"].trigger()
    assert window._selected_feature is None
    assert window._seq_view._selected_feature is None
    assert window._plasmid_view._selected_item is None
    assert not window._edit_feature_action.isEnabled()
    assert not window._copy_feature_action.isEnabled()
    assert not window._delete_feature_action.isEnabled()
    assert window._seq_view._selection == (50, 90)
    assert window._plasmid_view.selection == selection
    assert window._plasmid_view.transform() == transform
    assert window._seq_view._cut_site_infos == cut_sites
    window._set_selected_feature(promoter)
    assert window._selected_feature is None


def test_edit_type_undo_redo_updates_menu_and_filters(window):
    window._feature_type_actions["CDS"].trigger()
    promoter = window._record.features[2]
    assert window._edit_feature(promoter, name="changed", type="CDS", strand=1, start=54, end=99)
    assert window._feature_type_actions["CDS"].text() == "CDS（2）"
    assert "promoter" not in window._feature_type_actions
    assert window._selected_feature is None
    _assert_visible(window, {"source", "misc_feature"})
    window._on_undo()
    assert window._feature_type_actions["CDS"].text() == "CDS（1）"
    assert "promoter" in window._feature_type_actions
    _assert_visible(window, {"source", "misc_feature", "promoter"})
    window._on_redo()
    _assert_visible(window, {"source", "misc_feature"})


def test_save_reopen_keeps_hidden_compound_annotations_and_preference(window, tmp_path):
    signature = window._feature_signature(window._record.features)
    window._feature_type_none_action.trigger()
    target = tmp_path / "all_hidden.sgene"
    assert window._save_to_path(str(target))
    reopened = MainWindow()
    try:
        assert reopened._open_file(str(target))
        assert reopened._feature_signature(reopened._record.features) == signature
        _assert_visible(reopened, set())
        assert all(not a.isChecked() for a in reopened._feature_type_actions.values())
        reopened._feature_type_all_action.trigger()
        _assert_visible(reopened, {"source", "CDS", "misc_feature", "promoter"})
        assert not reopened._is_modified()
    finally:
        reopened.close()
        reopened.deleteLater()


def test_project_switch_rebuilds_counts_new_types_visible_and_old_actions_gone(window, tmp_path):
    window._feature_type_none_action.trigger()
    record = deepcopy(window._record)
    record.features = [SeqFeature(FeatureLocation(20, 45, strand=1), type="enhancer"),
                       record.features[3]]
    target = tmp_path / "new_types.gb"
    SeqIO.write(record, target, "genbank")
    assert window._open_file(str(target))
    assert set(window._feature_type_actions) == {"enhancer", "CDS"}
    assert window._feature_type_actions["enhancer"].isChecked()
    assert not window._feature_type_actions["CDS"].isChecked()
    _assert_visible(window, {"enhancer"})
    assert window._on_new_fish_workspace()
    assert not window._feature_type_menu.isEnabled()
    assert not window._feature_type_actions
    assert window._open_file("tests/fixtures/circular_cross_origin.gb")
    assert window._feature_type_menu.isEnabled()
    _assert_visible(window, set())


def test_failed_open_keeps_current_filter_and_annotations(window, monkeypatch):
    window._feature_type_actions["promoter"].trigger()
    record = window._record
    actions = dict(window._feature_type_actions)
    monkeypatch.setattr(QMessageBox, "warning", lambda *args: None)
    assert not window._open_file("missing_sequence_for_g2.gb")
    assert window._record is record
    assert window._feature_type_actions == actions
    _assert_visible(window, {"source", "CDS", "misc_feature"})


def test_select_all_reenables_layers_and_restore_display_clears_filter(window):
    window._on_sequence_display_option_changed("show_features", False)
    window._on_plasmid_display_option_changed("show_features", False)
    window._feature_type_all_action.trigger()
    _assert_visible(window, {"source", "CDS", "misc_feature", "promoter"})
    window._feature_type_none_action.trigger()
    assert window._plasmid_display_status.isEnabled()
    window._plasmid_display_status.click()
    _assert_visible(window, {"source", "CDS", "misc_feature", "promoter"})
    assert all(a.isChecked() for a in window._feature_type_actions.values())


def test_repeated_filters_do_not_accumulate_ghost_graphics(window):
    for _ in range(16):
        window._feature_type_none_action.trigger()
        _assert_visible(window, set())
        window._feature_type_all_action.trigger()
        _assert_visible(window, {"source", "CDS", "misc_feature", "promoter"})


def test_missing_or_invalid_setting_defaults_to_all_visible(window):
    original = settings.get_hidden_feature_types()
    s = settings._settings()
    try:
        for value in (None, "invalid"):
            if value is None:
                s.remove("feature_visibility/hidden_types")
            else:
                s.setValue("feature_visibility/hidden_types", value)
            assert settings.get_hidden_feature_types() == frozenset()
    finally:
        settings.set_hidden_feature_types(original)


def test_preferences_use_configured_isolated_format(window):
    assert settings._settings().fileName().endswith("SproutGene.ini")
    assert "Library/Preferences" not in settings._settings().fileName()
