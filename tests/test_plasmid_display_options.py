"""N11 阶段 2：图谱显示控制与酶切位点过滤回归。"""

import pytest
from Bio.SeqFeature import FeatureLocation, SeqFeature
from PySide6.QtWidgets import QApplication

from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.plasmid_view import PlasmidDisplayOptions, PlasmidView
from sproutgene.utils import settings


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def _feature(start: int, end: int, label: str) -> SeqFeature:
    feature = SeqFeature(FeatureLocation(start, end, strand=1), type="CDS")
    feature.qualifiers["label"] = label
    return feature


def _view_with_layers() -> PlasmidView:
    view = PlasmidView()
    view.set_plasmid(
        1000,
        [_feature(0, 200, "first"), _feature(300, 500, "second")],
        enzymes=[("EcoRI", [100]), ("BamHI", [300, 500]), ("HindIII", [800])],
        name="display-options",
    )
    return view


class TestDisplayLayers:
    def test_feature_and_coordinate_layers_rebuild_without_ghost_items(self, qapp):
        view = _view_with_layers()
        assert len(view._arc_items) == 2
        assert view._coordinate_items

        view.set_display_options(PlasmidDisplayOptions(show_features=False))
        assert not view._arc_items
        assert view.display_stats["feature_visible"] == 0
        assert view.display_stats["feature_total"] == 2

        view.set_display_options(PlasmidDisplayOptions(show_coordinates=False))
        assert not view._coordinate_items

    def test_feature_and_short_label_switches_only_affect_label_layer(self, qapp):
        view = PlasmidView()
        short = _feature(10, 11, "short feature label")
        view.set_plasmid(1000, [short], name="short")
        assert view._label_groups

        view.set_display_options(PlasmidDisplayOptions(
            show_short_feature_outer_labels=False,
        ))
        assert not view._label_groups
        assert view._arc_items
        assert view.display_stats["feature_labels_hidden"] == 1

        view.set_display_options(PlasmidDisplayOptions(
            show_feature_labels=False,
        ))
        assert not view._inline_label_items
        assert not view._label_groups
        assert view.display_stats["feature_labels_hidden"] == 1

    def test_cut_site_and_enzyme_name_layers_can_be_hidden_independently(self, qapp):
        view = _view_with_layers()
        all_cut_items = len(view._enzyme_items)
        assert all_cut_items > 0

        view.set_display_options(PlasmidDisplayOptions(show_enzyme_labels=False))
        assert view._enzyme_items
        assert view.display_stats["enzyme_labels_hidden"] == 4

        view.set_display_options(PlasmidDisplayOptions(show_cut_sites=False))
        assert not view._enzyme_items
        assert view.display_stats["cut_site_visible"] == 0


class TestEnzymeFilters:
    def test_unique_filter_uses_actual_cut_count_per_enzyme(self, qapp):
        view = _view_with_layers()
        view.set_display_options(PlasmidDisplayOptions(enzyme_filter="unique"))

        assert {item._name for item in view._enzyme_items if hasattr(item, "_name")} \
            == {"EcoRI", "HindIII"}
        assert view.display_stats["cut_site_visible"] == 2
        assert view.display_stats["cut_site_total"] == 4

    def test_selected_filter_tracks_enzyme_panel_selection(self, qapp):
        view = _view_with_layers()
        view.set_selected_enzyme_names({"BamHI"})
        view.set_display_options(PlasmidDisplayOptions(enzyme_filter="selected"))

        assert {item._name for item in view._enzyme_items if hasattr(item, "_name")} \
            == {"BamHI"}
        assert view.display_stats["cut_site_visible"] == 2

        view.set_selected_enzyme_names({"EcoRI"})
        assert {item._name for item in view._enzyme_items if hasattr(item, "_name")} \
            == {"EcoRI"}
        assert view.display_stats["cut_site_visible"] == 1


class TestDisplayMenuAndSettings:
    def test_display_preference_round_trip(self, qapp):
        original = settings.get_plasmid_display_options()
        try:
            settings.set_plasmid_display_options({
                "show_features": False,
                "show_cut_sites": True,
                "show_coordinates": False,
                "show_feature_labels": False,
                "show_enzyme_labels": True,
                "show_short_feature_outer_labels": False,
                "enzyme_filter": "unique",
            })
            restored = settings.get_plasmid_display_options()
            assert restored["show_features"] is False
            assert restored["show_coordinates"] is False
            assert restored["enzyme_filter"] == "unique"
        finally:
            settings.set_plasmid_display_options(original)

    def test_main_window_display_menu_updates_view_and_feedback(self, qapp):
        original = settings.get_plasmid_display_options()
        window = None
        try:
            settings.set_plasmid_display_options(PlasmidDisplayOptions().as_dict())
            window = MainWindow()
            window._open_file("test_plasmid.gb")
            window._plasmid_display_actions["show_features"].trigger()

            assert not window._plasmid_view.display_options.show_features
            assert window._plasmid_view.display_stats["feature_visible"] == 0
            assert "已隐藏" in window._plasmid_display_status.text()
            assert window._plasmid_display_status.isEnabled()

            window._plasmid_display_status.click()
            assert window._plasmid_view.display_options.show_features
            assert window._plasmid_view.display_stats["feature_visible"] > 0

            window._plasmid_enzyme_filter_actions["unique"].trigger()
            assert window._plasmid_view.display_options.enzyme_filter == "unique"
        finally:
            if window is not None:
                window.close()
            settings.set_plasmid_display_options(original)

    def test_main_window_navigation_toolbar_updates_view_state(self, qapp):
        window = MainWindow()
        try:
            window._open_file("test_plasmid.gb")
            window._plasmid_pan_button.click()
            assert window._plasmid_view.navigation_mode == "pan"
            assert window._plasmid_pan_button.isChecked()
            assert not window._plasmid_select_button.isChecked()

            window._plasmid_zoom_in_button.click()
            assert window._plasmid_view._zoom_factor == pytest.approx(1.2)
            window._plasmid_fit_button.click()
            assert window._plasmid_view._zoom_factor == 1.0
            assert "缩放 100%" in window._plasmid_navigation_status.text()
        finally:
            window.close()
