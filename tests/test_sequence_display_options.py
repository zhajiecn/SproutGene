"""N12 阶段 2：线性序列的特征轨道、显示控制和酶切过滤。"""

import pytest
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from PySide6.QtGui import QFontMetrics
from PySide6.QtWidgets import QApplication, QGraphicsSimpleTextItem

from sproutgene.ui.sequence_editor import (
    AnnotationBarItem,
    CutSiteBadgeItem,
    CutSiteMarkerItem,
    SequenceDisplayOptions,
    SequenceViewer,
)
from sproutgene.ui.main_window import MainWindow
from sproutgene.utils import settings
from sproutgene.ui.viewer_style import label_font


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _feature(start, end, strand, label, feature_type="CDS"):
    feature = SeqFeature(
        FeatureLocation(start, end, strand=strand), type=feature_type
    )
    feature.qualifiers["label"] = label
    return feature


def _bar_items(view):
    return [item for item in view.scene().items() if isinstance(item, AnnotationBarItem)]


def test_positive_and_negative_features_use_separate_sequence_sides(qapp):
    view = SequenceViewer()
    view.resize(800, 420)
    forward = _feature(20, 100, 1, "forward")
    reverse = _feature(120, 200, -1, "reverse", "promoter")
    view.set_sequence("A" * 300, [forward, reverse])
    view.show()
    qapp.processEvents()

    assert len(view._forward_feature_rows) == 1
    assert len(view._reverse_feature_rows) == 1
    bars = {item._label: item for item in _bar_items(view)}
    # 正链条应在 DNA 前，负链条应在互补链之后，故 y 坐标严格递增。
    assert bars["forward"].sceneBoundingRect().top() < 45
    assert bars["reverse"].sceneBoundingRect().top() > 45
    view.close()


def test_compound_feature_keeps_true_disjoint_segments(qapp):
    view = SequenceViewer()
    compound = SeqFeature(
        CompoundLocation([
            FeatureLocation(180, 200, strand=1),
            FeatureLocation(0, 40, strand=1),
        ]),
        type="misc_feature",
    )
    compound.qualifiers["label"] = "origin-spanning"
    view.set_sequence("A" * 200, [compound])
    assert view._feature_segments(compound) == [(180, 200), (0, 40)]
    assert len(view._forward_feature_rows) == 1


def test_display_options_hide_layers_without_mutating_biological_data(qapp):
    view = SequenceViewer()
    feature = _feature(10, 100, 1, "visible")
    cut_sites = [("EcoRI", [50]), ("BamHI", [100])]
    view.set_sequence("GAATTC" * 80, [feature], cut_sites=cut_sites)
    original_sequence = view._seq
    original_feature = view._features[0]
    original_cut_infos = list(view._cut_site_infos)
    full_height = view._block_height

    view.set_display_options({
        **view.display_options.as_dict(),
        "show_features": False,
        "show_cut_sites": False,
        "show_coordinates": False,
        "show_complement": False,
    })
    assert view._seq == original_sequence
    assert view._features[0] is original_feature
    assert view._cut_site_infos == original_cut_infos
    assert not view._visible_cut_site_infos
    assert not _bar_items(view)
    assert view._block_height < full_height


def test_enzyme_filters_follow_uniqueness_and_selected_panel_names(qapp):
    view = SequenceViewer()
    # EcoRI 2 次、BamHI 1 次，符合「全部 / 唯一 / 已选」的最小可验证样例。
    view.set_sequence(
        "GAATTC" * 100,
        cut_sites=[("EcoRI", [20, 80]), ("BamHI", [140])],
    )
    assert len(view._visible_cut_site_infos) == 3
    view.set_display_options({
        **view.display_options.as_dict(), "enzyme_filter": "unique"
    })
    assert [info.name for info in view._visible_cut_site_infos] == ["BamHI"]
    view.set_display_options({
        **view.display_options.as_dict(), "enzyme_filter": "selected"
    })
    view.set_selected_enzyme_names({"EcoRI"})
    assert [info.name for info in view._visible_cut_site_infos] == ["EcoRI", "EcoRI"]
    view.set_selected_enzyme_names({"BamHI"})
    assert [info.name for info in view._visible_cut_site_infos] == ["BamHI"]


def test_dense_cut_labels_are_assigned_separate_non_overlapping_lanes(qapp):
    view = SequenceViewer()
    view.resize(800, 400)
    view.set_sequence(
        "A" * 300,
        cut_sites=[("EcoRI", [60]), ("BamHI", [61]), ("HindIII", [62])],
    )
    line_start = (60 // view._bases_per_line) * view._bases_per_line
    placements, lane_count = view._cut_label_layout(
        line_start, line_start + view._bases_per_line
    )
    assert lane_count > 1
    # 同一标签层从左到右严格不相交；名称可因此保持完整而不压字。
    spans = []
    for info, center, lane in placements:
        width = QFontMetrics(label_font(9)).horizontalAdvance(info.name) + 4
        spans.append((lane, center - width / 2, center + width / 2))
    for lane in range(lane_count):
        lane_spans = sorted((left, right) for current, left, right in spans
                            if current == lane)
        assert all(right <= next_left for (_, right), (next_left, _)
                   in zip(lane_spans, lane_spans[1:]))


def test_dense_adaptive_view_uses_badges_and_expanded_reserves_ribbon_space(qapp):
    view = SequenceViewer()
    view.resize(800, 400)
    # Keep the cluster on one line regardless of platform font metrics.
    view.set_bases_per_line(100)
    view.set_sequence(
        "A" * 300,
        cut_sites=[
            ("EcoRI", [60]), ("BamHI", [61]), ("HindIII", [62]),
            ("XhoI", [63]), ("SacI", [64]), ("NdeI", [65]),
        ],
    )
    assert len(view._cut_site_marker_items) == 1
    assert any("另有" in item.toolTip() for item in view._cut_site_badge_items)

    adaptive_height = view._block_height
    view.set_display_options({
        **view.display_options.as_dict(), "cut_site_style": "expanded",
    })
    assert len(view._cut_site_marker_items) == 6
    assert view._cut_site_ribbon_lane_count >= 6
    assert view._cut_site_ribbon_extra_height > 0
    assert view._block_height > adaptive_height
    view.close()
def test_hidden_feature_and_enzyme_labels_do_not_leave_text_items(qapp):
    view = SequenceViewer()
    view.resize(800, 400)
    feature = _feature(10, 130, 1, "long-label")
    view.set_sequence("GAATTC" * 80, [feature], cut_sites=[("EcoRI", [50])])
    view.set_display_options({
        **view.display_options.as_dict(),
        "show_feature_labels": False,
        "show_enzyme_labels": False,
    })
    texts = [item.text() for item in view.scene().items()
             if isinstance(item, QGraphicsSimpleTextItem)]
    assert "long-label" not in texts
    assert "EcoRI" not in texts


def test_short_feature_uses_independent_outer_label_layer(qapp):
    view = SequenceViewer()
    view.resize(800, 400)
    short = _feature(20, 22, 1, "short-tag", "misc_feature")
    view.set_sequence("A" * 300, [short])
    assert view._forward_short_label_lane_count == 1
    visible_texts = [item.text() for item in view.scene().items()
                     if isinstance(item, QGraphicsSimpleTextItem)]
    assert "short-tag" in visible_texts

    view.set_display_options({
        **view.display_options.as_dict(),
        "show_short_feature_outer_labels": False,
    })
    assert view._forward_short_label_lane_count == 0
    hidden_texts = [item.text() for item in view.scene().items()
                    if isinstance(item, QGraphicsSimpleTextItem)]
    assert "short-tag" not in hidden_texts
    assert _bar_items(view)


def test_sequence_display_settings_round_trip():
    original = settings.get_sequence_display_options()
    try:
        settings.set_sequence_display_options({
            "show_features": False,
            "show_cut_sites": True,
            "show_coordinates": False,
            "show_feature_labels": True,
            "show_enzyme_labels": False,
            "show_short_feature_outer_labels": True,
            "show_complement": False,
            "enzyme_filter": "unique",
            "cut_site_style": "expanded",
        })
        restored = settings.get_sequence_display_options()
        assert restored["show_features"] is False
        assert restored["show_complement"] is False
        assert restored["enzyme_filter"] == "unique"
        assert restored["cut_site_style"] == "expanded"
    finally:
        settings.set_sequence_display_options(original)


def test_invalid_sequence_filter_falls_back_to_complete_display():
    options = SequenceDisplayOptions.from_mapping({"enzyme_filter": "bad"})
    assert options.enzyme_filter == "all"
    assert SequenceDisplayOptions.from_mapping({"cut_site_style": "bad"}).cut_site_style == "adaptive"


def test_main_window_sequence_display_menu_updates_view_and_filter(qapp):
    original = settings.get_sequence_display_options()
    window = None
    try:
        settings.set_sequence_display_options(SequenceDisplayOptions().as_dict())
        window = MainWindow()
        window._open_file("test_plasmid.gb")
        window._sequence_display_actions["show_features"].trigger()
        assert not window._seq_view.display_options.show_features
        assert not _bar_items(window._seq_view)

        window._sequence_display_actions["show_features"].trigger()
        window._sequence_enzyme_filter_actions["selected"].trigger()
        assert window._seq_view.display_options.enzyme_filter == "selected"
        assert {
            info.name for info in window._seq_view._visible_cut_site_infos
        } == set(window._enzyme_panel.selected_enzyme_names())
        window._sequence_cut_site_style_actions["expanded"].trigger()
        assert window._seq_view.display_options.cut_site_style == "expanded"
    finally:
        if window is not None:
            window.close()
        settings.set_sequence_display_options(original)
