"""阶段 2：限制酶细带、旗标和主窗口联动回归。"""

import pytest
from Bio.Restriction import RestrictionBatch
from Bio.Seq import Seq
from PySide6.QtCore import QEvent, QPointF, Qt
from PySide6.QtGui import QMouseEvent
from PySide6.QtWidgets import QApplication, QGraphicsRectItem, QGraphicsSimpleTextItem

from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.sequence_editor import (
    CUT_SITE_CLUSTER_DATA_KEY,
    CUT_SITE_ITEM_DATA_KEY,
    CUT_SITE_OVERFLOW_DATA_KEY,
    CutSiteBadgeItem,
    CutSiteMarkerItem,
    CutSiteRibbonItem,
    SequenceViewer,
)


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def _real_cut_site_viewer():
    sequence = "A" * 20 + "GAGCTCGAG" + "A" * 80
    found = RestrictionBatch(["SacI", "XhoI"]).search(Seq(sequence))
    cut_sites = [
        (str(enzyme), [int(position) for position in positions])
        for enzyme, positions in found.items() if positions
    ]
    view = SequenceViewer()
    view.resize(900, 300)
    view.set_bases_per_line(100)
    view.set_sequence(sequence, cut_sites=cut_sites)
    return view


def _single_cut_site_viewer():
    sequence = "A" * 20 + "GAATTC" + "A" * 80
    found = RestrictionBatch(["EcoRI"]).search(Seq(sequence))
    cut_sites = [
        (str(enzyme), [int(position) for position in positions])
        for enzyme, positions in found.items() if positions
    ]
    view = SequenceViewer()
    view.resize(900, 300)
    view.set_bases_per_line(100)
    view.set_sequence(sequence, cut_sites=cut_sites)
    return view


def test_cut_sites_use_ribbons_and_markers_instead_of_dashed_rectangles(qapp):
    view = _real_cut_site_viewer()
    try:
        ribbons = [item for item in view.scene().items() if isinstance(item, CutSiteRibbonItem)]
        markers = [item for item in view.scene().items() if isinstance(item, CutSiteMarkerItem)]
        badges = [item for item in view.scene().items() if isinstance(item, CutSiteBadgeItem)]
        dashed_rectangles = [
            item for item in view.scene().items()
            if isinstance(item, QGraphicsRectItem)
            and item.pen().style() == Qt.PenStyle.DashLine
        ]
        dna_text = next(
            item for item in view.scene().items()
            if isinstance(item, QGraphicsSimpleTextItem) and item.text() == view._seq[:100]
        )

        assert len(ribbons) == 2
        assert len(markers) == 1
        assert len(badges) == 1
        assert not dashed_rectangles
        assert all(item.zValue() < dna_text.zValue() for item in ribbons)
        assert all(item.zValue() > dna_text.zValue() for item in markers)
    finally:
        view.close()


def test_current_cut_site_updates_ribbon_marker_and_tooltip(qapp):
    view = _real_cut_site_viewer()
    try:
        info = next(item for item in view._visible_cut_site_infos if item.name == "SacI")
        view.set_current_cut_site(info)

        active_markers = [
            marker for marker in view._cut_site_marker_items if info in marker.members
        ]
        active_ribbons = [
            ribbon for ribbon in view._cut_site_ribbon_items if ribbon._info == info
        ]
        tooltip = view._cut_site_tooltip((info,))
        assert view.current_cut_site == info
        assert active_markers[0].pen().color() == view._palette.cut_site_active
        assert active_ribbons[0].pen().color() == view._palette.cut_site_active
        assert "SacI" in tooltip
        assert "识别序列：GAGCTC" in tooltip
        assert "正链切点" in tooltip and "反链切点" in tooltip
    finally:
        view.close()


def test_marker_hit_area_activates_cut_site_without_starting_selection_drag(qapp):
    view = _single_cut_site_viewer()
    try:
        view.show()
        qapp.processEvents()
        activated = []
        view.cut_site_activated.connect(activated.append)
        hit = view._cut_site_hit_items[0]
        expected_info = hit.data(CUT_SITE_ITEM_DATA_KEY)
        scene_point = hit.mapToScene(hit.rect().center())
        viewport_point = view.mapFromScene(scene_point)
        event = QMouseEvent(
            QEvent.Type.MouseButtonPress,
            QPointF(viewport_point), QPointF(viewport_point),
            Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton,
            Qt.KeyboardModifier.NoModifier,
        )
        view.mousePressEvent(event)

        assert activated == [expected_info]
        assert view.current_cut_site == activated[0]
        assert view._drag_start is None
    finally:
        view.close()


def test_dark_theme_rebuilds_cut_site_items_with_theme_contrast(qapp):
    view = _real_cut_site_viewer()
    try:
        view.set_color_scheme(True)
        marker = view._cut_site_marker_items[0]
        ribbon = view._cut_site_ribbon_items[0]
        assert marker.pen().color() == view._palette.cut_site_marker
        assert ribbon.pen().color() == view._palette.cut_site_ribbon_border
        assert marker.pen().color() != view._palette.index
    finally:
        view.close()


def test_enzyme_label_uses_same_click_contract_as_marker(qapp):
    view = _real_cut_site_viewer()
    try:
        labels = [
            item for item in view.scene().items()
            if isinstance(item, QGraphicsSimpleTextItem)
            and item.data(CUT_SITE_ITEM_DATA_KEY) is not None
        ]
        assert {item.data(CUT_SITE_ITEM_DATA_KEY).name for item in labels} == {"SacI", "XhoI"}
        assert all("识别序列" in item.toolTip() for item in labels)
    finally:
        view.close()


def test_aggregate_badge_opens_individual_member_actions(qapp):
    view = _real_cut_site_viewer()
    try:
        marker = view._cut_site_marker_items[0]
        cluster = marker._cluster
        assert cluster.is_aggregate
        badge = next(item for item in view._cut_site_badge_items
                     if item.data(CUT_SITE_CLUSTER_DATA_KEY) is cluster)
        assert badge.toolTip() == view._cut_site_tooltip(cluster.members)
        badge_center = view.mapFromScene(badge.sceneBoundingRect().center())
        assert view._cut_site_target_at(badge_center) is cluster

        menu = view._build_cut_site_cluster_menu(cluster)
        member_actions = [
            action for action in menu.actions()
            if action.isEnabled() and action.text()
        ]
        assert {action.text().split("（", 1)[0] for action in member_actions} == {
            "SacI", "XhoI"
        }
        saci_action = next(action for action in member_actions if action.text().startswith("SacI"))
        saci_action.trigger()
        assert view.current_cut_site.name == "SacI"
    finally:
        view.close()


def test_overflow_badge_exposes_hidden_enzymes(qapp):
    view = SequenceViewer()
    try:
        view.resize(800, 400)
        view.set_sequence(
            "A" * 300,
            cut_sites=[
                ("EcoRI", [60]), ("BamHI", [61]), ("HindIII", [62]),
                ("XhoI", [63]), ("SacI", [64]), ("NdeI", [65]),
            ],
        )
        badge = next(
            item for item in view._cut_site_badge_items
            if item.data(CUT_SITE_OVERFLOW_DATA_KEY)
        )
        members = badge.data(CUT_SITE_OVERFLOW_DATA_KEY)
        assert all(member.name in badge.toolTip() for member in members)
        point = view.mapFromScene(badge.sceneBoundingRect().center())
        assert view._cut_site_target_at(point) == members
        menu = view._build_cut_site_members_menu(members, "收起的酶名")
        assert len([action for action in menu.actions()
                    if action.isEnabled() and action.text()]) == len(members)
    finally:
        view.close()


def test_cut_site_styles_switch_between_adaptive_expanded_and_cut_only(qapp):
    view = _real_cut_site_viewer()
    try:
        assert len(view._cut_site_marker_items) == 1
        assert len(view._cut_site_ribbon_items) == 2

        view.set_display_options({
            **view.display_options.as_dict(), "cut_site_style": "expanded",
        })
        assert len(view._cut_site_marker_items) == 2
        assert len(view._cut_site_ribbon_items) == 2
        assert not any(
            item.data(CUT_SITE_CLUSTER_DATA_KEY) is not None
            for item in view._cut_site_badge_items
        )

        view.set_display_options({
            **view.display_options.as_dict(), "cut_site_style": "cut_only",
        })
        assert len(view._cut_site_marker_items) == 1
        assert not view._cut_site_ribbon_items
    finally:
        view.close()


def test_main_window_click_flow_selects_cut_point_and_reveals_enzyme(qapp):
    window = MainWindow()
    try:
        window._open_file("test_plasmid.gb")
        info = window._seq_view._visible_cut_site_infos[0]
        window._seq_view.activate_cut_site(info)

        position = int(info.fcut) % len(window._record.seq)
        assert window._seq_view.current_cut_site == info
        assert window._seq_view._selection == (position, position + 1)
        assert window._enzyme_panel._search_input.text() == info.name
        assert not window._enzyme_panel.isHidden()
        assert info.name in window._status_bar.currentMessage()
    finally:
        window.close()
