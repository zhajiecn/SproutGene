"""M1 圆形图谱渲染回归测试（分行/弧带/标签分组/切点）"""

import math

import pytest
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from PySide6.QtCore import QPoint, QPointF, Qt
from PySide6.QtGui import QKeyEvent, QMouseEvent, QWheelEvent
from PySide6.QtWidgets import QApplication

from sproutgene.ui.plasmid_view import CutSiteItem, PlasmidDisplayOptions, PlasmidView


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


def _feat(start: int, end: int, strand: int = 1,
          label: str = "x", ftype: str = "CDS") -> SeqFeature:
    f = SeqFeature(FeatureLocation(start, end, strand=strand), type=ftype)
    f.qualifiers["label"] = label
    return f


class TestFeatureStacking:
    def test_non_overlapping_rows(self, qapp):
        v = PlasmidView()
        feats = [_feat(0, 100), _feat(50, 150), _feat(120, 200), _feat(10, 40)]
        v.set_plasmid(1000, feats)
        assert len(v._feature_rows) >= 1
        for row in v._feature_rows:
            intervals = sorted((s, e) for (_, s, e, *_rest) in row)
            for (a1, b1), (a2, b2) in zip(intervals, intervals[1:]):
                assert b1 <= a2
        assert len(v._arc_items) == len(feats)

    def test_overlapping_rows_are_not_forced_into_same_lane(self, qapp):
        v = PlasmidView()
        # 12 个互相重叠的特征必须各占一行，不能为了固定上限重叠绘制。
        feats = [_feat(i, i + 1000) for i in range(12)]
        v.set_plasmid(2000, feats)
        assert len(v._feature_rows) == 12
        assert all(len(row) >= 1 for row in v._feature_rows)
        assert v._index_radius > 200

    def test_cross_origin_compound_feature_is_drawn_as_physical_segments(self, qapp):
        v = PlasmidView()
        crossing = SeqFeature(CompoundLocation([
            FeatureLocation(180, 200, strand=1),
            FeatureLocation(0, 40, strand=1),
        ]), type="misc_feature")
        crossing.qualifiers["label"] = "crossing"

        # 此特征会与跨原点后 0..40 的普通特征发生碰撞，必须另起一行。
        v.set_plasmid(200, [crossing, _feat(10, 30, label="near-origin")])
        crossing_items = [
            item for item in v._arc_items if item.feature is crossing
        ]
        assert sorted((item.segment_start, item.segment_end)
                      for item in crossing_items) == [(0, 40), (180, 200)]
        assert sum(item.segment_end - item.segment_start
                   for item in crossing_items) == 60
        assert len({item.feature_id for item in crossing_items}) == 1
        assert [item.has_arrow for item in crossing_items] == [False, True]
        v._select_arc(crossing_items[0])
        assert all(item._selected for item in crossing_items)
        assert len(v._feature_rows) == 2


class TestLabels:
    def test_inline_labels_use_upright_tangent_angles(self, qapp):
        v = PlasmidView()
        feats = [
            _feat(0, 250, label="top-right"),
            _feat(250, 500, label="bottom-right"),
            _feat(500, 750, label="bottom-left"),
            _feat(750, 1000, label="top-left"),
        ]
        v.set_plasmid(1000, feats)
        assert len(v._inline_label_items) == 4
        for item in v._inline_label_items:
            assert item.direction * math.cos(item.theta) >= -1e-9
            angles = [math.atan2(t.m12(), t.m11()) for t, _ in item.runs[item.direction]]
            assert abs(math.remainder(angles[-1] - angles[0], math.tau)) > 0.1
        assert v._upright_tangent_angle(500) == pytest.approx(0.0)

    def test_short_feature_keeps_marker_and_moves_label_outside(self, qapp):
        v = PlasmidView()
        short = _feat(10, 11, label="a long short-feature label")
        v.set_plasmid(1000, [short])
        item = v._arc_items[0]
        assert (item.segment_start, item.segment_end) == (10, 11)
        assert not item.has_arrow
        assert not v._inline_label_items
        assert any(group["labels"] == ["a long short-feature label"]
                   for group in v._label_groups)

    def test_overlapping_outer_labels_grouped(self, qapp):
        v = PlasmidView()
        v._seq_length = 1000
        v._outer_labels = [
            {"name": "AlphaLongLabel", "index": 100.0, "kind": "annotation"},
            {"name": "BetaLongLabel", "index": 104.0, "kind": "annotation"},
        ]
        v._draw_outer_labels()
        assert len(v._label_groups) == 1
        assert v._label_groups[0]["display"] == "特征 2 项 ▸"
        assert v._label_groups[0]["labels"] == ["AlphaLongLabel", "BetaLongLabel"]

    def test_far_labels_not_grouped(self, qapp):
        v = PlasmidView()
        v._seq_length = 1000
        v._outer_labels = [
            {"name": "AlphaLongLabel", "index": 100.0, "kind": "annotation"},
            {"name": "BetaLongLabel", "index": 500.0, "kind": "annotation"},
        ]
        v._draw_outer_labels()
        assert len(v._label_groups) == 2

    def test_label_column_avoids_vertical_overlap(self, qapp):
        v = PlasmidView()
        v._seq_length = 1000
        # 用确定的同侧锚点制造“未合并但会相撞”的标签列。
        v._point_at = lambda index, radius: QPointF(radius, index)
        v._outer_labels = [
            {"name": f"label-{i}", "index": float(i * 16), "kind": "annotation"}
            for i in range(4)
        ]
        v._draw_outer_labels()
        rects = sorted((g["item"].sceneBoundingRect() for g in v._label_groups),
                       key=lambda rect: rect.top())
        assert len(rects) == 4
        assert all(a.bottom() <= b.top() for a, b in zip(rects, rects[1:]))


class TestCutSites:
    def test_cut_site_items_created(self, qapp):
        v = PlasmidView()
        v.set_plasmid(1000, [_feat(0, 100)],
                      enzymes=[("EcoRI", [200]), ("BamHI", [500])])
        cut_items = [i for i in v._enzyme_items if isinstance(i, CutSiteItem)]
        assert len(cut_items) == 2

    def test_real_plasmid_renders(self, qapp):
        from Bio import SeqIO
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        v = PlasmidView()
        v.set_plasmid(len(rec.seq), rec.features,
                      enzymes=[("EcoRI", [220])],
                      name=rec.name, seq=str(rec.seq))
        assert len(v._arc_items) == len(rec.features)
        assert v._feature_rows


class TestColorScheme:
    def test_dark_scheme_switches_background(self, qapp):
        v = PlasmidView()
        v.set_plasmid(1000, [_feat(0, 100)])
        light_bg = v.backgroundBrush().color().name()
        v.set_color_scheme(True)
        assert v.backgroundBrush().color().name() != light_bg
        assert v.scene().items()
        v.set_color_scheme(False)
        assert v.backgroundBrush().color().name() == light_bg


class TestRegionAndRotation:
    def test_base_at_scene_mapping(self, qapp):
        v = PlasmidView()
        v.set_plasmid(1000, [_feat(0, 100)])
        assert v._base_at_scene(QPointF(0, -100)) == 0
        assert v._base_at_scene(QPointF(100, 0)) == 250

    def test_show_region_adds_and_removes_item(self, qapp):
        v = PlasmidView()
        v.set_plasmid(1000, [_feat(0, 100)])
        before = len(v.scene().items())
        v.show_region(100, 300)
        # 高亮弧 = 1 个 QGraphicsItemGroup + 1 个子弧
        assert len(v.scene().items()) == before + 2
        v.show_region(0, 0)
        assert len(v.scene().items()) == before

    def test_rotation_transform_applies(self, qapp):
        v = PlasmidView()
        v.set_plasmid(1000, [_feat(0, 100)])
        before = v.transform()
        v.rotate(10)
        assert v.transform() != before

    def test_zoom_factor_is_continuous_and_clamped(self, qapp):
        v = PlasmidView()
        v.set_plasmid(1000, [_feat(0, 100)])
        v._set_zoom_factor(1.001)
        assert v._zoom_factor == pytest.approx(1.001)
        v._set_zoom_factor(100)
        assert v._zoom_factor == pytest.approx(12.0)
        v._set_zoom_factor(0.01)
        assert v._zoom_factor == pytest.approx(0.35)

    def test_show_region_cross_zero_splits_into_two_arcs(self, qapp):
        v = PlasmidView()
        v.set_plasmid(1000, [_feat(0, 100)])
        v.show_region(900, 1100)
        assert v._region_item is not None
        assert len(v._region_item.childItems()) == 2

    def test_plain_left_drag_on_backbone_selects_region(self, qapp):
        v = PlasmidView()
        v.resize(640, 640)
        v.set_plasmid(1000, [])
        selected = []
        v.region_selected.connect(lambda start, end: selected.append((start, end)))

        start = v.mapFromScene(v._point_at(100, v._index_radius))
        end = v.mapFromScene(v._point_at(220, v._index_radius))
        press = QMouseEvent(QMouseEvent.Type.MouseButtonPress, QPointF(start),
                            QPointF(v.viewport().mapToGlobal(start)),
                            Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton,
                            Qt.KeyboardModifier.NoModifier)
        release = QMouseEvent(QMouseEvent.Type.MouseButtonRelease, QPointF(end),
                              QPointF(v.viewport().mapToGlobal(end)),
                              Qt.MouseButton.LeftButton, Qt.MouseButton.NoButton,
                              Qt.KeyboardModifier.NoModifier)
        v.mousePressEvent(press)
        assert v._region_start is not None
        move = QMouseEvent(QMouseEvent.Type.MouseMove, QPointF(end),
                           QPointF(v.viewport().mapToGlobal(end)),
                           Qt.MouseButton.NoButton, Qt.MouseButton.LeftButton,
                           Qt.KeyboardModifier.NoModifier)
        v.mouseMoveEvent(move)
        assert not v._region_drag_item.path().isEmpty()
        v.mouseReleaseEvent(release)
        assert len(selected) == 1
        assert selected[0][0] == pytest.approx(100, abs=1)
        assert selected[0][1] == pytest.approx(220, abs=1)
        assert v._region_item is not None
        assert v._selection_length == pytest.approx(120, abs=1)


class TestNavigationTools:
    def test_selection_and_pan_modes_are_mutually_exclusive(self, qapp):
        v = PlasmidView()
        v.set_plasmid(1000, [])
        assert v.navigation_mode == "select"
        assert v.dragMode() == v.DragMode.NoDrag

        v.set_navigation_mode("pan")
        assert v.navigation_mode == "pan"
        assert v.dragMode() == v.DragMode.ScrollHandDrag

        v.set_navigation_mode("select")
        assert v.dragMode() == v.DragMode.NoDrag

    def test_space_temporarily_enables_pan_without_changing_tool(self, qapp):
        v = PlasmidView()
        v.set_plasmid(1000, [])
        states = []
        v.navigation_state_changed.connect(states.append)
        v.keyPressEvent(QKeyEvent(QKeyEvent.Type.KeyPress, Qt.Key.Key_Space,
                                  Qt.KeyboardModifier.NoModifier))
        assert v.navigation_mode == "select"
        assert v.dragMode() == v.DragMode.ScrollHandDrag
        assert states[-1]["temporary_pan"] is True

        v.keyReleaseEvent(QKeyEvent(QKeyEvent.Type.KeyRelease, Qt.Key.Key_Space,
                                    Qt.KeyboardModifier.NoModifier))
        assert v.dragMode() == v.DragMode.NoDrag
        assert states[-1]["temporary_pan"] is False

    def test_fit_and_reset_rotation_keep_display_options(self, qapp):
        v = PlasmidView()
        options = PlasmidDisplayOptions(show_coordinates=False)
        v.set_display_options(options)
        v.set_plasmid(1000, [_feat(0, 100)])
        v.zoomIn()
        v.rotate(30)
        v._rotation_degrees = 30
        v.reset_rotation()
        assert v._rotation_degrees == 0
        assert v._zoom_factor == pytest.approx(1.2)

        v.fit_to_view()
        assert v._zoom_factor == 1.0
        assert v._rotation_degrees == 0
        assert v.display_options.show_coordinates is False

    def test_pan_mode_does_not_start_region_selection(self, qapp):
        v = PlasmidView()
        v.resize(640, 640)
        v.set_plasmid(1000, [])
        v.set_navigation_mode("pan")
        start = v.mapFromScene(v._point_at(100, v._index_radius))
        press = QMouseEvent(QMouseEvent.Type.MouseButtonPress, QPointF(start),
                            QPointF(v.viewport().mapToGlobal(start)),
                            Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton,
                            Qt.KeyboardModifier.NoModifier)
        v.mousePressEvent(press)
        assert v._region_start is None

    def test_wheel_zoom_and_shift_wheel_rotation_update_navigation_state(self, qapp):
        v = PlasmidView()
        v.set_plasmid(1000, [])
        center = QPointF(100, 100)
        zoom_event = QWheelEvent(
            center, center, QPoint(), QPoint(0, 120),
            Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier,
            Qt.ScrollPhase.ScrollUpdate, False,
        )
        v.wheelEvent(zoom_event)
        assert v._zoom_factor > 1.0

        rotate_event = QWheelEvent(
            center, center, QPoint(), QPoint(0, 120),
            Qt.MouseButton.NoButton, Qt.KeyboardModifier.ShiftModifier,
            Qt.ScrollPhase.ScrollUpdate, False,
        )
        v.wheelEvent(rotate_event)
        assert v._rotation_degrees != 0

    def test_display_rebuild_preserves_current_navigation_tool(self, qapp):
        v = PlasmidView()
        v.set_plasmid(1000, [_feat(0, 100)])
        v.set_navigation_mode("pan")
        v.set_display_options(PlasmidDisplayOptions(show_coordinates=False))
        assert v.navigation_mode == "pan"
        assert v.dragMode() == v.DragMode.ScrollHandDrag

        v.set_color_scheme(True)
        assert v.navigation_mode == "pan"
        assert v.dragMode() == v.DragMode.ScrollHandDrag
