"""Regressions for the two feature names in the public synthetic map."""
import math
from pathlib import Path

import pytest
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from PySide6.QtCore import Qt, QPoint, QPointF
from PySide6.QtGui import QWheelEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from sproutgene.io import load
from sproutgene.ui.plasmid_view import PlasmidView


@pytest.fixture
def view():
    v = PlasmidView()
    v.resize(1100, 760)
    rec = load(str(Path(__file__).resolve().parents[1] / "test_plasmid.gb"))
    v.set_plasmid(len(rec), rec.features)
    v.show()
    QApplication.processEvents()
    v.fit_to_view()
    yield v
    v.close()
    v.deleteLater()


def test_two_names_follow_arc_and_stay_inside(view):
    names = {item.label for item in view._inline_label_items}
    assert names == {"demo_ORF_D", "demo_ORF_reverse"}
    for item in view._inline_label_items:
        band = next(x for x in view._arc_items if x._label == item.label)
        for sign in (1, -1):
            assert band.path().contains(item.paths[sign])
            angles = [math.atan2(tr.m12(), tr.m11()) for tr, _ in item.runs[sign]]
            assert len(angles) == len(item.label)
            assert abs(math.remainder(angles[-1] - angles[0], math.tau)) > .3


def test_rotate_restore_and_zoom(view):
    old = {label.label: label.direction for label in view._inline_label_items}
    event = QWheelEvent(QPointF(100, 100), QPointF(100, 100), QPoint(), QPoint(0, 4500),
                        Qt.MouseButton.NoButton, Qt.KeyboardModifier.ShiftModifier,
                        Qt.ScrollPhase.ScrollUpdate, False)
    view.wheelEvent(event)
    view.zoomIn()
    assert all(x.direction == -old[x.label] for x in view._inline_label_items)
    view.reset_rotation()
    assert all(x.direction == old[x.label] for x in view._inline_label_items)


def test_click_through_label(view):
    item = view._inline_label_items[0]
    pos = view.mapFromScene(item.path().pointAtPercent(.46))
    assert view._feature_at(pos)._label == item.label
    QTest.mouseClick(view.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, pos)
    assert view._selected_item._label == item.label


@pytest.mark.parametrize('name', ['中文标注', 'Gene α 2', 'Wii_Mixed'])
def test_mixed_labels(view, name):
    f = SeqFeature(FeatureLocation(25, 495), type='CDS', qualifiers={'label': [name]})
    view.set_plasmid(1000, [f])
    assert len(view._inline_label_items) == 1
    assert view._arc_items[0].path().contains(view._inline_label_items[0].path())


def test_compound_near_join_uses_one_external_label(view):
    # The midpoint lies on the join. Do not span the gap or draw the label twice.
    parts = [FeatureLocation(700, 1000), FeatureLocation(50, 350)]
    f = SeqFeature(CompoundLocation(parts), type='CDS', qualifiers={'label':['joined']})
    view.set_plasmid(1000, [f])
    assert not view._inline_label_items
    assert [item['name'] for item in view._outer_labels] == ['joined']


def test_selected_label_still_paints_over_its_feature(view):
    for item in view._inline_label_items:
        band = next(x for x in view._arc_items if x._label == item.label)
        assert view.set_selected_feature(band.feature)
        # Do not rely on isVisible(): an opaque selected band can cover the label.
        painted = view.viewport().grab().toImage()
        item.hide()
        without = view.viewport().grab().toImage()
        item.show()
        assert painted != without


def test_reading_direction_crosses_each_boundary_once(view):
    center = QPointF(view.viewport().rect().center())
    seen = {x.label: [x.direction] for x in view._inline_label_items}
    for _ in range(360):
        ev = QWheelEvent(center, center, QPoint(0, 25), QPoint(),
                         Qt.MouseButton.NoButton, Qt.KeyboardModifier.ShiftModifier,
                         Qt.ScrollPhase.ScrollUpdate, False)
        view.wheelEvent(ev)
        for item in view._inline_label_items:
            seen[item.label].append(item.direction)
            angle = item.theta + math.radians(view._rotation_degrees)
            assert math.cos(angle) * item.direction >= -1e-9
    for states in seen.values():
        assert sum(a != b for a, b in zip(states, states[1:])) == 2
        assert states[0] == states[-1]


def test_rebuild_at_manual_rotation_preserves_selection_and_contrast(view):
    item = view._inline_label_items[0]
    target = next(x.feature for x in view._arc_items if x._label == item.label)
    assert view.set_selected_feature(target)
    view.zoomIn()
    center = QPointF(view.viewport().rect().center())
    view.wheelEvent(QWheelEvent(center, center, QPoint(0, 3500), QPoint(),
                                Qt.MouseButton.NoButton, Qt.KeyboardModifier.ShiftModifier,
                                Qt.ScrollPhase.ScrollUpdate, False))
    before = view.transform()
    sign = item.direction
    name = item.label
    for color, ink in (("#001122", "#ffffff"), ("#ffddaa", "#000000")):
        target.qualifiers["sg_color"] = [color]
        view.refresh_feature_colors(view._features)
        view.set_color_scheme(not view._dark)
        rebuilt = next(x for x in view._inline_label_items if x.label == name)
        assert rebuilt.direction == sign
        assert rebuilt.brush().color().name() == ink
        assert view._selected_item.feature is target
        assert view.transform() == before


def test_near_arrow_and_hidden_external_labels(view):
    label = "W" * 30
    feat = SeqFeature(FeatureLocation(200, 288, strand=-1), type='CDS',
                      qualifiers={'label': [label]})
    view.set_plasmid(1000, [feat])
    assert not view._inline_label_items
    assert [x['name'] for x in view._outer_labels] == [label]
    view.set_display_options({"show_short_feature_outer_labels": False})
    assert not view._outer_labels
    assert view.display_stats['feature_labels_hidden'] == 1
    assert view._arc_items[0].has_arrow


def test_label_in_second_part_stays_on_correct_segment(view):
    parts = [FeatureLocation(970, 1000, strand=1), FeatureLocation(0, 280, strand=1)]
    feat = SeqFeature(CompoundLocation(parts), type="CDS", qualifiers={"label": ["second"]})
    view.set_plasmid(1000, [feat])
    assert len(view._inline_label_items) == 1
    assert not view._outer_labels
    item = view._inline_label_items[0]
    assert view._arc_items[1].path().contains(item.path())
    assert not view._arc_items[0].path().intersects(item.path())
