"""完整图谱输出、文件可读取、过滤与只读状态回归。"""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import xml.etree.ElementTree as ET
import unicodedata

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from PySide6.QtCore import QSize
from PySide6.QtGui import QImage
from PySide6.QtPdf import QPdfDocument
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import QFileDialog, QMessageBox

from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.map_export import MapExportOptions, export_map, export_snapshot
from sproutgene.ui.map_export_dialog import MapExportDialog
from sproutgene.ui.plasmid_view import PlasmidView


def dense_record():
    rec = SeqRecord(Seq("ATGC" * 750), id="G2_MAP", name="G2_MAP",
                    description="Synthetic dense map visual acceptance fixture",
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    rec.features = [
        SeqFeature(CompoundLocation([FeatureLocation(2900, 3000, strand=1),
                                     FeatureLocation(0, 180, strand=1)]), type="CDS",
                   qualifiers={"label": ["跨原点目的片段"]}),
        SeqFeature(FeatureLocation(650, 1450, strand=-1), type="CDS",
                   qualifiers={"label": ["反向表达基因"]}),
        SeqFeature(FeatureLocation(1650, 2150, strand=1), type="promoter",
                   qualifiers={"label": ["启动子"]}),
    ]
    for i in range(18):
        start = 250 + i * 9
        rec.features.append(SeqFeature(FeatureLocation(start, start + 6, strand=(-1 if i % 2 else 1)),
                           type="misc_feature", qualifiers={"label": [f"密集中文标签{i+1:02d}"]}))
    return rec


@pytest.fixture
def view():
    rec = dense_record()
    v = PlasmidView()
    v.set_plasmid(len(rec.seq), rec.features, [], "中文验收图谱", str(rec.seq))
    yield v
    v.close()
    v.deleteLater()


def test_snapshot_expands_all_names_and_contains_complete_content(view):
    assert any(len(group["labels"]) > 1 for group in view._label_groups)
    clone = export_snapshot(view)
    assert all(len(group["labels"]) == 1 for group in clone._label_groups)
    assert len(clone._label_groups) == len(clone._outer_labels)
    assert clone.scene().sceneRect().contains(clone.scene().itemsBoundingRect())
    labels = [group["display"] for group in clone._label_groups]
    assert all(f"密集中文标签{i+1:02d}" in labels for i in range(18))
    boxes = [group["item"].sceneBoundingRect() for group in clone._label_groups]
    assert not any(a.intersects(b) for i, a in enumerate(boxes) for b in boxes[i+1:])
    for label in ("跨原点目的片段", "反向表达基因"):
        assert any(item._label == label for item in clone._arc_items)
    clone.deleteLater()


@pytest.mark.parametrize("format", ["svg", "pdf", "png"])
def test_valid_files_vectors_chinese_and_dimensions(view, tmp_path, format):
    path = tmp_path / f"中文图谱.{format}"
    result = export_map(view, path, MapExportOptions(format, 1200, 200))
    assert path.stat().st_size > 1000
    if format == "svg":
        root = ET.parse(path).getroot()
        assert root.tag.endswith("svg")
        assert len(root.findall(".//{*}path")) > 20
        assert not root.findall(".//{*}image") and not root.findall(".//{*}text")
        renderer = QSvgRenderer(str(path))
        assert renderer.isValid()
        assert renderer.viewBoxF().width() == result["width"]
    elif format == "pdf":
        pdf = QPdfDocument(None)
        assert pdf.load(str(path)) == QPdfDocument.Error.None_
        assert pdf.pageCount() == 1
        text = unicodedata.normalize("NFKC", pdf.getAllText(0).text())
        # Qt PDF on Windows may insert a CRLF between every positioned glyph.
        text = text.replace("\r", "").replace("\n", "")
        assert "密集中文标签18" in text
        assert "跨原点目的片段" in text
        assert not pdf.render(0, QSize(900, 900)).isNull()
        assert b"/Subtype /Image" not in path.read_bytes()
        assert b"/FontFile2" in path.read_bytes() or b"/FontFile3" in path.read_bytes()
        pdf.close()
    else:
        img = QImage(str(path))
        assert not img.isNull()
        assert (img.width(), img.height()) == (result["width"], result["height"])
        assert max(img.width(), img.height()) == 1200
        assert abs(img.dotsPerMeterX() * 0.0254 - 200) < 0.1
        assert img.pixelColor(0, 0).name() == "#ffffff"


@pytest.mark.parametrize("format", ["svg", "pdf", "png"])
def test_export_ignores_zoom_pan_rotation_hover_search_and_preserves_state(view, tmp_path, format):
    from sproutgene.core.sequence_search import search_dna_sequence
    baseline = tmp_path / f"before.{format}"
    options = MapExportOptions(format, 600)
    export_map(view, baseline, options)
    view.zoomIn()
    view.rotate(33)
    view.show_region(2900, 3150)
    view.set_selected_feature(view._features[1])
    view.set_search_match(search_dna_sequence(view._last[4], "ATGC", topology="circular").matches[0])
    view.set_color_scheme(True)
    transform, selection, search = view.transform(), view.selection, view.search_match
    signature = deepcopy(view._features)
    after = tmp_path / f"after.{format}"
    export_map(view, after, options)
    assert transform == view.transform() and selection == view.selection and search == view.search_match
    assert signature == view._features
    if format != "pdf":  # PDF includes creation timestamp/document ID.
        assert baseline.read_bytes() == after.read_bytes()


def test_snapshot_applies_layer_type_and_selected_enzyme_filters(view):
    from Bio.Restriction import NlaIII
    enzymes = [("NlaIII", NlaIII.search(Seq(view._last[4]), linear=False))]
    view.set_plasmid(view._last[0], view._features, enzymes, "test", view._last[4])
    view.set_hidden_feature_types({"misc_feature"})
    view.set_display_options(replace(view.display_options, enzyme_filter="selected"))
    view.set_selected_enzyme_names(set())
    clone = export_snapshot(view)
    assert len(clone._visible_features) == 3 and not clone._visible_cut_site_infos
    clone.deleteLater()
    view.set_selected_enzyme_names({"NlaIII"})
    clone = export_snapshot(view)
    assert clone._visible_cut_site_infos
    clone.deleteLater()
    view.set_display_options(replace(view.display_options, show_features=False,
                                     show_cut_sites=False, show_coordinates=False))
    clone = export_snapshot(view)
    assert not clone._arc_items and not clone._coordinate_items and not clone._enzyme_items
    clone.deleteLater()


@pytest.mark.parametrize("kwargs", [{"format": "jpg"}, {"png_long_edge": 599},
                                  {"png_long_edge": 6001}, {"png_dpi": 0},
                                  {"png_long_edge": True}])
def test_invalid_options_do_not_touch_file(view, tmp_path, kwargs):
    path = tmp_path / "sentinel.svg"
    path.write_text("sentinel")
    with pytest.raises(ValueError):
        export_map(view, path, MapExportOptions(**kwargs))
    assert path.read_text() == "sentinel"


def test_invalid_destination_and_mid_write_failure_leave_existing_file(view, tmp_path, monkeypatch):
    from sproutgene.ui import map_export
    with pytest.raises(OSError):
        export_map(view, tmp_path / "missing" / "out.svg")
    with pytest.raises(ValueError):
        export_map(view, tmp_path / "wrong.pdf")
    path = tmp_path / "existing.svg"
    path.write_text("sentinel")
    monkeypatch.setattr(map_export, "_paint", lambda *args: (_ for _ in ()).throw(OSError("injected")))
    with pytest.raises(OSError, match="injected"):
        export_map(view, path)
    assert path.read_text() == "sentinel"
    assert list(tmp_path.iterdir()) == [path]


def test_empty_map_rejected(tmp_path):
    view = PlasmidView()
    with pytest.raises(ValueError):
        export_map(view, tmp_path / "empty.svg")
    view.deleteLater()


def test_svg_outlines_preserve_rotated_text_transform_and_fallback_baseline():
    from PySide6.QtWidgets import QGraphicsScene
    from PySide6.QtGui import QFont
    from sproutgene.ui.map_export import _outline_text
    scene = QGraphicsScene()
    item = scene.addSimpleText("中文反向基因", QFont("Helvetica", 12))
    item.setPos(120, -80)
    item.setTransformOriginPoint(item.boundingRect().center())
    item.setRotation(63)
    transform = item.sceneTransform()
    bounds = item.sceneBoundingRect()
    _outline_text(scene)
    replacement = scene.items()[0]
    assert transform == replacement.sceneTransform()
    assert bounds.adjusted(-1, -1, 1, 1).contains(replacement.sceneBoundingRect())


def test_dialog_format_switch_and_png_resolution(view):
    clone = export_snapshot(view)
    dialog = MapExportDialog(clone.scene().sceneRect(), clone.display_stats)
    assert not dialog._long_edge.isEnabled()
    dialog._format.setCurrentIndex(2)
    dialog._long_edge.setValue(1800)
    dialog._dpi.setValue(150)
    assert dialog._long_edge.isEnabled() and dialog.options() == MapExportOptions("png", 1800, 150)
    assert "1800" in dialog._summary.text()
    dialog._format.setCurrentIndex(1)
    assert not dialog._dpi.isEnabled()
    dialog.deleteLater()
    clone.deleteLater()


@pytest.fixture
def window(monkeypatch):
    monkeypatch.setattr(MainWindow, "_confirm_discard_changes", lambda self: True)
    w = MainWindow()
    yield w
    w.close()
    w.deleteLater()


def test_ui_entries_lifecycle_dirty_undo_save_reopen(window, tmp_path, monkeypatch):
    assert not window._map_export_action.isEnabled() and not window._plasmid_export_button.isEnabled()
    assert window._open_file("tests/fixtures/circular_cross_origin.gb")
    assert window._map_export_action.isEnabled() and window._plasmid_export_button.isEnabled()
    signature = window._feature_signature(window._record.features)
    sequence = str(window._record.seq)
    window._set_coordinate_selection(181, 15)
    window._set_hidden_feature_types({"promoter"})
    before = (window._is_modified(), window._undo_stack.undo_description,
              window._current_file, window._project_state)
    monkeypatch.setattr(MapExportDialog, "exec", lambda self: 1)
    path = tmp_path / "map.svg"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *args: (str(path), ""))
    window._map_export_action.trigger()
    assert path.exists()
    window._plasmid_export_button.click()
    assert before == (window._is_modified(), window._undo_stack.undo_description,
                      window._current_file, window._project_state)
    assert sequence == str(window._record.seq)
    assert signature == window._feature_signature(window._record.features)
    saved = tmp_path / "project.sgene"
    assert window._save_to_path(str(saved)) and window._open_file(str(saved))
    assert signature == window._feature_signature(window._record.features)
    assert window._on_new_fish_workspace()
    assert not window._map_export_action.isEnabled() and not window._plasmid_export_button.isEnabled()


def test_ui_cancel_save_cancel_and_failure_preserve_dirty(window, tmp_path, monkeypatch):
    assert window._open_file("test_plasmid.gb")
    window._record.features[0].qualifiers["note"] = ["unsaved"]
    assert window._is_modified()
    monkeypatch.setattr(MapExportDialog, "exec", lambda self: 0)
    def unexpected(*args):
        raise AssertionError("save dialog must not open")
    monkeypatch.setattr(QFileDialog, "getSaveFileName", unexpected)
    window._on_export_map()
    monkeypatch.setattr(MapExportDialog, "exec", lambda self: 1)
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *args: ("", ""))
    window._on_export_map()
    warnings = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *args: warnings.append(args[2]))
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *args: (str(tmp_path / "wrong.pdf"), ""))
    window._on_export_map()
    assert warnings and window._is_modified()
    assert window._record.features[0].qualifiers["note"] == ["unsaved"]
