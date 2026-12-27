"""Check rendered arc ink independently of container metadata."""
import os
import shutil
from pathlib import Path
from xml.etree import ElementTree

import pytest
from PySide6.QtCore import QSize, Qt
from PySide6.QtGui import QImage, QPainter
from PySide6.QtPdf import QPdfDocument
from PySide6.QtSvg import QSvgRenderer

from sproutgene.io import load
from sproutgene.ui.arc_label import ArcLabel
from sproutgene.ui.map_export import MapExportOptions, export_map
from sproutgene.ui.plasmid_view import PlasmidView


def _render(path):
    if path.suffix == ".png":
        image = QImage(str(path))
        assert max(image.width(), image.height()) == 3000
        assert image.dotsPerMeterX() == image.dotsPerMeterY() == round(600 / .0254)
        return image
    if path.suffix == ".svg":
        root = ElementTree.parse(path).getroot()
        assert root.findall(".//{*}path")
        assert not root.findall(".//{*}image") and not root.findall(".//{*}text")
        renderer = QSvgRenderer(str(path))
        assert renderer.isValid()
        image = QImage(1500, 1500, QImage.Format.Format_ARGB32_Premultiplied)
        image.fill(Qt.GlobalColor.white)
        painter = QPainter(image)
        try:
            renderer.render(painter)
        finally:
            painter.end()
        return image
    data = path.read_bytes()
    assert b"/Subtype /Image" not in data
    assert b"/FontFile2" in data or b"/FontFile3" in data
    pdf = QPdfDocument(None)
    assert pdf.load(str(path)) == QPdfDocument.Error.None_
    try:
        assert pdf.pageCount() == 1
        return pdf.render(0, QSize(1500, 1500))
    finally:
        pdf.close()


@pytest.mark.parametrize("fmt", ["png", "svg", "pdf"])
def test_arc_ink_survives_export(tmp_path, monkeypatch, fmt):
    rec = load(str(Path(__file__).resolve().parents[1] / "test_plasmid.gb"))
    view = PlasmidView()
    view.set_plasmid(len(rec), rec.features, [], rec.name, str(rec.seq))
    assert len(view._inline_label_items) == 2
    options = MapExportOptions(fmt, 3000, 600)
    path = tmp_path / f"弧形 图谱.{fmt}"
    control = tmp_path / f"control.{fmt}"
    try:
        export_map(view, path, options)
        # Suppress only the paint call. Keep identical scene geometry and layout.
        monkeypatch.setattr(ArcLabel, "paint", lambda *args: None)
        export_map(view, control, options)
        result, blank = _render(path), _render(control)
        assert not result.isNull() and result.size() == blank.size()
        assert result != blank
        if os.environ.get("SPROUTGENE_ARC_SAMPLE_DIR"):
            out = Path(os.environ["SPROUTGENE_ARC_SAMPLE_DIR"])
            out.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, out / f"demo.{fmt}")
    finally:
        view.close()
        view.deleteLater()


@pytest.mark.skipif(os.name != "nt", reason="Windows file sharing")
@pytest.mark.parametrize("fmt", ["png", "svg", "pdf"])
def test_locked_map_preserves_original_then_retries(tmp_path, fmt):
    rec = load(str(Path(__file__).resolve().parents[1] / "test_plasmid.gb"))
    view = PlasmidView()
    view.set_plasmid(len(rec), rec.features)
    path = tmp_path / f"占用 图谱.{fmt}"
    path.write_bytes(b"original")
    options = MapExportOptions(fmt, 3000, 600)
    try:
        with path.open("rb"), pytest.raises(OSError):
            export_map(view, path, options)
        assert path.read_bytes() == b"original"
        assert list(tmp_path.iterdir()) == [path]
        export_map(view, path, options)
        assert not _render(path).isNull()
    finally:
        view.close()
        view.deleteLater()
