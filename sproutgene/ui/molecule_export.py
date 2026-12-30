"""Full-length, white-background linear map with one annotation per row."""

from pathlib import Path

from PySide6.QtGui import QBrush, QColor, QPen
from PySide6.QtWidgets import QGraphicsScene

from .feature_table import feature_name
from .map_export import MapExportOptions, write_scene
from .molecule_browser import intervals
from .viewer_style import feature_color, label_font


def full_scene(doc):
    rec = doc.record
    n = len(rec)
    scene = QGraphicsScene()

    def label(text, x, y, size=13, bold=False, color="#254154"):
        item = scene.addSimpleText(str(text).replace("\n", " "), label_font(size, bold))
        item.setBrush(QBrush(QColor(color)))
        item.setPos(x, y)
        return item

    unit = "字符" if "*" in str(rec.seq) else doc.unit
    label(f"{rec.id}   ·   {doc.label}    {n:,} {unit}", 0, 0, 19, True)
    label("色带为区段，圆点为单个位点，连线表示同一特征的多个片段", 0, 36, 12, False, "#466175")
    left = 240
    rows = []
    for i, f in enumerate(rec.features):
        parts = intervals(f, n)
        y = 126 + i * 47
        name = label(feature_name(f), 0, y, 13, True)
        coords = ", ".join(str(a + 1) if b - a == 1 else f"{a + 1}–{b}" for a, b in parts)
        info = label(
            f.type
            + "   "
            + (coords or "坐标不确定")
            + ("   待核对" if "sg_review" in f.qualifiers else ""),
            0,
            y + 19,
            11,
        )
        left = max(left, name.boundingRect().width() + 48, info.boundingRect().width() + 48)
        rows.append((y + 16, parts, feature_color(f)))
    if not rows:
        label("无注释", 0, 133)
    width = 900

    def x(pos):
        return left + pos / n * width

    start, end = ("N", "C") if doc.kind == "PROTEIN" else ("5′", "3′")
    line = QPen(QColor("#13796E"), 3)
    label(start, left - 32, 91, 14, True)
    label(end, x(n) + 12, 91, 14, True)
    scene.addLine(left, 100, x(n), 100, line)
    ticks = min(8, n - 1)
    for j in range(ticks + 1):
        pos = round(j * (n - 1) / max(1, ticks))
        center = x(pos + 0.5)
        scene.addLine(center, 91, center, 98, line)
        item = label(f"{pos + 1:,}", center, 68, 12)
        item.moveBy(-item.boundingRect().width() / 2, 0)
    for y, parts, tint in rows:
        scene.addLine(left, y, x(n), y, QPen(QColor("#E0E9ED"), 1))
        color = QColor(tint)
        pen = QPen(color.darker(140), 1)
        if len(parts) > 1:
            scene.addLine(x(min(parts)[0] + 0.5), y, x(max(b for _, b in parts) - 0.5), y, pen)
        for a, b in parts:
            if b - a == 1:
                scene.addEllipse(x(a + 0.5) - 6, y - 6, 12, 12, pen, QBrush(color))
            else:
                scene.addRect(x(a), y - 7, max(1.5, x(b) - x(a)), 14, pen, QBrush(color))
    scene.setSceneRect(scene.itemsBoundingRect().adjusted(-32, -30, 32, 32))
    return scene


def export_linear(doc, path):
    path = Path(path)
    fmt = path.suffix[1:].lower()
    options = MapExportOptions(format=fmt, png_long_edge=4800, png_dpi=600)
    options.validate()
    scene = full_scene(doc)
    source = scene.sceneRect()
    if fmt == "png" and max(source.width(), source.height()) > 6000:
        raise ValueError("图谱过大，建议使用 SVG 或 PDF 保留可读文字")
    return write_scene(
        scene,
        source,
        doc.record.id,
        path,
        options,
        {"length": len(doc.record)},
        len(doc.record.features),
    )
