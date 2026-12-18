"""Render the app artwork and Finder background using the project's Qt runtime."""
from pathlib import Path
import os
import subprocess
import tempfile

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6.QtCore import QRectF, Qt, QPointF
from PySide6.QtGui import QColor, QFont, QGuiApplication, QImage, QLinearGradient, QPainter, QPen
from PySide6.QtSvg import QSvgRenderer

ASSETS = Path(__file__).resolve().parents[1] / "assets/macos"


def save(image, path):
    if not image.save(str(path), "PNG"):
        raise OSError(f"Cannot create {path}")


def icon():
    svg = QSvgRenderer(str(ASSETS / "SproutGene.svg"))
    if not svg.isValid():
        raise ValueError("Invalid icon source")
    image = QImage(1024, 1024, QImage.Format.Format_ARGB32_Premultiplied)
    image.fill(Qt.GlobalColor.transparent)
    painter = QPainter(image)
    svg.render(painter)
    painter.end()
    save(image, ASSETS / "SproutGene.png")
    with tempfile.TemporaryDirectory() as tmp:
        icons = Path(tmp) / "SproutGene.iconset"
        icons.mkdir()
        for size in (16, 32, 128, 256, 512):
            for scale, suffix in ((1, ""), (2, "@2x")):
                px = size * scale
                small = image.scaled(px, px, Qt.AspectRatioMode.KeepAspectRatio,
                                     Qt.TransformationMode.SmoothTransformation)
                save(small, icons / f"icon_{size}x{size}{suffix}.png")
        subprocess.run(["iconutil", "-c", "icns", str(icons), "-o",
                        str(ASSETS / "SproutGene.icns")], check=True)


def background(scale):
    image = QImage(640 * scale, 380 * scale, QImage.Format.Format_RGB32)
    p = QPainter(image)
    p.scale(scale, scale)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    gradient = QLinearGradient(0, 0, 580, 380)
    gradient.setColorAt(0, QColor("#f9fcf9"))
    gradient.setColorAt(1, QColor("#dff6ef"))
    p.fillRect(0, 0, 640, 380, gradient)
    p.setBrush(Qt.BrushStyle.NoBrush)
    for x, y in ((-28, 365), (684, 0)):
        for radius in range(66, 187, 20):
            p.setPen(QPen(QColor("#acdccc"), 0.7))
            p.drawEllipse(QPointF(x, y), radius, radius)
    p.setPen(QColor("#103e40"))
    for text, family, size, weight, y in [
        ("SproutGene", "Helvetica Neue", 32, QFont.Weight.Bold, 38),
        ("将 SproutGene 拖入右侧的“应用程序”文件夹", "PingFang SC", 16, QFont.Weight.Medium, 84),
        ("Apple Silicon    ·    macOS 15+", "Helvetica Neue", 13, QFont.Weight.Medium, 312),
    ]:
        font = QFont(family)
        font.setPixelSize(size)
        font.setWeight(weight)
        p.setFont(font)
        p.drawText(QRectF(0, y, 640, 40), Qt.AlignmentFlag.AlignCenter, text)
        p.setPen(QColor("#385e5b"))
    pen = QPen(QColor("#008377"), 5)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    p.setPen(pen)
    p.drawLine(281, 207, 359, 207)
    p.drawLine(341, 189, 359, 207)
    p.drawLine(341, 225, 359, 207)
    p.end()
    save(image, ASSETS / ("install.png" if scale == 1 else "install@2x.png"))


if __name__ == "__main__":
    app = QGuiApplication([])
    icon()
    for factor in (1, 2):
        background(factor)
