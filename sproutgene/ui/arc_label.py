"""Lay out one feature name along a circular map track, in scene coordinates."""
import math

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import (
    QColor, QFont, QGlyphRun, QPaintEngine, QPainterPath, QPen, QTextLayout, QTransform,
)
from PySide6.QtWidgets import QGraphicsPathItem


# The selected feature is at Z=5. Keep its name visible beneath the outer leaders (8).
_LABEL_Z = 6
_EDGE_PADDING = 1.2
_MIN_SCALE = 0.80


class ArcLabel(QGraphicsPathItem):
    """One non-interactive item with two cached reading directions."""

    def __init__(self, label: str, theta: float, paths, color: QColor, runs):
        super().__init__()
        self.label = label
        self.theta = theta
        self.paths = paths
        self.runs = runs
        self.direction = None
        self.setPen(QPen(Qt.PenStyle.NoPen))
        self.setBrush(color)
        self.setZValue(_LABEL_Z)
        self.setAcceptedMouseButtons(Qt.MouseButton.NoButton)
        self.setAcceptHoverEvents(False)
        self.orient(0.0)

    def orient(self, rotation: float):
        # A single decision for the whole word, including labels straddling 3 or 9.
        angle = round(math.degrees(self.theta) + rotation, 9) % 360
        direction = -1 if 90 <= angle < 270 else 1
        if direction != self.direction:
            self.setPath(self.paths[direction])
            self.direction = direction

    def paint(self, painter, option, widget=None):
        if painter.paintEngine().type() != QPaintEngine.Type.Pdf:
            super().paint(painter, option, widget)
            return
        # Preserve embedded text in PDF at the same transforms as the outlines.
        painter.save()
        try:
            painter.setPen(self.brush().color())
            base = painter.worldTransform()
            for transform, run in self.runs[self.direction]:
                painter.setWorldTransform(transform * base)
                painter.drawGlyphRun(QPointF(), run)
        finally:
            painter.restore()


def _glyphs(text: str, font: QFont, max_width: float):
    """Shape the whole string before positioning to retain kerning and fallback fonts."""
    layout = QTextLayout(text, font)
    layout.beginLayout()
    line = layout.createLine()
    layout.endLayout()
    # QTextLine counts UTF-16 code units. Never silently drop a second line.
    if not line.isValid() or line.textLength() != len(text.encode('utf-16-le', 'surrogatepass')) // 2:
        return []
    if line.horizontalAdvance() > max_width:
        return []
    glyphs = []
    for run in layout.glyphRuns():
        raw = run.rawFont()
        if not raw.isValid():
            return []
        for gid, pos in zip(run.glyphIndexes(), run.positions()):
            if not gid:
                return []
            path = raw.pathForGlyph(gid)
            if path.isEmpty():
                if not raw.boundingRect(gid).isEmpty():
                    return []
                continue  # Spaces already contribute to the other glyphs' positions.
            path.translate(pos)
            placed = QGlyphRun()
            placed.setRawFont(raw)
            placed.setGlyphIndexes([gid])
            placed.setPositions([pos])
            glyphs.append((path, placed))
    return glyphs


def make_arc_label(text: str, font: QFont, color: QColor, theta: float, inner: float,
                   outer: float, available: float, band: QPainterPath) -> ArcLabel | None:
    """Use a clockwise anchor in radians from noon. Return None for an outer label."""
    glyphs = _glyphs(text, font, available)
    ink = QRectF()
    for glyph, _ in glyphs:
        ink = ink.united(glyph.boundingRect())
    if ink.isEmpty() or ink.width() > available:
        return None
    radius = (outer + inner) / 2
    scale = min(1.0, (outer - inner - 2 * _EDGE_PADDING) / ink.height())
    if scale < _MIN_SCALE:
        return None
    paths = {}
    runs = {1: [], -1: []}
    center = ink.center()
    for sign in (1, -1):
        word = QPainterPath()
        word.setFillRule(Qt.FillRule.WindingFill)
        for glyph, run in glyphs:
            x = glyph.boundingRect().center().x()
            # Arc length / radius gives the angular displacement from the anchor.
            angle = theta + sign * (x - center.x()) * scale / radius
            transform = QTransform()
            transform.translate(radius * math.sin(angle), -radius * math.cos(angle))
            transform.rotateRadians(angle + (math.pi if sign < 0 else 0))
            transform.scale(scale, scale)
            transform.translate(-x, -center.y())
            word.addPath(transform.map(glyph))
            runs[sign].append((transform, run))
        # The actual band includes arrowheads, compound boundaries and the origin gap.
        if not band.contains(word):
            return None
        paths[sign] = word
    return ArcLabel(text, theta, paths, color, runs)
