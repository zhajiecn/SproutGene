"""图谱与序列视图共享的视觉规范

配色来自 seqviz（MIT License）：https://github.com/Lattice-Automation/seqviz
"""

from dataclasses import dataclass

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QFont, QFontDatabase, QPen


# 12 色调色板（seqviz colors.ts）
COLORS = [
    "#9DEAED",  # cyan
    "#8FDE8C",  # green
    "#CFF283",  # light green
    "#8CDEBD",  # teal
    "#F0A3CE",  # pink
    "#F7C672",  # orange
    "#F07F7F",  # red
    "#FAA887",  # red-orange
    "#F099F7",  # magenta
    "#C59CFF",  # purple
    "#6B81FF",  # blue
    "#85A6FF",  # light blue
]

COLOR_BORDER_MAP = {
    "#6B81FF": "#2E3B85",
    "#85A6FF": "#4C66AD",
    "#8CDEBD": "#4CA17F",
    "#8FDE8C": "#5CA35A",
    "#9DEAED": "#5EB5B8",
    "#C59CFF": "#8A60C4",
    "#CFF283": "#8DB041",
    "#F07F7F": "#AD4040",
    "#F099F7": "#AB63B0",
    "#F0A3CE": "#BD6295",
    "#F7C672": "#BD872B",
    "#FAA887": "#B36446",
}


def border_color(color_hex: str) -> QColor:
    return QColor(COLOR_BORDER_MAP.get(color_hex, QColor(color_hex).darker(200)))


# 序列视图特征类型 → 背景色（旧版兼容用，新轨道视图以调色板为主）
FEATURE_COLORS = {
    "CDS": QColor("#ccffcc"),
    "promoter": QColor("#ffcccc"),
    "terminator": QColor("#ffddcc"),
    "rep_origin": QColor("#ccccff"),
    "misc_feature": QColor("#ffffcc"),
    "RBS": QColor("#ccffdd"),
    "enhancer": QColor("#e6ccff"),
    "polyA_signal": QColor("#e6e6e6"),
    "LTR": QColor("#ffe6cc"),
    "primer_bind": QColor("#ffcccc"),
    "misc_binding": QColor("#ffffcc"),
    "misc_structure": QColor("#ffffcc"),
    "regulatory": QColor("#ffcccc"),
    "gene": QColor("#ccffcc"),
}

# 等宽字体族（按平台回退顺序），QFont 只取第一个可用族
MONO_FONTS = ["SF Mono", "Menlo", "Consolas", "Courier New"]

TEXT_COLOR = QColor("#2a2a2a")
INDEX_COLOR = QColor("#596670")
LEADER_COLOR = QColor("#9eaab8")

# 选中 / 搜索高亮（seqviz Selection / search 样式）
SELECTION_FILL = QColor(222, 246, 255, 120)
SELECTION_BORDER = QColor(100, 150, 200)
SEARCH_FILL = QColor(255, 251, 7, 64)


@dataclass(frozen=True)
class ViewerPalette:
    """视图配色方案（明/暗两套）"""

    background: QColor
    text: QColor
    index: QColor
    leader: QColor
    complement: QColor
    selection_fill: QColor
    selection_border: QColor
    selected_pen: QColor
    cut_site_ribbon: QColor
    cut_site_ribbon_border: QColor
    cut_site_marker: QColor
    cut_site_marker_hover: QColor
    cut_site_active: QColor


LIGHT_PALETTE = ViewerPalette(
    background=QColor("#ffffff"),
    text=QColor("#2a2a2a"),
    index=QColor("#596670"),
    leader=QColor("#9eaab8"),
    complement=QColor("#576578"),
    selection_fill=SELECTION_FILL,
    selection_border=SELECTION_BORDER,
    selected_pen=QColor("#333333"),
    cut_site_ribbon=QColor(144, 177, 205, 110),
    cut_site_ribbon_border=QColor("#66829d"),
    cut_site_marker=QColor("#386a8c"),
    cut_site_marker_hover=QColor("#0b84f3"),
    cut_site_active=QColor("#d97706"),
)

DARK_PALETTE = ViewerPalette(
    background=QColor("#232629"),
    text=QColor("#e6e6e6"),
    index=QColor("#9aa0a6"),
    leader=QColor("#6f7a86"),
    complement=QColor("#bcc9d4"),
    selection_fill=QColor(120, 150, 180, 120),
    selection_border=QColor(160, 190, 220),
    selected_pen=QColor("#d9e2ec"),
    cut_site_ribbon=QColor(90, 130, 160, 125),
    cut_site_ribbon_border=QColor("#7fa7c4"),
    cut_site_marker=QColor("#9bc6e5"),
    cut_site_marker_hover=QColor("#72b7f2"),
    cut_site_active=QColor("#f6ad55"),
)


def viewer_palette(dark: bool = False) -> ViewerPalette:
    return DARK_PALETTE if dark else LIGHT_PALETTE


def selected_pen(dark: bool = False) -> QPen:
    """返回与当前视图调色板匹配的选中特征轮廓画笔。"""
    return QPen(
        viewer_palette(dark).selected_pen,
        3,
        Qt.PenStyle.SolidLine,
        Qt.PenCapStyle.FlatCap,
    )


_mono_family: str | None = None


def _pick_mono_family() -> str:
    """按平台可用性选择等宽字体（结果缓存）"""
    global _mono_family
    if _mono_family is None:
        families = set(QFontDatabase.families())
        for name in MONO_FONTS:
            if name in families:
                _mono_family = name
                break
        else:
            _mono_family = MONO_FONTS[1]
    return _mono_family


def mono_font(size: int = 12) -> QFont:
    return QFont(_pick_mono_family(), size)


def label_font(size: int = 12, bold: bool = False) -> QFont:
    weight = QFont.Weight.DemiBold if bold else QFont.Weight.Normal
    return QFont("Helvetica", size, weight)


def darker_color(color_hex: str, factor: float = 0.5) -> QColor:
    """按比例加深颜色（factor=0.5 表示亮度减半，seqviz darkerColor）"""
    c = QColor(color_hex)
    h, s, v, a = c.getHsv()
    return QColor.fromHsv(h, s, max(0, round(v * (1 - factor))), a)


def valid_override(value):
    import re
    return isinstance(value, str) and re.fullmatch(r"#[0-9a-fA-F]{6}", value) is not None


def custom_color(feature):
    values = getattr(feature, "qualifiers", {}).get("sg_color")
    if isinstance(values, (list, tuple)):
        values = values[0] if values else None
    if valid_override(values):
        return values.lower()
    return None


def feature_color(feature) -> str:
    return custom_color(feature) or original_color(feature)


def original_color(feature) -> str:
    """Read explicit color qualifiers and the local .dna reader's color note."""
    qualifiers = getattr(feature, "qualifiers", {}) or {}
    for key in ("color", "colour", "ApEinfo_fwdcolor", "note"):
        values = qualifiers.get(key, ())
        for value in values if isinstance(values, (list, tuple)) else [values]:
            text = str(value).strip()
            if key == "note":
                if not text.lower().startswith("color:"):
                    continue
                text = text[6:].strip()
            color = QColor(text)
            if color.isValid() and color.alpha():
                return color.name()
    fallback = {"CDS": "#52b9aa", "promoter": "#efa763", "rep_origin": "#f1cd62",
                "terminator": "#ed8e92", "primer_bind": "#bea1eb"}
    return fallback.get(feature.type, FEATURE_COLORS.get(feature.type, QColor("#98c9e5")).name())


def contrasting_text(fill: str) -> QColor:
    """Use the higher-contrast of black and white against a solid fill."""
    def linear(c):
        return c / 12.92 if c <= .04045 else ((c + .055) / 1.055) ** 2.4
    r, g, b, _ = QColor(fill).getRgbF()
    light = .2126 * linear(r) + .7152 * linear(g) + .0722 * linear(b)
    return QColor("#000000" if light > .179 else "#ffffff")


def workspace_style(dark: bool) -> str:
    """Scope the chrome to the main workspace. Keep dialogs and data tracks independent."""
    bg, panel, ink, edge, accent, tint = (
        ("#20262d", "#29323b", "#e3edf4", "#41515e", "#61dbc2", "#184b48")
        if dark else ("#f4f7f8", "#ffffff", "#1d3442", "#d8e1e6", "#006d60", "#def4ef"))
    return f"""
    QToolBar#workspaceBar {{background:{panel}; spacing:4px; padding:4px 10px;
                           border:0; border-bottom:1px solid {edge};}}
    QToolBar#workspaceBar QToolButton, QWidget#mapControls QToolButton {{
        min-height:28px; min-width:28px; padding:0 7px; border:0; border-radius:5px; color:{ink};}}
    QToolBar#workspaceBar QToolButton:checked, QWidget#mapControls QToolButton:checked,
    QToolBar#workspaceBar QToolButton:hover, QWidget#mapControls QToolButton:hover {{
        background:{tint}; color:{accent};}}
    QToolBar#workspaceBar QToolButton:disabled {{color:#87929d;}}
    QWidget#workspace, QWidget#mapControls, QWidget#welcome {{background:{bg};}}
    QTabWidget#views::pane {{border:0; border-top:1px solid {edge}; background:{panel};}}
    QTabBar#viewTabs::tab, QTabBar#documentTabs::tab {{
        background:{bg}; border:0; min-height:30px; padding:0 14px; color:{ink};
        border-bottom:2px solid transparent;}}
    QTabBar#viewTabs::tab:selected, QTabBar#documentTabs::tab:selected {{
        background:{panel}; border-bottom:2px solid {accent}; color:{accent}; font-weight:600;}}
    QWidget#featureBrowser, QWidget#featureBrowser QTableView {{
        background:{panel}; alternate-background-color:{bg}; color:{ink};
        selection-background-color:{tint}; selection-color:{accent}; border:0;}}
    QWidget#featureBrowser QHeaderView::section {{background:{bg}; color:{ink};
        border:0; border-bottom:1px solid {edge}; padding:7px;}}
    QWidget#welcome QLabel, QWidget#featureBrowser QLabel {{color:{ink};}}
    QLabel#documentSummary {{font-size:15px; font-weight:600; padding:4px;}}
    QLabel#appName {{font-size:34px; font-weight:700;}}
    QWidget#welcome QPushButton, QWidget#featureBrowser QPushButton, QWidget#featureBrowser QLineEdit {{
        min-height:30px; padding:2px 12px; color:{ink}; background:{panel};
        border:1px solid {edge}; border-radius:6px;}}
    QWidget#welcome QPushButton#recentFile {{text-align:left; border-color:transparent;}}
    QWidget#welcome QPushButton:hover, QWidget#featureBrowser QPushButton:hover,
    QWidget#featureBrowser QPushButton:checked {{background:{tint}; color:{accent};}}
    QWidget#welcome QPushButton#primaryAction {{background:#007564; color:white; border:1px solid #007564;}}
    QWidget#featureBrowser QPushButton:disabled {{color:#89949e;}}
    QWidget#welcome QPushButton:focus, QWidget#featureBrowser QLineEdit:focus,
    QWidget#featureBrowser QPushButton:focus, QToolBar#workspaceBar QToolButton:focus,
    QWidget#mapControls QToolButton:focus {{border:1px solid {accent};}}
    """
