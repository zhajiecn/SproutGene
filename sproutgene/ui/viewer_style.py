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
INDEX_COLOR = QColor("#73777d")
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
    index=QColor("#73777d"),
    leader=QColor("#9eaab8"),
    complement=QColor("#888888"),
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
    complement=QColor("#7f8c8d"),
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
