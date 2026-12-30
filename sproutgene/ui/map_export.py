"""完整图谱的独立绘制快照和原子文件导出；不读取视口变换。"""
from dataclasses import dataclass
import math
from pathlib import Path

from PySide6.QtCore import QIODevice, QRectF, QSaveFile, QSize, QSizeF, Qt
from PySide6.QtGui import (
    QColor, QImage, QPageLayout, QPageSize, QPainter,
    QPainterPath, QPdfWriter, QPen, QTextLayout,
)
from PySide6.QtWidgets import QGraphicsPathItem, QGraphicsSimpleTextItem
from PySide6.QtSvg import QSvgGenerator

from sproutgene.ui.plasmid_view import PlasmidView


@dataclass(frozen=True)
class MapExportOptions:
    format: str = "svg"
    png_long_edge: int = 2400
    png_dpi: int = 300

    def validate(self):
        if self.format not in {"svg", "pdf", "png"}:
            raise ValueError("仅支持 SVG、PDF、PNG 图谱导出")
        if (type(self.png_long_edge) is not int or not 600 <= self.png_long_edge <= 6000
                or type(self.png_dpi) is not int or not 72 <= self.png_dpi <= 600):
            raise ValueError("PNG 长边需为 600–6000 px，分辨率需为 72–600 dpi")


def export_snapshot(view: PlasmidView) -> PlasmidView:
    """独立浅色图谱，继承显示过滤；不包含选区、搜索、悬停或旋转。"""
    if not view._last or view._last[0] <= 0:
        raise ValueError("请先打开含序列的文档")
    clone = PlasmidView(expand_outer_labels=True)
    clone.set_display_options(view.display_options)
    clone.set_hidden_feature_types(view._hidden_feature_types)
    clone.set_selected_enzyme_names(view._selected_enzyme_names)
    clone.set_plasmid(*view._last)
    return clone


def output_size(rect: QRectF, long_edge: int) -> QSize:
    factor = long_edge / max(rect.width(), rect.height())
    return QSize(max(1, round(rect.width() * factor)),
                 max(1, round(rect.height() * factor)))


def _outline_text(scene):
    # SVG 字体不随文件嵌入；将文字转换为矢量轮廓，让中文跨机器一致。
    for item in list(scene.items()):
        if not isinstance(item, QGraphicsSimpleTextItem):
            continue
        path = QPainterPath()
        layout = QTextLayout(item.text(), item.font())
        layout.beginLayout()
        line = layout.createLine()
        layout.endLayout()
        path.addText(0, line.ascent(), item.font(), item.text())
        replacement = QGraphicsPathItem(path)
        replacement.setBrush(item.brush())
        replacement.setPen(QPen(Qt.PenStyle.NoPen))
        replacement.setPos(item.pos())
        replacement.setTransform(item.transform())
        replacement.setTransformOriginPoint(item.transformOriginPoint())
        replacement.setRotation(item.rotation())
        replacement.setScale(item.scale())
        replacement.setOpacity(item.opacity())
        replacement.setZValue(item.zValue())
        scene.removeItem(item)
        scene.addItem(replacement)


def _paint(scene, device, target, source):
    painter = QPainter()
    if not painter.begin(device):
        raise OSError("无法初始化图谱输出设备")
    try:
        painter.setRenderHints(QPainter.RenderHint.Antialiasing |
                               QPainter.RenderHint.TextAntialiasing)
        painter.fillRect(target, QColor("white"))
        scene.render(painter, target, source, Qt.AspectRatioMode.KeepAspectRatio)
    finally:
        ended = painter.end()
    if not ended:
        raise OSError("图谱输出未能完成")


def export_map(view: PlasmidView, path, options=MapExportOptions()) -> dict:
    options.validate()
    path = Path(path)
    if path.suffix.lower() != "." + options.format:
        raise ValueError("文件扩展名与所选导出格式不一致")
    clone = export_snapshot(view)
    try:
        scene = clone.scene()
        source = scene.sceneRect()
        return write_scene(scene, source, str(view._last[3]), path, options,
                           clone.display_stats, len(clone._label_groups))
    finally:
        clone.close()
        clone.deleteLater()



def write_scene(scene, source, title, path, options, display, expanded_labels):
    """Shared writer for detached plasmid and linear scenes."""
    if options.format == "svg":
        _outline_text(scene)
        # 字体实际轮廓可能略超出原文字框；保留完整留白，避免裁字。
        source = source.united(scene.itemsBoundingRect().adjusted(-12, -12, 12, 12))
    if not all(math.isfinite(n) and n > 0 for n in (source.width(), source.height())):
        raise ValueError("图谱范围无效")
    dimensions = (output_size(source, options.png_long_edge) if options.format == "png"
                  else QSize(math.ceil(source.width()), math.ceil(source.height())))
    target = QRectF(0, 0, dimensions.width(), dimensions.height())
    output = QSaveFile(str(path))
    if not output.open(QIODevice.OpenModeFlag.WriteOnly):
        raise OSError(output.errorString())
    try:
        if options.format == "png":
            image = QImage(dimensions, QImage.Format.Format_RGB32)
            if image.isNull():
                raise OSError("图像分配失败，请降低 PNG 像素尺寸")
            image.fill(QColor("white"))
            image.setDotsPerMeterX(round(options.png_dpi / 0.0254))
            image.setDotsPerMeterY(round(options.png_dpi / 0.0254))
            _paint(scene, image, target, source)
            if not image.save(output, "PNG"):
                raise OSError("PNG 写入失败")
        elif options.format == "svg":
            device = QSvgGenerator()
            device.setOutputDevice(output)
            device.setResolution(96)
            device.setSize(dimensions)
            device.setViewBox(target)
            device.setTitle(title or "SproutGene 图谱")
            device.setDescription("SproutGene 完整图谱；当前显示过滤；文字为矢量轮廓。")
            _paint(scene, device, target, source)
            del device
        else:
            device = QPdfWriter(output)
            device.setResolution(96)
            device.setTitle(title or "SproutGene 图谱")
            device.setCreator("SproutGene")
            device.setPageSize(QPageSize(QSizeF(dimensions.width() * 25.4 / 96,
                                                dimensions.height() * 25.4 / 96),
                                         QPageSize.Unit.Millimeter, "完整图谱",
                                         QPageSize.SizeMatchPolicy.ExactMatch))
            layout = device.pageLayout()
            layout.setMode(QPageLayout.Mode.FullPageMode)
            device.setPageLayout(layout)
            _paint(scene, device, QRectF(0, 0, device.width(), device.height()), source)
            del device
        if not output.commit():
            raise OSError(output.errorString())
    except BaseException:
        output.cancelWriting()
        raise
    return {"path": str(path), "format": options.format,
            "width": dimensions.width(), "height": dimensions.height(),
            "png_dpi": options.png_dpi if options.format == "png" else None,
            "display": display, "expanded_labels": expanded_labels}
