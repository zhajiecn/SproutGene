"""图谱导出设置：矢量格式和 PNG 像素/DPI。"""
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox, QDialog, QDialogButtonBox, QFormLayout, QLabel, QSpinBox, QVBoxLayout,
)
from sproutgene.ui.map_export import MapExportOptions, output_size


class MapExportDialog(QDialog):
    def __init__(self, bounds, stats, parent=None):
        super().__init__(parent)
        self.setWindowTitle("导出完整图谱")
        self.resize(500, 290)
        self._bounds = bounds
        layout = QVBoxLayout(self)
        note = QLabel("导出完整图谱，使用当前特征和酶切显示过滤。\n"
                      "统一白底；外置标签展开。选区、检索高亮和视图缩放/旋转不导出。")
        note.setWordWrap(True)
        layout.addWidget(note)
        form = QFormLayout()
        self._format = QComboBox()
        for label, value in (("SVG（矢量，文字轮廓）", "svg"),
                             ("PDF（矢量，自动单页尺寸）", "pdf"), ("PNG（图像）", "png")):
            self._format.addItem(label, value)
        self._long_edge = QSpinBox()
        self._long_edge.setRange(600, 6000)
        self._long_edge.setValue(2400)
        self._long_edge.setSuffix(" px")
        self._long_edge.setKeyboardTracking(False)
        self._dpi = QSpinBox()
        self._dpi.setRange(72, 600)
        self._dpi.setValue(300)
        self._dpi.setSuffix(" dpi")
        self._dpi.setKeyboardTracking(False)
        form.addRow("导出格式", self._format)
        form.addRow("PNG 长边像素", self._long_edge)
        form.addRow("PNG 打印分辨率", self._dpi)
        layout.addLayout(form)
        self._summary = QLabel()
        self._summary.setTextFormat(Qt.TextFormat.PlainText)
        self._summary.setWordWrap(True)
        layout.addWidget(self._summary)
        layout.addWidget(QLabel(f"当前可见特征：{stats['feature_visible']}/{stats['feature_total']}；"
                               f"可见酶切位点：{stats['cut_site_visible']}/{stats['cut_site_total']}"))
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok |
                                  QDialogButtonBox.StandardButton.Cancel)
        buttons.button(QDialogButtonBox.StandardButton.Ok).setText("选择保存位置…")
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self._format.currentIndexChanged.connect(self._refresh)
        self._long_edge.valueChanged.connect(self._refresh)
        self._dpi.valueChanged.connect(self._refresh)
        self._refresh()

    def options(self):
        return MapExportOptions(self._format.currentData(), self._long_edge.value(), self._dpi.value())

    def _refresh(self):
        png = self._format.currentData() == "png"
        self._long_edge.setEnabled(png)
        self._dpi.setEnabled(png)
        size = output_size(self._bounds, self._long_edge.value())
        self._summary.setText(
            f"PNG 输出 {size.width()} × {size.height()} px；{self._dpi.value()} dpi。\n"
            "增加像素尺寸才会增加细节；DPI 只控制打印尺寸。" if png else
            ("SVG 保留矢量线条；文字转换为轮廓，跨机器无需相同字体。" if
             self._format.currentData() == "svg" else "PDF 保留矢量线条和文字，按全部内容生成一页。"))
