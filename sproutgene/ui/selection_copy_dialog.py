"""G2：按坐标选择及可预览的翻译复制对话框。"""
from Bio.Data import CodonTable
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QApplication, QComboBox, QDialog, QDialogButtonBox, QFormLayout,
    QLabel, QPlainTextEdit, QPushButton, QSpinBox, QVBoxLayout,
)

from sproutgene.core.selection_copy import (
    selection_from_coordinates, translate_cds, translate_selection,
)


class CoordinateSelectionDialog(QDialog):
    def __init__(self, sequence, *, circular, current=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("按坐标建立选区")
        self._sequence, self._circular = sequence, circular
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel(
            f"{'环状' if circular else '线性'}序列，共 {len(sequence):,} bp。坐标从 1 开始，包含起止碱基。\n"
            + ("起点大于终点表示跨越原点；起止相同表示一个碱基。" if circular
               else "起点不能大于终点；起止相同表示一个碱基。")
        ))
        form = QFormLayout()
        self._start, self._end = QSpinBox(), QSpinBox()
        for spin in (self._start, self._end):
            spin.setRange(1, len(sequence))
            spin.setKeyboardTracking(False)
        self._start.setValue(current.start + 1 if current else 1)
        self._end.setValue((current.end - 1) % len(sequence) + 1 if current else len(sequence))
        form.addRow("起点（1-based）", self._start)
        form.addRow("终点（包含）", self._end)
        layout.addLayout(form)
        self._preview = QLabel()
        self._preview.setWordWrap(True)
        layout.addWidget(self._preview)
        self._buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok |
                                        QDialogButtonBox.StandardButton.Cancel)
        self._buttons.button(QDialogButtonBox.StandardButton.Ok).setText("建立选区")
        self._buttons.accepted.connect(self.accept)
        self._buttons.rejected.connect(self.reject)
        layout.addWidget(self._buttons)
        self._start.valueChanged.connect(self._refresh)
        self._end.valueChanged.connect(self._refresh)
        self._refresh()

    def selection(self):
        return selection_from_coordinates(self._sequence, self._start.value(), self._end.value(),
                                          circular=self._circular)

    def _refresh(self):
        try:
            selection = self.selection()
            self._preview.setText(f"选区 {selection.coordinate_preview}；{selection.length:,} bp")
            valid = True
        except ValueError as exc:
            self._preview.setText(str(exc))
            valid = False
        self._buttons.button(QDialogButtonBox.StandardButton.Ok).setEnabled(valid)


class TranslationCopyDialog(QDialog):
    """固定选区/特征快照；所有结果只读，复制前显示计算条件及限制。"""
    def __init__(self, sequence, *, selection=None, feature=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("翻译并复制氨基酸")
        self.resize(640, 430)
        self._sequence, self._selection, self._feature = sequence, selection, feature
        self.result = None
        layout = QVBoxLayout(self)
        form = QFormLayout()
        self._source = QComboBox()
        self._source.addItem("当前 DNA 选区", "selection")
        self._source.addItem("已选 CDS（完整注释区间）", "cds")
        self._source.model().item(0).setEnabled(selection is not None)
        self._source.model().item(1).setEnabled(feature is not None)
        self._source.setCurrentIndex(1 if feature is not None else 0)
        self._frame = QComboBox()
        for frame in (1, 2, 3, -1, -2, -3):
            self._frame.addItem(f"{frame:+d}（{'正向' if frame > 0 else '反向互补'}，5′ 端偏移 {abs(frame)-1}）", frame)
        self._table = QComboBox()
        for table_id, table in sorted(CodonTable.unambiguous_dna_by_id.items()):
            self._table.addItem(f"{table_id}：{table.names[0]}", table_id)
        self._selection_table = 1
        form.addRow("翻译来源", self._source)
        form.addRow("选区阅读框", self._frame)
        form.addRow("遗传密码表", self._table)
        layout.addLayout(form)
        note = QLabel("选区阅读框相对于选区各自的 5′ 端；CDS 使用完整分段、链方向、codon_start 和 transl_table。\n终止密码子保留为 *，无法确定的氨基酸为 X；末端不足三联体会明确提示。")
        note.setWordWrap(True)
        layout.addWidget(note)
        self._summary = QLabel()
        self._summary.setWordWrap(True)
        self._summary.setTextFormat(Qt.TextFormat.PlainText)
        layout.addWidget(self._summary)
        self._preview = QPlainTextEdit()
        self._preview.setReadOnly(True)
        layout.addWidget(self._preview, 1)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(self.reject)
        self._copy = QPushButton("复制氨基酸（纯序列）")
        buttons.addButton(self._copy, QDialogButtonBox.ButtonRole.ActionRole)
        self._copy.clicked.connect(self._copy_result)
        layout.addWidget(buttons)
        self._source.currentIndexChanged.connect(self._refresh)
        self._frame.currentIndexChanged.connect(self._refresh)
        self._table.currentIndexChanged.connect(self._refresh)
        self._refresh()

    def _refresh(self):
        cds = self._source.currentData() == "cds"
        self._frame.setEnabled(not cds)
        self._table.setEnabled(not cds)
        try:
            if cds:
                result = translate_cds(self._sequence, self._feature)
                index = self._table.findData(result.table)
                self._table.blockSignals(True)
                self._table.setCurrentIndex(index)
                self._table.blockSignals(False)
            else:
                # 从 CDS 切回选区时恢复该选区最后使用的密码表。
                if self.sender() is self._table:
                    self._selection_table = self._table.currentData()
                self._table.blockSignals(True)
                self._table.setCurrentIndex(self._table.findData(self._selection_table))
                self._table.blockSignals(False)
                result = translate_selection(self._selection, self._frame.currentData(), self._selection_table)
            self.result = result
            self._summary.setText(f"{result.description}；密码表 {result.table}；{len(result.amino_acids):,} aa\n"
                                  + "；".join(result.notices))
            self._preview.setPlainText(result.amino_acids)
            self._copy.setEnabled(True)
            self._copy.setText("复制氨基酸（纯序列）")
        except (ValueError, TypeError, AttributeError) as exc:
            self.result = None
            self._summary.setText(f"无法翻译：{exc}")
            self._preview.clear()
            self._copy.setEnabled(False)

    def _copy_result(self):
        if self.result:
            QApplication.clipboard().setText(self.result.amino_acids)
            self._copy.setText("已复制氨基酸")
