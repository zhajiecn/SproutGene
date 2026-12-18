"""序列等长度替换对话框。"""

from PySide6.QtWidgets import (
    QDialog, QDialogButtonBox, QFormLayout, QLabel, QPlainTextEdit,
    QVBoxLayout,
)


class SequenceEditDialog(QDialog):
    """显示选区并收集替换 DNA；校验由核心函数统一完成。"""

    def __init__(self, start: int, end: int, original: str, parent=None):
        super().__init__(parent)
        self.setWindowTitle("替换选中序列")
        self.setMinimumWidth(460)

        layout = QVBoxLayout(self)
        form = QFormLayout()
        form.addRow("位置:", QLabel(f"{start + 1:,}–{end:,}（1-based）"))
        form.addRow("长度:", QLabel(f"{end - start:,} bp（仅允许等长度替换）"))
        layout.addLayout(form)

        layout.addWidget(QLabel("替换序列（A/T/C/G，可换行）:"))
        self._sequence_input = QPlainTextEdit(original)
        self._sequence_input.setPlaceholderText("输入等长度 DNA 序列")
        self._sequence_input.setMinimumHeight(120)
        layout.addWidget(self._sequence_input)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def replacement_text(self) -> str:
        return self._sequence_input.toPlainText()
