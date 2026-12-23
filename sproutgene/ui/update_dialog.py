"""One Chinese update panel shared by all project windows."""
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (QCheckBox, QDialog, QHBoxLayout, QLabel,
                               QPlainTextEdit, QProgressBar, QPushButton, QVBoxLayout)


class UpdateDialog(QDialog):
    chosen = Signal(str)

    def __init__(self):
        super().__init__()
        self.setWindowTitle("SproutGene 软件更新")
        self.setMinimumWidth(424)
        self.setObjectName("softwareUpdate")
        outer = QVBoxLayout(self)
        outer.setContentsMargins(24, 22, 24, 20)
        outer.setSpacing(14)
        self.headline = QLabel()
        self.message = QLabel()
        for label in (self.headline, self.message):
            label.setTextFormat(Qt.TextFormat.PlainText)
            label.setWordWrap(True)
            outer.addWidget(label)
        font = self.headline.font()
        font.setBold(True)
        font.setPointSizeF(max(16, font.pointSizeF() + 3))
        self.headline.setFont(font)
        self.notes = QPlainTextEdit()
        self.notes.setReadOnly(True)
        self.notes.setMaximumHeight(154)
        self.notes.setAccessibleName("更新内容或待保存项目")
        self.auto = QCheckBox("每天自动检查更新")
        self.bar = QProgressBar()
        self.bar.setAccessibleName("更新下载进度")
        for widget in (self.notes, self.auto, self.bar):
            outer.addWidget(widget)
        buttons = QHBoxLayout()
        buttons.addStretch()
        self.buttons = {}
        for key, title in (("history","版本历史"), ("skip","跳过此版本"), ("later","稍后提醒"),
                           ("cancel","取消更新"), ("close","关闭"), ("check","立即检查"),
                           ("retry","重试"), ("apply","确定"), ("download","下载并安装"),
                           ("save","保存并继续"), ("install","安装并重新启动")):
            btn = QPushButton(title)
            btn.setObjectName("update_" + key)
            btn.setAutoDefault(False)
            btn.clicked.connect(lambda checked=False, k=key: self.chosen.emit(k))
            self.buttons[key] = btn
            buttons.addWidget(btn)
        outer.addLayout(buttons)
        self.page = ""

    def present(self, page, title, text, actions, *, notes="", auto=None, progress=False, modal=False):
        if self.isVisible() and self.isModal() != modal:
            self.hide()
        self.setModal(modal)
        self.page = page
        self.headline.setText(title)
        self.message.setText(text)
        self.notes.setPlainText(notes)
        self.notes.setVisible(bool(notes))
        self.auto.setVisible(auto is not None)
        if auto is not None:
            self.auto.setChecked(auto)
        self.bar.setVisible(progress)
        self.bar.setRange(0, 0)
        for name, button in self.buttons.items():
            button.setVisible(name in actions)
            button.setDefault(name in actions and name in ("apply", "close", "later", "cancel"))
        self.resize(465, self.minimumSizeHint().height() + (110 if notes else 0))
        self.show()
        self.raise_()
        self.activateWindow()

    def reject(self):
        self.chosen.emit("escape")

    def closeEvent(self, event):
        event.ignore()
        self.reject()
