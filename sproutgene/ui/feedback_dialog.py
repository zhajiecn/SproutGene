"""Local, user-previewed diagnostics with a strict metadata allowlist."""
from __future__ import annotations
import json
import platform
import sys

import Bio
from PySide6 import __version__ as PYSIDE_VERSION
from PySide6.QtCore import QIODevice, QSaveFile, qVersion
from PySide6.QtWidgets import (
    QApplication, QComboBox, QDialog, QFileDialog, QHBoxLayout, QLabel,
    QMessageBox, QPlainTextEdit, QPushButton, QVBoxLayout,
)
import sproutgene
from sproutgene.ui.help_center import default_output_path

ERROR_CATEGORIES = {
    "none": "未登记错误", "document_open_failed": "文件打开失败",
    "document_save_failed": "文件保存/导出失败", "map_export_failed": "图谱导出失败",
    "example_copy_failed": "示例复制失败",
}


def diagnostic_summary(error_category="none", description=""):
    """No document, path, environment-variable, traceback or history input is accepted."""
    app = QApplication.instance()
    guard = app.property("sproutgene_accessibility_guard") if app else None
    if guard not in {"installed", "already_installed", "not_needed", "failed"}:
        guard = "not_reported"
    return {
        "schema": "sproutgene.feedback.v1",
        "application": {"name": "SproutGene", "version": sproutgene.__version__,
                        "packaged": bool(getattr(sys, "frozen", False))},
        "environment": {"os": platform.system(), "os_version": platform.mac_ver()[0] if sys.platform == "darwin" else platform.release(),
                        "architecture": platform.machine(), "python": platform.python_version(),
                        "qt_runtime": qVersion(), "pyside6": PYSIDE_VERSION,
                        "biopython": Bio.__version__, "accessibility_guard": guard},
        "error_category": error_category if error_category in ERROR_CATEGORIES else "none",
        "user_description": description[:4000],
        "collection": "allowlisted_metadata_only; no automatic upload",
    }


def save_summary(path, text):
    output = QSaveFile(str(path))
    if not output.open(QIODevice.OpenModeFlag.WriteOnly):
        raise OSError(output.errorString())
    data = text.encode("utf-8")
    if output.write(data) != len(data):
        output.cancelWriting()
        raise OSError("摘要写入不完整")
    if not output.commit():
        raise OSError(output.errorString())


class FeedbackDialog(QDialog):
    def __init__(self, parent=None, *, error_category="none", current_file=None):
        super().__init__(parent)
        self.setWindowTitle("反馈与诊断摘要（仅本地）")
        self.resize(760, 630)
        self._current_file = current_file
        root = QVBoxLayout(self)
        notice = QLabel("默认仅包含版本、系统环境和受控错误类别，不读取序列、项目名称、路径或操作历史。\n"
                        "请预览后复制或保存，自行决定是否分享；本窗口不会上传或发送反馈。")
        notice.setWordWrap(True)
        root.addWidget(notice)
        self.category = QComboBox()
        for key, label in ERROR_CATEGORIES.items():
            self.category.addItem(label, key)
        self.category.setCurrentIndex(max(0, self.category.findData(error_category)))
        root.addWidget(self.category)
        self.description = QPlainTextEdit()
        self.description.setPlaceholderText("可选：描述重现步骤。请勿填写序列、姓名或私密路径；此处原文将加入摘要。最多 4000 字。")
        self.description.setMaximumHeight(110)
        root.addWidget(self.description)
        self.preview = QPlainTextEdit()
        self.preview.setReadOnly(True)
        self.preview.setAccessibleName("诊断摘要预览")
        root.addWidget(self.preview, 1)
        self.status = QLabel("未发送；可预览后保存到本地。")
        root.addWidget(self.status)
        row = QHBoxLayout()
        copy = QPushButton("复制摘要")
        copy.clicked.connect(self.copy)
        save = QPushButton("保存摘要 JSON…")
        save.clicked.connect(self.save)
        close = QPushButton("关闭摘要")
        close.clicked.connect(self.reject)
        for button in (copy, save, close):
            row.addWidget(button)
        root.addLayout(row)
        self.category.currentIndexChanged.connect(self.refresh)
        self.description.textChanged.connect(self.refresh)
        self.refresh()

    def refresh(self):
        self.preview.setPlainText(json.dumps(diagnostic_summary(
            self.category.currentData(), self.description.toPlainText()), ensure_ascii=False, indent=2) + "\n")
        if len(self.description.toPlainText()) > 4000:
            self.status.setText("描述超过 4000 字；摘要仅包含前 4000 字，请核对预览。")
        else:
            self.status.setText("未发送；可预览后保存到本地。")

    def copy(self):
        QApplication.clipboard().setText(self.preview.toPlainText())
        self.status.setText("已复制预览中的摘要；未发送。")

    def save(self):
        from pathlib import Path
        path, _ = QFileDialog.getSaveFileName(self, "保存诊断摘要",
                                               default_output_path("SproutGene-feedback.json", self._current_file),
                                               "JSON (*.json)")
        if not path:
            return
        if not Path(path).suffix:
            path += ".json"
        if self._current_file and Path(path).resolve() == Path(self._current_file).resolve():
            QMessageBox.warning(self, "请选择其他文件", "诊断摘要不能覆盖当前项目。")
            return
        try:
            save_summary(path, self.preview.toPlainText())
        except OSError as exc:
            QMessageBox.warning(self, "摘要保存失败", str(exc))
            return
        self.status.setText("已保存预览中的摘要到本地；未发送。")
