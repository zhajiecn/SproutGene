"""Inspect and select an independent local Primer3 engine directory."""
from __future__ import annotations

import json
from pathlib import Path

from PySide6.QtCore import QTimer, Slot
from PySide6.QtWidgets import (
    QDialog, QDialogButtonBox, QFileDialog, QHBoxLayout, QLabel,
    QLineEdit, QPlainTextEdit, QProgressBar, QPushButton, QVBoxLayout,
)

from sproutgene.ui.primer3_worker import Primer3Worker
from sproutgene.utils import settings


class Primer3EngineDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Primer3 本地计算引擎")
        self.resize(650, 420)
        self._worker = None
        self._closing = False
        self._validated_directory = None
        self._validation = None
        layout = QVBoxLayout(self)
        text = QLabel("引物设计与 DNA 选区 Tm 在本机计算。外部目录须包含经过检测的引擎与参数文件。")
        text.setWordWrap(True)
        layout.addWidget(text)
        row = QHBoxLayout()
        row.addWidget(QLabel("引擎目录："))
        self._directory = QLineEdit(settings.get_primer3_engine_directory())
        self._directory.setPlaceholderText("留空使用应用随附的内置引擎")
        self._directory.textChanged.connect(self._path_changed)
        row.addWidget(self._directory, 1)
        self._browse = QPushButton("选择…")
        self._browse.clicked.connect(self._browse_directory)
        row.addWidget(self._browse)
        layout.addLayout(row)
        controls = QHBoxLayout()
        self._probe = QPushButton("检测引擎")
        self._probe.clicked.connect(self._start_probe)
        controls.addWidget(self._probe)
        self._builtin = QPushButton("恢复内置配置")
        self._builtin.clicked.connect(self._restore_builtin)
        controls.addWidget(self._builtin)
        self._cancel = QPushButton("取消检测")
        self._cancel.setEnabled(False)
        self._cancel.clicked.connect(self.cancel)
        controls.addWidget(self._cancel)
        controls.addStretch()
        layout.addLayout(controls)
        self._status = QLabel("尚未检测；检测通过后可保存配置")
        self._status.setWordWrap(True)
        layout.addWidget(self._status)
        self._progress = QProgressBar()
        self._progress.setTextVisible(False)
        self._progress.setRange(0, 1)
        self._progress.setValue(0)
        layout.addWidget(self._progress)
        self._details = QPlainTextEdit()
        self._details.setReadOnly(True)
        layout.addWidget(self._details, 1)
        self._buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Save | QDialogButtonBox.StandardButton.Cancel)
        self._buttons.accepted.connect(self.accept)
        self._buttons.rejected.connect(self.reject)
        self._buttons.button(QDialogButtonBox.StandardButton.Save).setEnabled(False)
        layout.addWidget(self._buttons)

    @property
    def running(self):
        return self._worker is not None

    def _browse_directory(self):
        path = QFileDialog.getExistingDirectory(self, "选择 Primer3 引擎目录", self._directory.text())
        if path:
            self._directory.setText(path)

    def _restore_builtin(self):
        self._directory.clear()
        self._start_probe()

    def _path_changed(self):
        self._validated_directory = None
        self._validation = None
        self._buttons.button(QDialogButtonBox.StandardButton.Save).setEnabled(False)
        self._details.clear()
        if self.running:
            self.cancel()
        else:
            self._status.setText("配置已变更，请重新检测")

    def _set_busy(self, busy):
        for control in (self._probe, self._browse, self._builtin):
            control.setEnabled(not busy)
        self._cancel.setEnabled(busy)
        self._progress.setRange(0, 0 if busy else 1)

    def _start_probe(self):
        if self.running:
            return
        directory = self._directory.text().strip()
        if directory:
            directory = str(Path(directory).expanduser().resolve())
            self._directory.setText(directory)
        self._validated_directory = None
        self._validation = None
        self._buttons.button(QDialogButtonBox.StandardButton.Save).setEnabled(False)
        self._status.setText("正在检查引擎…")
        self._details.clear()
        def operation(token, progress):
            from sproutgene.core.primer3_engine import (
                EngineConfig, Primer3EngineError, bundled_engine_config, inspect_engine, probe_engine,
            )
            progress("正在检测版本、引物设计、Tm 与参数文件…")
            config = EngineConfig(directory) if directory else bundled_engine_config()
            report = dict(probe_engine(config, cancellation_token=token))
            token.raise_if_cancelled()
            try:
                bundled = inspect_engine(bundled_engine_config())
                report["matches_release_build"] = (
                    report.get("manifest_sha256") == bundled.manifest_sha256
                    and report.get("build_id") == bundled.build_id
                    and report.get("parameter_sha256") == bundled.parameter_sha256)
                report["release_build_id"] = bundled.build_id
                report["release_manifest_sha256"] = bundled.manifest_sha256
            except Primer3EngineError as exc:
                report["matches_release_build"] = None
                report["release_build_comparison_reason"] = str(exc)
            token.raise_if_cancelled()
            return report
        worker = Primer3Worker(operation, context=directory, parent=self)
        self._worker = worker
        worker.phase.connect(self._phase)
        worker.finished.connect(self._finished)
        self._set_busy(True)
        worker.start()

    @Slot(str)
    def _phase(self, text):
        if not self._closing and self._worker is self.sender() and not self._worker.token.is_cancelled:
            self._status.setText(text)

    @Slot()
    def _finished(self):
        worker = self.sender()
        if worker is self._worker:
            self._finalize(worker)

    def _finalize(self, worker):
        if worker is not self._worker:
            return
        if not worker.wait(0):
            QTimer.singleShot(1, self, lambda: self._finalize(worker))
            return
        self._worker = None
        self._set_busy(False)
        if self._closing:
            worker.deleteLater()
            super().reject()
            return
        if worker.cancelled or worker.token.is_cancelled:
            self._status.setText("检测已取消；配置未保存")
        elif worker.error is not None:
            self._status.setText(f"检测失败：{worker.error}；配置未保存")
        elif worker.context != self._directory.text().strip():
            self._status.setText("配置已变化，检测结果失效")
        else:
            self._validated_directory = worker.context
            self._validation = worker.result
            match = worker.result.get("matches_release_build")
            self._status.setText(
                "检测通过；与随附验收构建一致，可保存配置" if match is True else
                "基本计算检测通过；外部构建与随附验收版本不同，可保存配置" if match is False else
                "基本计算检测通过；无法核对随附验收构建，可保存配置")
            self._details.setPlainText(json.dumps(worker.result, ensure_ascii=False, indent=2, default=str))
            self._buttons.button(QDialogButtonBox.StandardButton.Save).setEnabled(True)
        worker.deleteLater()

    def cancel(self):
        if self.running:
            self._worker.cancel()
            self._cancel.setEnabled(False)
            self._status.setText("正在取消检测…")

    def accept(self):
        directory = self._directory.text().strip()
        if self.running or self._validated_directory != directory or self._validation is None:
            return
        settings.set_primer3_engine_directory(directory)
        super().accept()

    def _defer_close(self):
        if not self.running:
            return False
        self._closing = True
        self.cancel()
        return True

    def reject(self):
        if not self._defer_close():
            super().reject()

    def done(self, result):
        if not self._defer_close():
            super().done(result)

    def closeEvent(self, event):
        if self._defer_close():
            event.ignore()
        else:
            super().closeEvent(event)
