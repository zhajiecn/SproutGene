"""A worker owns disk I/O; the GUI waits in Qt's responsive event loop.

The originating window is locked while saving. No timeout or forced QThread
termination can report failure while an atomic commit could still complete.
"""
import threading
import time
from PySide6.QtCore import Qt, QThread, QTimer, Signal, Slot
from PySide6.QtWidgets import QDialog, QLabel, QPushButton, QVBoxLayout, QProgressBar
from sproutgene.core.save_control import save_control, SaveCancelled


STAGES = {
    "serialize": "校验并序列化项目",
    "prepare": "创建同目录临时文件",
    "write": "写入临时文件",
    "sync": "同步临时文件到磁盘",
    "commit": "原子替换目标文件",
    "complete": "文件提交完成",
    "cleanup": "清理未提交的临时文件",
}


class SaveWorker(QThread):
    stage_changed = Signal(str)

    def __init__(self, operation, parent):
        super().__init__(parent)
        self.operation = operation
        self.cancel_event = threading.Event()
        self.committing = threading.Event()
        self.commit_lock = threading.Lock()
        self.error = None
        self.result = None

    def report(self, stage):
        if stage == "commit":
            with self.commit_lock:
                if self.cancel_event.is_set():
                    raise SaveCancelled("保存已取消，目标文件未提交")
                self.committing.set()
        self.stage_changed.emit(stage)

    def run(self):
        try:
            with save_control(self.report, self.cancel_event.is_set):
                self.result = self.operation()
        except Exception as exc:
            self.error = exc


class SaveTaskDialog(QDialog):
    def __init__(self, parent, filepath, operation):
        super().__init__(parent)
        self.setWindowTitle("正在保存项目")
        self.setWindowModality(Qt.WindowModality.WindowModal)
        self.resize(510, 190)
        self.stage = "serialize"
        self.stage_history = []
        self.started = time.monotonic()
        self._terminal = False
        layout = QVBoxLayout(self)
        path_label = QLabel(str(filepath))
        path_label.setWordWrap(True)
        layout.addWidget(path_label)
        self.stage_label = QLabel()
        self.stage_label.setWordWrap(True)
        layout.addWidget(self.stage_label)
        bar = QProgressBar()
        bar.setRange(0, 0)
        layout.addWidget(bar)
        self.detail = QLabel("保存期间当前窗口暂停编辑；其他窗口可继续查看。")
        self.detail.setWordWrap(True)
        layout.addWidget(self.detail)
        self.cancel_button = QPushButton("取消保存（提交前）")
        layout.addWidget(self.cancel_button)
        self.worker = SaveWorker(operation, self)
        self.worker.stage_changed.connect(self._stage_changed)
        self.worker.finished.connect(self._finished)
        self.cancel_button.clicked.connect(self.request_cancel)
        self.timer = QTimer(self)
        self.timer.setInterval(100)
        self.timer.timeout.connect(self._tick)
        self._tick()

    @Slot(str)
    def _stage_changed(self, stage):
        self.stage = stage
        self.stage_history.append((stage, time.monotonic() - self.started))
        if stage in ("commit", "complete"):
            self.cancel_button.setEnabled(False)
            self.detail.setText("已进入提交阶段，等待文件系统返回；不会提前报告成功或失败。")
        elif stage == "cleanup":
            self.cancel_button.setEnabled(False)
            self.detail.setText("正在清理未提交的临时文件；目标文件未提交，等待清理返回。")
        self._tick()

    def _tick(self):
        elapsed = time.monotonic() - self.started
        text = STAGES.get(self.stage, self.stage)
        self.stage_label.setText(f"保存阶段：{text} · 已等待 {elapsed:.1f} 秒")
        if elapsed >= 3 and not self.worker.cancel_event.is_set():
            self.detail.setText("文件操作仍在等待；界面事件循环保持运行。目标是否提交以最终返回为准。")

    def request_cancel(self):
        with self.worker.commit_lock:
            committing = self.worker.committing.is_set()
            if not committing:
                self.worker.cancel_event.set()
        self.cancel_button.setEnabled(False)
        if committing:
            return
        self.detail.setText("已请求取消；等待当前操作返回后停止，不会提交目标文件。")

    def reject(self):
        if self._terminal:
            super().reject()
        else:
            self.request_cancel()

    def closeEvent(self, event):
        if not self._terminal:
            self.request_cancel()
            event.ignore()
        else:
            super().closeEvent(event)

    @Slot()
    def _finished(self):
        if not self.worker.wait(0):
            QTimer.singleShot(1, self, self._finished)
            return
        self._terminal = True
        self.timer.stop()
        self.accept()

    def run(self):
        # Start only after exec() has begun, including immediately finishing mocks.
        QTimer.singleShot(0, self.worker.start)
        self.timer.start()
        self.exec()
        if self.worker.error is not None:
            raise self.worker.error
        return self.worker.result
