"""后台执行 MAFFT，避免多序列比对阻塞 Qt 主线程。"""
from __future__ import annotations

from typing import Sequence

from Bio.SeqRecord import SeqRecord
from PySide6.QtCore import QObject, Signal, Slot

from sproutgene.core.multiple_alignment import MafftAdapter, MafftOptions
from sproutgene.core.tasks import CancellationToken, TaskCancelled


class MafftWorker(QObject):
    status_changed = Signal(str, int)
    succeeded = Signal(object)
    cancelled = Signal()
    failed = Signal(str)
    finished = Signal()

    def __init__(
        self,
        records: Sequence[SeqRecord],
        executable: str,
        options: MafftOptions,
        cancellation_token: CancellationToken,
    ):
        super().__init__()
        self._records = tuple(records)
        self._executable = executable
        self._options = options
        self._cancellation_token = cancellation_token

    @Slot()
    def run(self) -> None:
        self.status_changed.emit("正在检查 MAFFT 版本并准备输入…", 10)
        try:
            result = MafftAdapter(self._executable, options=self._options).align(
                self._records, self._cancellation_token
            )
            if self._cancellation_token.is_cancelled:
                self.cancelled.emit()
            else:
                self.status_changed.emit("正在验证并整理多序列结果…", 85)
                self.succeeded.emit(result)
        except TaskCancelled:
            self.cancelled.emit()
        except Exception as exc:
            self.failed.emit(str(exc))
        finally:
            self.finished.emit()
