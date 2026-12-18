"""Qt worker：在后台执行统一双序列比对服务。"""
from __future__ import annotations

from PySide6.QtCore import QObject, Signal, Slot

from sproutgene.core.alignment import AlignmentRequest, AlignmentService
from sproutgene.core.tasks import CancellationToken, TaskCancelled


class AlignmentWorker(QObject):
    """将计算放入 ``QThread``，只通过信号回到 UI 线程更新界面。"""

    status_changed = Signal(str, int)
    succeeded = Signal(object)
    cancelled = Signal()
    failed = Signal(str)
    finished = Signal()

    def __init__(
        self,
        request: AlignmentRequest,
        cancellation_token: CancellationToken,
        alternate_request: AlignmentRequest | None = None,
        parent: QObject | None = None,
    ):
        super().__init__(parent)
        self._request = request
        self._cancellation_token = cancellation_token
        self._alternate_request = alternate_request

    @Slot()
    def run(self) -> None:
        self.status_changed.emit("正在计算比对…", 10)
        try:
            service = AlignmentService()
            result = service.align(
                self._request,
                cancellation_token=self._cancellation_token,
            )
            if self._alternate_request is not None:
                self.status_changed.emit("正在比较反向互补 read…", 55)
                alternate = service.align(
                    self._alternate_request,
                    cancellation_token=self._cancellation_token,
                )
                if self._is_better(alternate, result):
                    result = alternate
            if self._cancellation_token.is_cancelled:
                self.cancelled.emit()
            else:
                self.status_changed.emit("正在整理结果…", 85)
                self.succeeded.emit(result)
        except TaskCancelled:
            self.cancelled.emit()
        except Exception as exc:
            self.failed.emit(str(exc))
        finally:
            self.finished.emit()

    @staticmethod
    def _is_better(candidate, current) -> bool:
        """分数优先；同分时用严格一致数，完全相同则稳定保留正向 read。"""
        return (candidate.score, candidate.matches) > (current.score, current.matches)
