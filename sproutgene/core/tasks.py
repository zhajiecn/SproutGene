"""后台任务的取消与状态契约。

该模块保持 Qt 无关：计算服务可在命令行、测试或 Qt worker 中共享相同的
取消语义，UI 只负责把状态映射为进度和按钮状态。
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum
from threading import Event


class TaskState(StrEnum):
    PENDING = "pending"
    RUNNING = "running"
    CANCELLATION_REQUESTED = "cancellation_requested"
    CANCELLED = "cancelled"
    SUCCEEDED = "succeeded"
    FAILED = "failed"


class TaskCancelled(RuntimeError):
    """任务在可安全结束的位置响应取消请求。"""


class CancellationToken:
    """线程安全的协作式取消令牌。"""

    def __init__(self):
        self._event = Event()

    @property
    def is_cancelled(self) -> bool:
        return self._event.is_set()

    def cancel(self) -> None:
        self._event.set()

    def raise_if_cancelled(self) -> None:
        if self.is_cancelled:
            raise TaskCancelled("任务已取消")


@dataclass(frozen=True)
class TaskSnapshot:
    """可显示、可测试的任务状态快照。"""

    state: TaskState = TaskState.PENDING
    progress: int = 0
    message: str = "等待开始"

