"""可撤销命令基础设施。

该模块不依赖 Qt，因而可用于 UI 操作和未来的数据模型编辑。命令在
``UndoStack.execute`` 时执行一次；撤销后执行新命令会清空 redo 分支，符合
常见桌面应用的线性历史语义。
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Callable


class Command(ABC):
    """一个可执行、可撤销的原子操作。"""

    description: str

    @abstractmethod
    def redo(self) -> None:
        """执行或重新执行该操作。"""

    @abstractmethod
    def undo(self) -> None:
        """撤销该操作。"""


class CallableCommand(Command):
    """用两个无参函数构造的轻量命令，适合 UI 状态快照。"""

    def __init__(
        self,
        description: str,
        redo: Callable[[], None],
        undo: Callable[[], None],
    ):
        self.description = description
        self._redo = redo
        self._undo = undo

    def redo(self) -> None:
        self._redo()

    def undo(self) -> None:
        self._undo()


class UndoStack:
    """线性的撤销/重做历史栈。"""

    def __init__(self):
        self._undo_stack: list[Command] = []
        self._redo_stack: list[Command] = []

    @property
    def can_undo(self) -> bool:
        return bool(self._undo_stack)

    @property
    def can_redo(self) -> bool:
        return bool(self._redo_stack)

    @property
    def undo_description(self) -> str | None:
        return self._undo_stack[-1].description if self._undo_stack else None

    @property
    def redo_description(self) -> str | None:
        return self._redo_stack[-1].description if self._redo_stack else None

    def execute(self, command: Command) -> None:
        """执行新命令并丢弃已失效的 redo 分支。"""
        command.redo()
        self.record_applied(command)

    def record_applied(self, command: Command) -> None:
        """Record an already staged/applied document transaction exactly once."""
        self._undo_stack.append(command)
        self._redo_stack.clear()

    def undo(self) -> Command | None:
        """撤销最新命令；空栈时不抛出异常。"""
        if not self._undo_stack:
            return None
        command = self._undo_stack[-1]
        command.undo()
        self._undo_stack.pop()
        self._redo_stack.append(command)
        return command

    def redo(self) -> Command | None:
        """重做最新被撤销的命令；空栈时不抛出异常。"""
        if not self._redo_stack:
            return None
        command = self._redo_stack[-1]
        command.redo()
        self._redo_stack.pop()
        self._undo_stack.append(command)
        return command

    def clear(self) -> None:
        """清空历史；打开其他项目或关闭项目时调用。"""
        self._undo_stack.clear()
        self._redo_stack.clear()
