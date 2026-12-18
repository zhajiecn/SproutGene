"""Undo/Redo Command 模式的核心语义测试。"""

from sproutgene.core.commands import CallableCommand, UndoStack


def _append_command(values: list[str], value: str) -> CallableCommand:
    return CallableCommand(
        f"添加 {value}",
        redo=lambda: values.append(value),
        undo=lambda: values.pop(),
    )


class TestUndoStack:
    def test_execute_undo_redo_and_descriptions(self):
        values = []
        stack = UndoStack()
        command = _append_command(values, "A")

        stack.execute(command)
        assert values == ["A"]
        assert stack.can_undo is True
        assert stack.can_redo is False
        assert stack.undo_description == "添加 A"

        assert stack.undo() is command
        assert values == []
        assert stack.can_undo is False
        assert stack.can_redo is True
        assert stack.redo_description == "添加 A"

        assert stack.redo() is command
        assert values == ["A"]
        assert stack.can_undo is True
        assert stack.can_redo is False

    def test_new_command_discards_redo_branch_and_clear_resets_all(self):
        values = []
        stack = UndoStack()
        stack.execute(_append_command(values, "A"))
        stack.execute(_append_command(values, "B"))
        stack.undo()
        assert values == ["A"]
        assert stack.can_redo is True

        stack.execute(_append_command(values, "C"))
        assert values == ["A", "C"]
        assert stack.can_redo is False
        assert stack.redo() is None

        stack.clear()
        assert stack.undo() is None
        assert stack.redo() is None
        assert stack.can_undo is False
        assert stack.can_redo is False
