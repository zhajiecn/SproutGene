"""序列目的片段检索的非模态控制栏。"""

from __future__ import annotations

from PySide6.QtCore import Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QFrame,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from sproutgene.core.sequence_search import SequenceSearchResult


class _SearchInput(QPlainTextEdit):
    """可粘贴多行 FASTA/DNA，同时将 Enter 作为检索提交键。"""

    submitted = Signal()

    def keyPressEvent(self, event):
        if event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
            if not event.modifiers():
                self.submitted.emit()
                event.accept()
                return
        super().keyPressEvent(event)


class SequenceSearchBar(QFrame):
    """查询、结果概览和上一/下一命中的紧凑非模态控件。"""

    help_requested = Signal()
    search_requested = Signal(str, bool)
    previous_requested = Signal()
    next_requested = Signal()
    fill_from_selection_requested = Signal()
    clear_requested = Signal()
    close_requested = Signal()

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self._result: SequenceSearchResult | None = None
        self._current_index: int | None = None
        self._request_timer = QTimer(self)
        self._request_timer.setSingleShot(True)
        self._request_timer.setInterval(250)
        self._request_timer.timeout.connect(self._emit_search_requested)

        self._input = _SearchInput()
        self._input.setPlaceholderText("粘贴目的片段 DNA（支持多行和首行 FASTA 标题）")
        self._input.setMaximumHeight(48)
        self._input.setTabChangesFocus(True)
        self._input.textChanged.connect(self._schedule_search)
        self._input.submitted.connect(self._emit_search_requested)
        self._reverse_complement = QCheckBox("同时检索反向互补链")
        self._reverse_complement.setChecked(True)
        self._reverse_complement.toggled.connect(self._schedule_search)

        self._fill = QPushButton("从当前选区填入")
        self._fill.clicked.connect(self.fill_from_selection_requested)
        self._previous = QPushButton("上一处")
        self._previous.clicked.connect(self.previous_requested)
        self._next = QPushButton("下一处")
        self._next.clicked.connect(self.next_requested)
        self._clear = QPushButton("清除")
        self._clear.clicked.connect(self._on_clear_clicked)
        self._close = QToolButton()
        self._close.setText("×")
        self._close.setToolTip("关闭检索")
        self._close.clicked.connect(self.close_requested)
        self._summary = QLabel("输入目的片段 DNA 后开始检索")
        self._summary.setWordWrap(True)
        self._summary.setMinimumWidth(230)

        first_row = QHBoxLayout()
        first_row.setContentsMargins(6, 3, 6, 0)
        first_row.addWidget(QLabel("目的片段 DNA："))
        first_row.addWidget(self._input, 1)
        first_row.addWidget(self._fill)
        self._help = QToolButton()
        self._help.setText("?")
        self._help.setToolTip("目的片段检索帮助")
        self._help.setAccessibleName("目的片段检索帮助")
        self._help.clicked.connect(self.help_requested)
        first_row.addWidget(self._help)
        first_row.addWidget(self._close)
        second_row = QHBoxLayout()
        second_row.setContentsMargins(6, 0, 6, 3)
        second_row.addWidget(self._reverse_complement)
        second_row.addWidget(self._previous)
        second_row.addWidget(self._next)
        second_row.addWidget(self._summary, 1)
        second_row.addWidget(self._clear)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(1)
        layout.addLayout(first_row)
        layout.addLayout(second_row)
        self.set_color_scheme(False)
        self._sync_controls()

    def set_color_scheme(self, dark: bool):
        """同步主窗口主题，保证检索提示、输入框和按钮具有足够对比度。"""
        if dark:
            self.setStyleSheet(
                "QFrame { background: #34312a; border-top: 1px solid #9a7a28; "
                "border-bottom: 1px solid #9a7a28; }"
                "QLabel, QCheckBox, QPushButton, QToolButton { color: #f2e7c5; }"
                "QPlainTextEdit { background: #1f2329; color: #f2e7c5; "
                "border: 1px solid #756337; }"
            )
        else:
            self.setStyleSheet(
                "QFrame { background: #fffdf2; border-top: 1px solid #e5c966; "
                "border-bottom: 1px solid #e5c966; }"
                "QPlainTextEdit { background: white; }"
            )

    @property
    def query_text(self) -> str:
        return self._input.toPlainText()

    @property
    def include_reverse_complement(self) -> bool:
        return self._reverse_complement.isChecked()

    def focus_query(self):
        self.show()
        self._input.setFocus()
        self._input.selectAll()

    def set_query_text(self, query: str):
        self._input.setPlainText(query)

    def set_result(self, result: SequenceSearchResult | None,
                   current_index: int | None = None, message: str = ""):
        self._result = result
        self._current_index = current_index
        if message:
            self._summary.setText(message)
        elif result is None:
            self._summary.setText("输入目的片段 DNA 后开始检索")
        elif not result.matches:
            self._summary.setText(result.warning or "未找到完整精确匹配")
        else:
            index = current_index if current_index is not None else 0
            match = result.matches[index]
            coordinate = self._format_match_coordinate(result, match)
            suffix = f"；{result.warning}" if result.warning else ""
            self._summary.setText(
                f"结果：{index + 1} / {len(result.matches)}，{coordinate}，"
                f"{match.display_strand}{suffix}"
            )
        self._sync_controls()

    @staticmethod
    def _format_match_coordinate(result: SequenceSearchResult, match) -> str:
        if match.wraps_origin:
            return (
                f"{match.start + 1:,}–{result.sequence_length:,} / "
                f"1–{match.end:,} bp（跨原点）"
            )
        return f"{match.start + 1:,}–{match.end:,} bp"

    def clear_input(self):
        self._input.clear()
        self._request_timer.stop()
        self.set_result(None)

    def _schedule_search(self, *_args):
        self._request_timer.start()

    def _emit_search_requested(self):
        self._request_timer.stop()
        self.search_requested.emit(self.query_text, self.include_reverse_complement)

    def _on_clear_clicked(self):
        self.clear_input()
        self.clear_requested.emit()

    def _sync_controls(self):
        enabled = bool(self._result and self._result.matches)
        self._previous.setEnabled(enabled)
        self._next.setEnabled(enabled)
        self._clear.setEnabled(bool(self.query_text or self._result))
