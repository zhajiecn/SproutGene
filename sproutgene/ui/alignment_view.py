"""序列比对视图 — 按窗口渲染统一 ``AlignmentResult``。"""
from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtGui import QFont, QColor, QTextCharFormat
from PySide6.QtWidgets import QTextEdit

from sproutgene.core.alignment import AlignmentResult


class AlignmentView(QTextEdit):
    """显示比对结果，并只渲染当前可查看的列窗口。"""

    DEFAULT_VISIBLE_COLUMNS = 1_600
    window_changed = Signal(int, int, int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setReadOnly(True)
        self.setFont(QFont("Courier New", 13))
        self.setLineWrapMode(QTextEdit.LineWrapMode.NoWrap)
        self._result: AlignmentResult | None = None
        self._window_start = 0
        self._visible_columns = self.DEFAULT_VISIBLE_COLUMNS
        self._source_coordinates: tuple[tuple[int | None, int | None], ...] = ()
        self._query_position_to_column: dict[int, int] = {}

    @property
    def result(self) -> AlignmentResult | None:
        return self._result

    @property
    def alignment_length(self) -> int:
        return len(self._result.column_operations) if self._result else 0

    @property
    def window_start(self) -> int:
        return self._window_start

    @property
    def window_end(self) -> int:
        return min(self._window_start + self._visible_columns, self.alignment_length)

    def show_result(self, result: AlignmentResult, bp_per_line: int = 80):
        """保存结果并渲染首个窗口；模糊碱基不会显示为严格一致。"""
        self._result = result
        self._window_start = 0
        self._visible_columns = max(bp_per_line, self.DEFAULT_VISIBLE_COLUMNS)
        self._source_coordinates = self._build_source_coordinates(result)
        self._query_position_to_column = {
            query_position: column
            for column, (_, query_position) in enumerate(self._source_coordinates)
            if query_position is not None
        }
        self._render_result_window()

    def set_window_start(self, column: int) -> None:
        """跳到包含指定 0-based 比对列的显示窗口。"""
        if not self._result:
            return
        max_start = max(0, self.alignment_length - self._visible_columns)
        new_start = min(max(0, column), max_start)
        if new_start != self._window_start:
            self._window_start = new_start
            self._render_result_window()

    def previous_window(self) -> None:
        self.set_window_start(self._window_start - self._visible_columns)

    def next_window(self) -> None:
        self.set_window_start(self._window_start + self._visible_columns)

    def source_coordinates_at(self, column: int) -> tuple[int | None, int | None]:
        """返回比对列对应的参考/查询 0-based 坐标，gap 一端为 ``None``。"""
        if not 0 <= column < len(self._source_coordinates):
            raise IndexError(f"比对列超出范围: {column}")
        return self._source_coordinates[column]

    def alignment_column_for_query_position(self, position: int) -> int | None:
        """返回 query 的 0-based 原始坐标所在的比对列。"""
        return self._query_position_to_column.get(position)

    def show_alignment(
        self,
        seq1: str,
        seq2: str,
        name1: str = "Query",
        name2: str = "Subject",
        bp_per_line: int = 80,
    ):
        """兼容旧调用方的已比对序列显示接口。"""
        self._result = None
        self._source_coordinates = ()
        self._query_position_to_column = {}
        self.clear()
        operations = tuple(
            "=" if base1 == base2 and base1 != "-" else
            "I" if base1 == "-" else "D" if base2 == "-" else "X"
            for base1, base2 in zip(seq1, seq2)
        )
        overlap = sum(operation in {"=", "X"} for operation in operations)
        matches = operations.count("=")
        identity_pct = matches / overlap * 100 if overlap else 0.0
        header_fmt = self._header_format()
        self.insert_line(
            f"比对: {name1} vs {name2}  严格一致: "
            f"{matches}/{overlap} ({identity_pct:.1f}%)",
            header_fmt,
        )
        self.insert_line("")
        self._show_rows(seq1, seq2, name1, name2, operations, bp_per_line)

    def show_message(self, message: str) -> None:
        """显示没有可渲染比对矩阵时的状态说明。"""
        self._result = None
        self._source_coordinates = ()
        self._query_position_to_column = {}
        self.clear()
        self.insert_line(message, self._header_format())

    def _render_result_window(self) -> None:
        assert self._result is not None
        result = self._result
        self.clear()
        header_fmt = self._header_format()
        if result.status == "no_hit":
            self.insert_line(
                "未找到正分局部匹配；请检查序列、比对模式或评分参数。",
                header_fmt,
            )
            self.window_changed.emit(0, 0, 0)
            return

        self.insert_line(
            f"比对: {result.request.reference_id} vs {result.request.query_id}  "
            f"严格一致: {result.matches}/{result.overlap_length} "
            f"({result.identity_pct:.1f}%)",
            header_fmt,
        )
        self.insert_line(
            f"重叠区覆盖: {result.overlap_coverage_pct:.1f}%  "
            f"参考覆盖: {result.reference_coverage_pct:.1f}%  "
            f"查询覆盖: {result.query_coverage_pct:.1f}%",
            header_fmt,
        )
        self.insert_line(
            f"错配: {result.mismatches}  模糊: {result.unknowns}  "
            f"插入: {result.insertions}  缺失: {result.deletions}  "
            f"评分: {result.score:.2f}  CIGAR: {result.cigar}",
            header_fmt,
        )
        if result.multiple_optimal_solutions:
            self.insert_line("存在多个同分最优比对，当前显示引擎返回的第一个结果。")
        start, end = self._window_start, self.window_end
        self.insert_line(
            f"显示比对列: {start + 1:,}–{end:,} / {self.alignment_length:,}",
            header_fmt,
        )
        self.insert_line("")
        self._show_rows(
            result.aligned_reference[start:end],
            result.aligned_query[start:end],
            result.request.reference_id,
            result.request.query_id,
            result.column_operations[start:end],
            80,
        )
        self.window_changed.emit(start, end, self.alignment_length)

    @staticmethod
    def _build_source_coordinates(
        result: AlignmentResult,
    ) -> tuple[tuple[int | None, int | None], ...]:
        if result.status != "ok" or result.reference_start is None or result.query_start is None:
            return ()
        reference_position = result.reference_start
        query_position = result.query_start
        coordinates = []
        for operation in result.column_operations:
            reference_coordinate = None if operation == "I" else reference_position
            query_coordinate = None if operation == "D" else query_position
            coordinates.append((reference_coordinate, query_coordinate))
            if reference_coordinate is not None:
                reference_position += 1
            if query_coordinate is not None:
                query_position += 1
        return tuple(coordinates)

    def _show_rows(
        self,
        reference: str,
        query: str,
        reference_name: str,
        query_name: str,
        operations: tuple[str, ...],
        bp_per_line: int,
    ) -> None:
        formats = self._formats()
        label_width = max(10, len(reference_name), len(query_name))
        for start in range(0, len(operations), bp_per_line):
            reference_chunk = reference[start:start + bp_per_line]
            query_chunk = query[start:start + bp_per_line]
            operations_chunk = operations[start:start + bp_per_line]

            self.insertPlainText(f"{reference_name:>{label_width}}  ")
            self._insert_runs(reference_chunk, operations_chunk, formats)
            self.insertPlainText("\n")

            markers = "".join(
                "|" if operation == "=" else "?" if operation == "?" else
                " " if operation in {"I", "D"} else "."
                for operation in operations_chunk
            )
            self.insertPlainText(" " * (label_width + 2))
            self._insert_runs(markers, operations_chunk, formats)
            self.insertPlainText("\n")

            self.insertPlainText(f"{query_name:>{label_width}}  ")
            self._insert_runs(query_chunk, operations_chunk, formats)
            self.insertPlainText("\n\n")

    def _insert_runs(
        self,
        text: str,
        operations: tuple[str, ...],
        formats: dict[str, QTextCharFormat],
    ) -> None:
        """按连续样式段插入文本，避免每个碱基单独创建 QTextCursor 操作。"""
        if not text:
            return
        cursor = self.textCursor()
        start = 0
        previous = operations[0]
        for index, operation in enumerate(operations[1:], start=1):
            if operation != previous:
                cursor.insertText(text[start:index], formats[previous])
                start, previous = index, operation
        cursor.insertText(text[start:], formats[previous])

    @staticmethod
    def _header_format() -> QTextCharFormat:
        fmt = QTextCharFormat()
        fmt.setFontWeight(700)
        return fmt

    @staticmethod
    def _formats() -> dict[str, QTextCharFormat]:
        def make(background: str, foreground: str) -> QTextCharFormat:
            fmt = QTextCharFormat()
            fmt.setBackground(QColor(background))
            fmt.setForeground(QColor(foreground))
            return fmt

        return {
            "=": make("#d4edda", "#155724"),
            "X": make("#f8d7da", "#721c24"),
            "?": make("#fff3cd", "#856404"),
            "I": make("#e2e3e5", "#6c757d"),
            "D": make("#e2e3e5", "#6c757d"),
        }

    def insert_line(self, text: str, fmt: QTextCharFormat | None = None):
        self.textCursor().insertText(text + "\n", fmt or QTextCharFormat())
