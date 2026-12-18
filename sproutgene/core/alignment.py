"""可复算的双序列比对服务。

此模块是 SDK、手动比对和 Sanger 比对的唯一算法入口。它将 Biopython
的比对对象转换为稳定的项目结果模型，避免 UI 各自解释 gap、坐标和百分比。
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Literal

from sproutgene.core.tasks import CancellationToken


AlignmentMode = Literal["global", "local"]
Alphabet = Literal["DNA", "RNA", "PROTEIN"]
AlignmentStatus = Literal["ok", "no_hit"]

_DNA_SYMBOLS = frozenset("ACGTRYSWKMBDHVN")
_RNA_SYMBOLS = frozenset("ACGURYSWKMBDHVN")
_PROTEIN_SYMBOLS = frozenset("ACDEFGHIKLMNPQRSTVWYBXZJUO*")
_DNA_UNAMBIGUOUS = frozenset("ACGT")
_RNA_UNAMBIGUOUS = frozenset("ACGU")
_PROTEIN_UNAMBIGUOUS = frozenset("ACDEFGHIKLMNPQRSTVWY")


class AlignmentValidationError(ValueError):
    """请求无法得到有定义的双序列比对时抛出。"""


@dataclass(frozen=True)
class AlignmentScoring:
    """明确的 PairwiseAligner 评分参数。"""

    match_score: float = 1.0
    mismatch_score: float = 0.0
    open_gap_score: float = -1.0
    extend_gap_score: float = -1.0


@dataclass(frozen=True)
class AlignmentRequest:
    """一次双序列比对的完整、可记录输入。"""

    reference: str
    query: str
    reference_id: str = "Reference"
    query_id: str = "Query"
    alphabet: Alphabet | str = "DNA"
    mode: AlignmentMode | str = "global"
    scoring: AlignmentScoring = field(default_factory=AlignmentScoring)
    max_sequence_length: int | None = 50_000
    max_alignment_cells: int | None = 25_000_000


@dataclass(frozen=True)
class AlignmentBlock:
    """一段两条原序列同时前进的半开区间坐标。"""

    reference_start: int
    reference_end: int
    query_start: int
    query_end: int


@dataclass(frozen=True)
class AlignmentResult:
    """双序列比对的稳定结果。

    ``identity_pct`` 只以两端均为碱基的重叠列为分母；gap 覆盖度则单独
    提供，避免把局部比对或插入缺失压缩成一个误导性的百分比。
    """

    status: AlignmentStatus
    request: AlignmentRequest
    aligned_reference: str
    aligned_query: str
    score: float
    blocks: tuple[AlignmentBlock, ...]
    cigar: str
    column_operations: tuple[str, ...]
    matches: int
    mismatches: int
    unknowns: int
    insertions: int
    deletions: int
    reference_start: int | None
    reference_end: int | None
    query_start: int | None
    query_end: int | None
    multiple_optimal_solutions: bool
    engine: str
    engine_version: str

    @property
    def ref(self) -> str:
        """旧 SDK 名称的兼容别名。"""
        return self.aligned_reference

    @property
    def query(self) -> str:
        """旧 SDK 名称的兼容别名。"""
        return self.aligned_query

    @property
    def identity(self) -> int:
        """旧 SDK 名称的兼容别名，表示严格一致的碱基数。"""
        return self.matches

    @property
    def length(self) -> int:
        """旧 SDK 名称的兼容别名，表示显示的比对列数。"""
        return len(self.column_operations)

    @property
    def overlap_length(self) -> int:
        """两端均消耗一个碱基的列数。"""
        return self.matches + self.mismatches + self.unknowns

    @property
    def gap_columns(self) -> int:
        return self.insertions + self.deletions

    @property
    def identity_pct(self) -> float:
        """严格 identity / overlap_length，模糊碱基不计作已确认一致。"""
        if not self.overlap_length:
            return 0.0
        return self.matches / self.overlap_length * 100

    @property
    def overlap_coverage_pct(self) -> float:
        """重叠区长度占两条输入中较短者的比例。"""
        shortest = min(len(self.request.reference), len(self.request.query))
        if not shortest:
            return 0.0
        return self.overlap_length / shortest * 100

    @property
    def reference_coverage_pct(self) -> float:
        if not self.request.reference:
            return 0.0
        covered = sum(op != "I" for op in self.column_operations)
        return covered / len(self.request.reference) * 100

    @property
    def query_coverage_pct(self) -> float:
        if not self.request.query:
            return 0.0
        covered = sum(op != "D" for op in self.column_operations)
        return covered / len(self.request.query) * 100

    def __repr__(self) -> str:
        return (
            f"AlignmentResult(status={self.status!r}, "
            f"identity={self.matches}/{self.overlap_length} "
            f"({self.identity_pct:.1f}%), score={self.score:.2f})"
        )


def _normalise_sequence(sequence: str, field_name: str) -> str:
    if not isinstance(sequence, str):
        raise AlignmentValidationError(f"{field_name} 必须是字符串")
    return "".join(sequence.split()).upper()


def _normalise_request(request: AlignmentRequest) -> AlignmentRequest:
    reference = _normalise_sequence(request.reference, "reference")
    query = _normalise_sequence(request.query, "query")
    alphabet = str(request.alphabet).upper()
    mode = str(request.mode).lower()
    if alphabet not in {"DNA", "RNA", "PROTEIN"}:
        raise AlignmentValidationError("alphabet 必须为 DNA、RNA 或 PROTEIN")
    if mode not in {"global", "local"}:
        raise AlignmentValidationError("mode 必须为 global 或 local")
    if not reference or not query:
        raise AlignmentValidationError("参考序列和查询序列均不能为空")
    if not isinstance(request.scoring, AlignmentScoring):
        raise AlignmentValidationError("scoring 必须是 AlignmentScoring")
    for field_name, value in (
        ("match_score", request.scoring.match_score),
        ("mismatch_score", request.scoring.mismatch_score),
        ("open_gap_score", request.scoring.open_gap_score),
        ("extend_gap_score", request.scoring.extend_gap_score),
    ):
        if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value):
            raise AlignmentValidationError(f"scoring.{field_name} 必须是有限数字")
    if request.max_sequence_length is not None:
        if (
            not isinstance(request.max_sequence_length, int)
            or isinstance(request.max_sequence_length, bool)
            or request.max_sequence_length <= 0
        ):
            raise AlignmentValidationError("max_sequence_length 必须为正整数或 null")
        if max(len(reference), len(query)) > request.max_sequence_length:
            raise AlignmentValidationError(
                f"序列长度超过本次比对上限 {request.max_sequence_length:,} bp"
            )
    if request.max_alignment_cells is not None:
        if (
            not isinstance(request.max_alignment_cells, int)
            or isinstance(request.max_alignment_cells, bool)
            or request.max_alignment_cells <= 0
        ):
            raise AlignmentValidationError("max_alignment_cells 必须为正整数或 null")
        cell_count = len(reference) * len(query)
        if cell_count > request.max_alignment_cells:
            raise AlignmentValidationError(
                f"比对矩阵需要 {cell_count:,} 个单元，超过本次上限 "
                f"{request.max_alignment_cells:,}"
            )
    if (
        not isinstance(request.reference_id, str)
        or not request.reference_id.strip()
        or not isinstance(request.query_id, str)
        or not request.query_id.strip()
    ):
        raise AlignmentValidationError("reference_id 和 query_id 均不能为空")
    valid_symbols = {
        "DNA": _DNA_SYMBOLS,
        "RNA": _RNA_SYMBOLS,
        "PROTEIN": _PROTEIN_SYMBOLS,
    }[alphabet]
    invalid = sorted(set(reference + query) - valid_symbols)
    if invalid:
        raise AlignmentValidationError(
            f"{alphabet} 序列包含不支持的字符: {''.join(invalid)}"
        )
    return AlignmentRequest(
        reference=reference,
        query=query,
        reference_id=request.reference_id,
        query_id=request.query_id,
        alphabet=alphabet,
        mode=mode,
        scoring=request.scoring,
        max_sequence_length=request.max_sequence_length,
        max_alignment_cells=request.max_alignment_cells,
    )


def _classify_column(reference_base: str, query_base: str, alphabet: str) -> str:
    if reference_base == "-":
        return "I"
    if query_base == "-":
        return "D"
    unambiguous = {
        "DNA": _DNA_UNAMBIGUOUS,
        "RNA": _RNA_UNAMBIGUOUS,
        "PROTEIN": _PROTEIN_UNAMBIGUOUS,
    }[alphabet]
    if reference_base not in unambiguous or query_base not in unambiguous:
        return "?"
    return "=" if reference_base == query_base else "X"


def _to_cigar(operations: tuple[str, ...]) -> str:
    if not operations:
        return ""
    parts: list[str] = []
    previous = operations[0]
    run_length = 1
    for operation in operations[1:]:
        if operation == previous:
            run_length += 1
        else:
            parts.append(f"{run_length}{previous}")
            previous, run_length = operation, 1
    parts.append(f"{run_length}{previous}")
    return "".join(parts)


class AlignmentService:
    """以 Biopython 为后端的双序列比对服务。"""

    engine = "biopython-pairwisealigner"

    def align(
        self,
        request: AlignmentRequest,
        cancellation_token: CancellationToken | None = None,
    ) -> AlignmentResult:
        """运行一次已校验的、可复算的双序列比对。"""
        request = _normalise_request(request)
        if cancellation_token is not None:
            cancellation_token.raise_if_cancelled()
        from Bio import __version__ as biopython_version
        from Bio.Align import PairwiseAligner

        aligner = PairwiseAligner()
        aligner.mode = request.mode
        aligner.match_score = request.scoring.match_score
        aligner.mismatch_score = request.scoring.mismatch_score
        aligner.open_gap_score = request.scoring.open_gap_score
        aligner.extend_gap_score = request.scoring.extend_gap_score
        alignments = aligner.align(request.reference, request.query)
        if cancellation_token is not None:
            cancellation_token.raise_if_cancelled()
        try:
            best = alignments[0]
        except IndexError:
            return self._no_hit_result(request, biopython_version)

        aligned_reference = str(best[0])
        aligned_query = str(best[1])
        operations = tuple(
            _classify_column(reference_base, query_base, str(request.alphabet))
            for reference_base, query_base in zip(aligned_reference, aligned_query)
        )
        blocks = tuple(
            AlignmentBlock(
                int(reference_block[0]), int(reference_block[1]),
                int(query_block[0]), int(query_block[1]),
            )
            for reference_block, query_block in zip(best.aligned[0], best.aligned[1])
        )
        try:
            multiple_optimal_solutions = len(alignments) > 1
        except OverflowError:
            # Biopython 在极端重复序列上可能无法以 int 表示全部最优解数。
            multiple_optimal_solutions = True
        return AlignmentResult(
            status="ok",
            request=request,
            aligned_reference=aligned_reference,
            aligned_query=aligned_query,
            score=float(best.score),
            blocks=blocks,
            cigar=_to_cigar(operations),
            column_operations=operations,
            matches=operations.count("="),
            mismatches=operations.count("X"),
            unknowns=operations.count("?"),
            insertions=operations.count("I"),
            deletions=operations.count("D"),
            reference_start=int(best.coordinates[0][0]),
            reference_end=int(best.coordinates[0][-1]),
            query_start=int(best.coordinates[1][0]),
            query_end=int(best.coordinates[1][-1]),
            multiple_optimal_solutions=multiple_optimal_solutions,
            engine=self.engine,
            engine_version=biopython_version,
        )

    def _no_hit_result(
        self, request: AlignmentRequest, biopython_version: str
    ) -> AlignmentResult:
        """局部比对无正分命中时返回显式结果，而不是索引空集合。"""
        return AlignmentResult(
            status="no_hit",
            request=request,
            aligned_reference="",
            aligned_query="",
            score=0.0,
            blocks=(),
            cigar="",
            column_operations=(),
            matches=0,
            mismatches=0,
            unknowns=0,
            insertions=0,
            deletions=0,
            reference_start=None,
            reference_end=None,
            query_start=None,
            query_end=None,
            multiple_optimal_solutions=False,
            engine=self.engine,
            engine_version=biopython_version,
        )
