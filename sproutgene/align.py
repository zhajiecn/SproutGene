"""SproutGene SDK 的双序列比对入口。"""
from sproutgene.core.alignment import (
    AlignmentRequest,
    AlignmentResult,
    AlignmentBlock,
    AlignmentScoring,
    AlignmentService,
    AlignmentValidationError,
)


# 保留旧 SDK 的类型名；结果对象同时提供 ref/query/identity/length 属性。
Alignment = AlignmentResult


def align_pairwise(
    ref: str,
    query: str,
    mode: str = "global",
    *,
    alphabet: str = "DNA",
    reference_id: str = "Reference",
    query_id: str = "Query",
    scoring: AlignmentScoring | None = None,
    max_sequence_length: int | None = 50_000,
    max_alignment_cells: int | None = 25_000_000,
) -> AlignmentResult:
    """对两条 DNA、RNA 或蛋白序列运行统一比对服务。

    ``identity_pct`` 以双端均有碱基的重叠列为分母；参考/查询覆盖率和
    gap 统计保留在结果中，供调用方单独展示。
    """
    request = AlignmentRequest(
        reference=ref,
        query=query,
        reference_id=reference_id,
        query_id=query_id,
        alphabet=alphabet,
        mode=mode,
        scoring=scoring or AlignmentScoring(),
        max_sequence_length=max_sequence_length,
        max_alignment_cells=max_alignment_cells,
    )
    return AlignmentService().align(request)


__all__ = [
    "Alignment",
    "AlignmentRequest",
    "AlignmentResult",
    "AlignmentBlock",
    "AlignmentScoring",
    "AlignmentService",
    "AlignmentValidationError",
    "align_pairwise",
]
