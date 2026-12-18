"""DNA 目的片段精确检索的纯核心接口。

本模块只负责在一个已加载 DNA 序列中查找另一个 DNA 片段，不依赖 Qt，
也不将未命中解释为测序质量或克隆构建结论。内部坐标始终为 0-based、
半开区间；环状跨原点命中的 ``end`` 是绕回后的终点。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal


Topology = Literal["linear", "circular"]
_DNA_BASES = frozenset("ATCG")


class SequenceSearchValidationError(ValueError):
    """查询或目标序列不符合首版精确 DNA 检索的输入约束。"""


@dataclass(frozen=True)
class SequenceSearchMatch:
    """一个精确 DNA 命中。

    ``strand`` 为 ``+1`` 表示查询原序列命中，``-1`` 表示查询的反向
    互补序列命中。回文查询在同一坐标只保留一个 ``+1`` 命中，并以
    ``is_palindromic`` 标记其双向性质。
    """

    start: int
    end: int
    length: int
    strand: Literal[1, -1]
    wraps_origin: bool = False
    is_palindromic: bool = False

    @property
    def display_strand(self) -> str:
        """返回供 UI 使用的稳定方向标签。"""
        if self.is_palindromic:
            return "双向/回文"
        return "正向" if self.strand == 1 else "反向互补"


@dataclass(frozen=True)
class SequenceSearchResult:
    """一次 DNA 检索的不可变结果。"""

    query: str
    sequence_length: int
    topology: Topology
    matches: tuple[SequenceSearchMatch, ...]
    warning: str = ""

    @property
    def is_truncated(self) -> bool:
        """匹配数因调用方设置的上限而被截断。"""
        return bool(self.warning and "上限" in self.warning)


def _normalize_dna(value: str, *, name: str, allow_fasta_header: bool = False) -> str:
    """清理空白并验证首版支持的无歧义 DNA 字母表。"""
    if not isinstance(value, str):
        raise TypeError(f"{name}必须是字符串")

    lines = value.splitlines()
    if allow_fasta_header:
        for index, line in enumerate(lines):
            if line.strip():
                if line.lstrip().startswith(">"):  # 只忽略首个非空 FASTA 标题行。
                    lines.pop(index)
                break
    normalized = "".join("".join(lines).split()).upper()
    invalid = "".join(sorted(set(normalized) - _DNA_BASES))
    if invalid:
        raise SequenceSearchValidationError(
            f"{name}含非 A/T/C/G 碱基: {invalid}"
        )
    return normalized


def normalize_search_query(query: str) -> str:
    """清理查询 DNA，并接受首行 FASTA 标题。"""
    normalized = _normalize_dna(query, name="查询序列", allow_fasta_header=True)
    if not normalized:
        raise SequenceSearchValidationError("查询序列不能为空")
    if len(normalized) < 2:
        raise SequenceSearchValidationError("查询序列至少需要 2 bp")
    return normalized


def _reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ATCG", "TAGC"))[::-1]


def _validate_topology(topology: str) -> Topology:
    if topology not in ("linear", "circular"):
        raise SequenceSearchValidationError("topology 必须为 linear 或 circular")
    return topology  # type: ignore[return-value]


def _make_match(start: int, query_length: int, sequence_length: int,
                topology: Topology, strand: Literal[1, -1],
                is_palindromic: bool) -> SequenceSearchMatch:
    raw_end = start + query_length
    wraps_origin = topology == "circular" and raw_end > sequence_length
    end = raw_end - sequence_length if wraps_origin else raw_end
    return SequenceSearchMatch(
        start=start,
        end=end,
        length=query_length,
        strand=strand,
        wraps_origin=wraps_origin,
        is_palindromic=is_palindromic,
    )


def search_dna_sequence(
    target: str,
    query: str,
    *,
    topology: Topology = "linear",
    include_reverse_complement: bool = True,
    max_matches: int = 1000,
) -> SequenceSearchResult:
    """检索目标中的查询 DNA，返回所有允许重叠的精确命中。

    环状 DNA 允许命中从末端跨越坐标原点，但查询不得长于单圈目标序列，
    从而避免把重复环绕误报为多个独立命中。若匹配达到 ``max_matches``，
    返回已按起点和方向稳定排序的前若干项并附带受控警告。
    """
    if isinstance(max_matches, bool) or not isinstance(max_matches, int) or max_matches < 1:
        raise ValueError("max_matches 必须是不小于 1 的整数")
    if not isinstance(include_reverse_complement, bool):
        raise TypeError("include_reverse_complement 必须是布尔值")

    normalized_topology = _validate_topology(topology)
    normalized_target = _normalize_dna(target, name="目标序列")
    normalized_query = normalize_search_query(query)
    sequence_length = len(normalized_target)

    if sequence_length == 0:
        return SequenceSearchResult(
            normalized_query, 0, normalized_topology, (), "目标序列为空"
        )
    if len(normalized_query) > sequence_length:
        return SequenceSearchResult(
            normalized_query,
            sequence_length,
            normalized_topology,
            (),
            "查询长度超过目标序列长度，无法在单圈序列中完整匹配",
        )

    reverse_query = _reverse_complement(normalized_query)
    is_palindromic = reverse_query == normalized_query
    scan_limit = (
        sequence_length
        if normalized_topology == "circular"
        else sequence_length - len(normalized_query) + 1
    )
    scan_target = (
        normalized_target + normalized_target[:len(normalized_query) - 1]
        if normalized_topology == "circular"
        else normalized_target
    )

    matches: list[SequenceSearchMatch] = []
    truncated = False
    for start in range(scan_limit):
        candidate = scan_target[start:start + len(normalized_query)]
        if candidate == normalized_query:
            matches.append(_make_match(
                start, len(normalized_query), sequence_length, normalized_topology,
                1, is_palindromic,
            ))
        if (include_reverse_complement and not is_palindromic
                and candidate == reverse_query):
            matches.append(_make_match(
                start, len(normalized_query), sequence_length, normalized_topology,
                -1, False,
            ))
        if len(matches) > max_matches:
            truncated = True
            matches = matches[:max_matches]
            break

    warning = (
        f"匹配结果达到上限 {max_matches}，请增加查询片段长度以缩小范围"
        if truncated else ""
    )
    return SequenceSearchResult(
        normalized_query,
        sequence_length,
        normalized_topology,
        tuple(matches),
        warning,
    )
