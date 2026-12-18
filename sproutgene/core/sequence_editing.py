"""DNA 序列替换的纯函数与输入校验。

N10 首个编辑闭环只支持等长度替换，避免在没有注释坐标映射规则时对
SeqFeature、引物和 CDS 产生静默位移。
"""

from __future__ import annotations


def normalize_dna(sequence: str) -> str:
    """去除全部空白、转为大写并校验只含 A/T/C/G。"""
    normalized = "".join(sequence.split()).upper()
    if not normalized:
        raise ValueError("替换序列不能为空")
    invalid = sorted(set(normalized) - set("ATCG"))
    if invalid:
        raise ValueError(f"替换序列含非 DNA 碱基: {''.join(invalid)}")
    return normalized


def replace_sequence_segment(
    sequence: str,
    start: int,
    end: int,
    replacement: str,
) -> str:
    """以等长度 DNA 替换 ``sequence[start:end]``，返回新序列。

    坐标为 0-based 半开区间。该约束让记录中的 feature 坐标无需重映射。
    """
    if not 0 <= start < end <= len(sequence):
        raise ValueError(
            f"编辑区间无效: [{start}, {end})，序列长度为 {len(sequence)}"
        )
    normalized = normalize_dna(replacement)
    selected_length = end - start
    if len(normalized) != selected_length:
        raise ValueError(
            "N10 当前仅支持等长度替换："
            f"选区为 {selected_length} bp，输入为 {len(normalized)} bp"
        )
    return sequence[:start] + normalized + sequence[end:]
