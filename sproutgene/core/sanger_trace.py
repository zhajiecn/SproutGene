"""Sanger ABI trace 的无 UI 数据模型与质量判读辅助。"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from types import MappingProxyType
from typing import Any, Mapping

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


DNA_BASES = ("A", "C", "G", "T")
_DNA_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def _as_int_tuple(value: Any) -> tuple[int, ...]:
    if value is None:
        return ()
    if isinstance(value, bytes):
        return tuple(value)
    try:
        return tuple(int(item) for item in value)
    except (TypeError, ValueError):
        return ()


def _as_base_order(value: Any) -> str:
    if isinstance(value, bytes):
        value = value.decode("ascii", errors="ignore")
    if isinstance(value, str):
        order = "".join(value.upper().split())
        if len(order) == 4 and set(order) == set(DNA_BASES):
            return order
    return ""


def reverse_complement_bases(bases: str) -> str:
    """返回 DNA/IUPAC 序列的反向互补序列，供反向 Sanger read 比对使用。"""
    return bases.upper().translate(_DNA_COMPLEMENT)[::-1]


@dataclass(frozen=True)
class TraceRecord:
    """一次 Sanger read 的碱基、质量、原始峰图和 ABI 标签。

    ``qualities``、``peak_locations`` 和 ``channels`` 可缺失。调用方应使用
    对应的 ``*_available`` 属性和 ``warnings`` 显示明确状态，而非把缺失值
    伪装成零质量或零峰强度。
    """

    bases: str
    sample_name: str = "Sanger"
    qualities: tuple[int, ...] = ()
    peak_locations: tuple[int, ...] = ()
    channels: Mapping[str, tuple[int, ...]] = field(default_factory=dict)
    raw_tags: Mapping[str, Any] = field(default_factory=dict)
    warnings: tuple[str, ...] = ()

    @property
    def quality_available(self) -> bool:
        return len(self.qualities) == len(self.bases) and bool(self.bases)

    @property
    def peak_locations_available(self) -> bool:
        return len(self.peak_locations) == len(self.bases) and bool(self.bases)

    @property
    def channels_available(self) -> bool:
        lengths = {len(values) for values in self.channels.values()}
        return set(self.channels) == set(DNA_BASES) and len(lengths) == 1 and bool(lengths)

    @property
    def sample_count(self) -> int:
        if not self.channels_available:
            return 0
        return len(next(iter(self.channels.values())))

    def low_quality_indices(self, threshold: int = 20) -> tuple[int, ...]:
        if threshold < 0:
            raise ValueError("质量阈值不能小于 0")
        if not self.quality_available:
            return ()
        return tuple(index for index, quality in enumerate(self.qualities) if quality < threshold)

    def trim_suggestion(self, threshold: int = 20) -> tuple[int, int] | None:
        """返回建议保留的 0-based 半开区间；质量缺失或全低质量时返回 ``None``。"""
        if not self.quality_available:
            return None
        passing = [index for index, quality in enumerate(self.qualities) if quality >= threshold]
        if not passing:
            return None
        return passing[0], passing[-1] + 1

    def mixed_peak_indices(self, ratio: float = 0.35) -> tuple[int, ...]:
        """给出可能存在混合峰的碱基索引，供提示而非突变结论使用。"""
        if not 0 < ratio < 1:
            raise ValueError("混合峰比例必须在 0 和 1 之间")
        if not (self.channels_available and self.peak_locations_available):
            return ()
        mixed = []
        for index, peak in enumerate(self.peak_locations):
            if not 0 <= peak < self.sample_count:
                continue
            heights = sorted(channel[peak] for channel in self.channels.values())
            if heights[-1] > 0 and heights[-2] / heights[-1] >= ratio:
                mixed.append(index)
        return tuple(mixed)


def trace_from_seqrecord(record: SeqRecord) -> TraceRecord:
    """从 Biopython ABI ``SeqRecord`` 构造完整 trace 模型。"""
    bases = str(record.seq).upper()
    raw = record.annotations.get("abif_raw", {})
    raw_tags = dict(raw) if isinstance(raw, Mapping) else {}
    warnings: list[str] = []

    qualities = _as_int_tuple(record.letter_annotations.get("phred_quality"))
    if qualities and len(qualities) != len(bases):
        warnings.append("Phred 质量数量与碱基数不一致，已标记为不可用")
        qualities = ()
    elif not qualities:
        warnings.append("文件未提供 Phred 质量")

    peak_locations = _as_int_tuple(raw_tags.get("PLOC2"))
    if not peak_locations:
        peak_locations = _as_int_tuple(raw_tags.get("PLOC1"))
    if peak_locations and len(peak_locations) != len(bases):
        warnings.append("峰位置数量与碱基数不一致，已标记为不可用")
        peak_locations = ()
    elif not peak_locations:
        warnings.append("文件未提供碱基峰位置")

    base_order = _as_base_order(raw_tags.get("FWO_1"))
    channels: dict[str, tuple[int, ...]] = {}
    if base_order:
        for index, base in enumerate(base_order, start=9):
            signal = _as_int_tuple(raw_tags.get(f"DATA{index}"))
            if signal:
                channels[base] = signal
    if set(channels) != set(DNA_BASES):
        warnings.append("文件未提供完整的 A/C/G/T 峰图通道")
        channels = {}
    elif len({len(signal) for signal in channels.values()}) != 1:
        warnings.append("峰图通道长度不一致，已标记为不可用")
        channels = {}

    return TraceRecord(
        bases=bases,
        sample_name=record.name or record.id or "Sanger",
        qualities=qualities,
        peak_locations=peak_locations,
        channels=MappingProxyType(channels),
        raw_tags=MappingProxyType(raw_tags),
        warnings=tuple(warnings),
    )


def load_ab1_trace(filepath: str | Path) -> TraceRecord:
    """读取 ABI/AB1 文件并提取 trace 数据；解析异常保留给 UI 或调用方说明。"""
    record = SeqIO.read(str(filepath), "abi")
    return trace_from_seqrecord(record)
