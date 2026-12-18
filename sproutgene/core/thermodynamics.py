"""DNA 选区热力学估算的纯核心接口。

本模块只计算给定 DNA 序列在明确反应条件下的 Tm 估算，不推断 PCR 退火温度，
也不依赖 Qt。短序列使用 primer3 的 SantaLucia 最近邻计算；超过其最近邻
长度上限时，primer3 会采用长序列经验式，结果会被显式标记。
"""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite

from sproutgene.core.tasks import TaskCancelled


_DNA_BASES = frozenset("ATCG")
_TM_METHODS = frozenset({"breslauer", "santalucia"})
_SALT_CORRECTION_METHODS = frozenset({"schildkraut", "owczarzy", "santalucia"})


@dataclass(frozen=True)
class TmConditions:
    """传给 primer3 的 Tm 反应条件。

    单位与独立 Primer3 seqtm 入口一致：一价盐、Mg2+、dNTP 均为 mM，DNA 为
    nM，DMSO 为百分比，formamide 为 mol/L。默认值与本项目引物设计的常用
    反应条件一致，并会在 UI 中完整说明。
    """

    mv_conc: float = 50.0
    dv_conc: float = 1.5
    dntp_conc: float = 0.6
    dna_conc: float = 50.0
    dmso_conc: float = 0.0
    dmso_fact: float = 0.6
    formamide_conc: float = 0.0
    annealing_temp_c: float = -10.0
    max_nn_length: int = 60
    tm_method: str = "santalucia"
    salt_corrections_method: str = "santalucia"

    def __post_init__(self):
        nonnegative = {
            "mv_conc": self.mv_conc,
            "dv_conc": self.dv_conc,
            "dntp_conc": self.dntp_conc,
            "dna_conc": self.dna_conc,
            "dmso_conc": self.dmso_conc,
            "dmso_fact": self.dmso_fact,
            "formamide_conc": self.formamide_conc,
        }
        for name, value in nonnegative.items():
            if not isinstance(value, (int, float)) or not isfinite(value) or value < 0:
                raise ValueError(f"{name} 必须为非负有限数")
        if (not isinstance(self.annealing_temp_c, (int, float))
                or not isfinite(self.annealing_temp_c)):
            raise ValueError("annealing_temp_c 必须为有限数")
        if not isinstance(self.max_nn_length, int) or self.max_nn_length < 2:
            raise ValueError("max_nn_length 必须是不小于 2 的整数")
        if self.tm_method not in _TM_METHODS:
            raise ValueError("tm_method 必须为 breslauer 或 santalucia")
        if self.salt_corrections_method not in _SALT_CORRECTION_METHODS:
            raise ValueError("salt_corrections_method 不受支持")

    def description(self) -> str:
        """返回可用于 UI 提示的完整、带单位条件说明。"""
        return (
            f"{self.tm_method.title()} Tm；{self.salt_corrections_method.title()} 盐校正；"
            f"一价盐 {self.mv_conc:g} mM；Mg²⁺ {self.dv_conc:g} mM；"
            f"dNTP {self.dntp_conc:g} mM；DNA {self.dna_conc:g} nM；"
            f"DMSO {self.dmso_conc:g}%；formamide {self.formamide_conc:g} mol/L"
        )


@dataclass(frozen=True)
class TmEstimate:
    """一次 Tm 估算的显示安全结果。"""

    value_celsius: float | None
    method_label: str
    reason: str = ""
    sequence_length: int = 0
    provenance: dict | None = None

    @property
    def is_available(self) -> bool:
        return self.value_celsius is not None


def _normalize_dna(sequence: str) -> str:
    if not isinstance(sequence, str):
        raise TypeError("sequence 必须是字符串")
    return "".join(sequence.split()).upper()


def _calculate_with_engine(sequence: str, conditions: TmConditions, **kwargs):
    """Use an independent process; no Primer3 library is loaded in the host."""
    from sproutgene.core.primer3_service import compute_tm
    return compute_tm(sequence, conditions, **kwargs)


def calculate_tm(sequence: str, conditions: TmConditions = TmConditions(), *,
                 engine_config=None, cancellation_token=None) -> TmEstimate:
    """按明确条件计算 DNA 序列 Tm，返回适合直接显示的受控结果。

    空白字符会被删除。空、单碱基和含非 A/T/C/G 的序列不会调用 primer3，
    因为其数值没有本功能需要的物理解释或会导致底层异常。
    """
    normalized = _normalize_dna(sequence)
    length = len(normalized)
    if length < 2:
        return TmEstimate(None, "Tm 不可计算", "选区过短，Tm 无物理解释", length)
    invalid = sorted(set(normalized) - _DNA_BASES)
    if invalid:
        return TmEstimate(
            None, "Tm 不可计算",
            f"含非 A/T/C/G 碱基: {''.join(invalid)}", length,
        )
    method_label = (
        ("SantaLucia" if conditions.tm_method == "santalucia" else "Breslauer")
        + " 最近邻法"
        if length <= conditions.max_nn_length
        else "长选区经验式估算"
    )
    try:
        computed = _calculate_with_engine(normalized, conditions, engine_config=engine_config,
                                          cancellation_token=cancellation_token)
        value = computed.value_celsius
    except TaskCancelled:
        raise
    except Exception as exc:
        return TmEstimate(None, "Tm 不可计算", f"primer3 计算失败: {exc}", length)
    if not isfinite(value):
        return TmEstimate(None, "Tm 不可计算", "primer3 返回非有限数值", length)
    return TmEstimate(value, method_label, sequence_length=length, provenance=computed.provenance)
