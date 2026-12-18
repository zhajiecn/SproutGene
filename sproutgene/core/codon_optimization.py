"""物种特异性密码子优化。

完整的 61 个有义密码子使用频率由固定公开参考的完整 CDS 独立计数，
存放在包内 JSON 资源中；菌株、组装、筛选规则、输入摘要和原始计数
随数据保存。分母包括每条 CDS 的末端终止密码子，主映射只含有义项。

默认 ``optimal`` 策略为确定性的“最高频同义密码子”替换，适合可重复的
设计工作流。``weighted`` 策略按目标物种的同义密码子频率抽样，可通过
``seed`` 复现结果。Met、Trp 和终止密码子不会被替换。
"""

from __future__ import annotations

from copy import deepcopy
from functools import lru_cache
from importlib import resources
import json
from random import Random
from typing import Literal
from math import isfinite
from sproutgene.core import data as _data_package


# 标准遗传密码子表
CODON_TO_AA = {
    "ATA": "I", "ATC": "I", "ATT": "I", "ATG": "M",
    "ACA": "T", "ACC": "T", "ACG": "T", "ACT": "T",
    "AAC": "N", "AAT": "N", "AAA": "K", "AAG": "K",
    "AGC": "S", "AGT": "S", "AGA": "R", "AGG": "R",
    "CTA": "L", "CTC": "L", "CTG": "L", "CTT": "L",
    "TTA": "L", "TTG": "L",
    "CCA": "P", "CCC": "P", "CCG": "P", "CCT": "P",
    "CAC": "H", "CAT": "H", "CAA": "Q", "CAG": "Q",
    "CGA": "R", "CGC": "R", "CGG": "R", "CGT": "R",
    "GTA": "V", "GTC": "V", "GTG": "V", "GTT": "V",
    "GCA": "A", "GCC": "A", "GCG": "A", "GCT": "A",
    "GAC": "D", "GAT": "D", "GAA": "E", "GAG": "E",
    "GGA": "G", "GGC": "G", "GGG": "G", "GGT": "G",
    "TCA": "S", "TCC": "S", "TCG": "S", "TCT": "S",
    "TTC": "F", "TTT": "F",
    "TAC": "Y", "TAT": "Y",
    "TGC": "C", "TGT": "C",
    "TGG": "W",
    "TAA": "*", "TAG": "*", "TGA": "*",
}

SENSE_CODONS = frozenset(codon for codon, aa in CODON_TO_AA.items() if aa != "*")
OptimizationStrategy = Literal["optimal", "weighted"]
USAGE_DATASET_FILE = "independent_codon_usage_v1.json"


def _validate_frequencies(frequencies: dict) -> None:
    if not isinstance(frequencies, dict) or set(frequencies) != SENSE_CODONS:
        raise ValueError("密码子频率表必须恰含 61 个有义密码子")
    if any(type(value) not in (int, float) or not isfinite(value) or value <= 0
           for value in frequencies.values()):
        raise ValueError("密码子频率必须为有限正数")


@lru_cache(maxsize=1)
def _usage_dataset() -> dict:
    """读取并校验随包分发的密码子频率数据。"""
    data_file = resources.files(_data_package).joinpath(
        USAGE_DATASET_FILE
    )
    dataset = json.loads(data_file.read_text(encoding="utf-8"))
    species_data = dataset.get("species", {})
    if not species_data:
        raise RuntimeError("密码子使用频率数据缺少 species 字段")

    for species, entry in species_data.items():
        frequencies = entry.get("frequencies", {})
        try:
            _validate_frequencies(frequencies)
        except ValueError as exc:
            raise RuntimeError(f"{species}: {exc}") from exc
    return dataset


def _frequencies(species: str) -> dict[str, float]:
    try:
        return _usage_dataset()["species"][species]["frequencies"]
    except KeyError as exc:
        raise ValueError(
            f"不支持的物种: {species}（可用: {', '.join(get_available_species())}）"
        ) from exc


def _synonymous_codons(aa: str) -> list[str]:
    return [codon for codon, translated in CODON_TO_AA.items() if translated == aa]


def _highest_frequency_codon(aa: str, frequencies: dict[str, float]) -> str:
    """返回最高频同义密码子；频率并列时按 DNA 字母顺序稳定选择。"""
    return max(_synonymous_codons(aa), key=lambda codon: (frequencies[codon], codon))


def _preferred_codons() -> dict[str, dict[str, str]]:
    """兼容旧版公开常量：由完整频率表动态得到各氨基酸最高频密码子。"""
    return {
        species: {
            aa: _highest_frequency_codon(aa, entry["frequencies"])
            for aa in set(CODON_TO_AA.values())
            if aa != "*"
        }
        for species, entry in _usage_dataset()["species"].items()
    }


# 保留给既有调用方使用；终止密码子未纳入完整频率表，故不在此映射中。
PREFERRED_CODONS = _preferred_codons()


def _normalize(seq: str) -> str:
    """去空白并大写，校验 DNA 编码序列。"""
    seq = seq.upper().replace(" ", "").replace("\n", "").replace("\r", "")
    if not seq:
        raise ValueError("输入序列为空")
    if len(seq) % 3 != 0:
        raise ValueError(f"编码序列长度必须是 3 的倍数，当前为 {len(seq)} bp")
    invalid = sorted(set(seq) - set("ATCG"))
    if invalid:
        raise ValueError(f"序列含非 DNA 碱基: {''.join(invalid)}")
    return seq


def _optimize(
    seq: str,
    species: str,
    strategy: OptimizationStrategy,
    seed: int | None,
) -> tuple[str, int]:
    """核心实现：返回 ``(优化后序列, 改动数)``。"""
    return _optimize_using_frequencies(seq, _frequencies(species), strategy, seed)


def _optimize_using_frequencies(seq: str, frequencies: dict[str, float],
                                strategy: OptimizationStrategy, seed: int | None) -> tuple[str, int]:
    """Use the exact selected/saved table; independent of the current default."""
    _validate_frequencies(frequencies)
    if strategy not in ("optimal", "weighted"):
        raise ValueError("不支持的优化策略: %s（可用: optimal, weighted）" % strategy)

    rng = Random(seed) if strategy == "weighted" else None
    result = []
    changes = 0
    for i in range(0, len(seq), 3):
        codon = seq[i:i + 3]
        aa = CODON_TO_AA.get(codon)
        if aa is None:
            raise ValueError(f"无法识别的密码子: {codon}")
        # Met/Trp 只有一个密码子，终止密码子不属于 61 个有义密码子频率表。
        if aa in ("M", "W", "*"):
            replacement = codon
        elif strategy == "optimal":
            replacement = _highest_frequency_codon(aa, frequencies)
        else:
            choices = _synonymous_codons(aa)
            replacement = rng.choices(choices, weights=[frequencies[c] for c in choices])[0]
        result.append(replacement)
        if replacement != codon:
            changes += 1
    return "".join(result), changes


def optimize_codons(
    seq: str,
    species: str = "E. coli",
    strategy: OptimizationStrategy = "optimal",
    seed: int | None = None,
) -> str:
    """对 DNA 编码序列进行密码子优化。

    Parameters
    ----------
    seq
        DNA 编码序列 (5'→3')，长度必须为 3 的倍数。
    species
        目标物种名称（见 :func:`get_available_species`）。
    strategy
        ``"optimal"``（默认）使用各氨基酸最高频同义密码子；``"weighted"``
        按完整使用频率随机抽样。
    seed
        ``weighted`` 策略的可选随机种子，便于复现。
    """
    return _optimize(_normalize(seq), species, strategy, seed)[0]


def optimize_codons_with_stats(
    seq: str,
    species: str = "E. coli",
    strategy: OptimizationStrategy = "optimal",
    seed: int | None = None,
) -> tuple[str, int]:
    """密码子优化，同时返回 ``(优化后序列, 替换密码子数量)``。"""
    return _optimize(_normalize(seq), species, strategy, seed)


def get_available_species() -> list[str]:
    """返回内置完整频率表的物种名称。"""
    return list(_usage_dataset()["species"])


def get_codon_usage(species: str) -> dict[str, float]:
    """返回指定物种的 61 个有义密码子频率（每千密码子）。

    返回的是副本，调用方修改它不会影响后续优化。
    """
    return dict(_frequencies(species))


def get_codon_usage_metadata(species: str) -> dict:
    """返回指定物种的频率表来源和样本量等可追溯元数据。"""
    try:
        entry = _usage_dataset()["species"][species]
    except KeyError as exc:
        raise ValueError(
            f"不支持的物种: {species}（可用: {', '.join(get_available_species())}）"
        ) from exc
    return deepcopy({key: value for key, value in entry.items() if key != "frequencies"})
