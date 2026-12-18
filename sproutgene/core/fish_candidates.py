"""F1 RNA-FISH candidate enumeration and explicitly scoped RNA/DNA thermodynamics.

No background search or probe-set selection happens in this module. Coordinates
are transcript-relative, zero-based, half-open; RNA is biological 5'->3'.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from hashlib import sha256
import json
import math

from Bio.SeqUtils import MeltingTemp as mt

from sproutgene.core.design_workspace import FishTarget


RULE_VERSION = "fish_candidate_rules_v1"
BASELINE_MODEL = "rdna_nn_1m_sugimoto1995_biopython187"
LOW_SALT_MODEL = "rdna_nn_100mm_banerjee2020_corr2021"
CORRECTION_URL = "https://pmc.ncbi.nlm.nih.gov/articles/PMC8561253/"
_DNA_COMPLEMENT = str.maketrans("ACGU", "TGCA")

# Corrected Table 2, Banerjee et al. NAR 2020 with the 2021 erratum.
# Each entry is (Delta H kcal/mol, Delta S cal/(mol K)).
_LOW_SALT_NN = {
    "AA": (-7.8, -22.9), "AC": (-10.1, -27.7), "AG": (-9.4, -26.1), "AU": (-5.8, -17.4),
    "CA": (-9.8, -27.7), "CC": (-9.5, -25.1), "CG": (-9.0, -24.5), "CU": (-6.1, -18.4),
    "GA": (-8.6, -22.9), "GC": (-10.6, -27.7), "GG": (-13.3, -35.5), "GU": (-9.3, -25.5),
    "UA": (-6.6, -19.7), "UC": (-6.5, -16.4), "UG": (-8.9, -23.5), "UU": (-7.4, -24.5),
}


def _stable_json(value: object) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)


@dataclass(frozen=True)
class FishDesignRules:
    lengths_nt: tuple[int, ...] = (20,)
    gc_min_percent: float = 35.0
    gc_max_percent: float = 65.0
    max_homopolymer_nt: int = 4
    allowed_regions: tuple[tuple[int, int], ...] = ()
    excluded_regions: tuple[tuple[int, int], ...] = ()
    version: str = RULE_VERSION

    def __post_init__(self):
        if (not self.lengths_nt or tuple(sorted(set(self.lengths_nt))) != self.lengths_nt
                or any(type(n) is not int or not 18 <= n <= 22 for n in self.lengths_nt)):
            raise ValueError("探针长度必须是 18–22 nt 的非空升序集合")
        if (not 0 <= self.gc_min_percent <= self.gc_max_percent <= 100
                or type(self.max_homopolymer_nt) is not int or self.max_homopolymer_nt < 1):
            raise ValueError("GC 或同聚物阈值无效")
        if not self.version:
            raise ValueError("规则版本不能为空")


@dataclass(frozen=True)
class FishHybridizationConditions:
    model_id: str = BASELINE_MODEL
    probe_concentration_nM: float = 4000.0
    target_concentration_nM: float = 4000.0
    sodium_mM: float = 1000.0
    phosphate_mM: float = 0.0
    edta_mM: float = 0.0
    ph: float | None = None
    formamide_percent_vv: float = 0.0
    potassium_mM: float = 0.0
    magnesium_mM: float = 0.0
    dmso_percent_vv: float = 0.0
    modified: bool = False
    matched_duplex: bool = True

    def __post_init__(self):
        numbers = (self.probe_concentration_nM, self.target_concentration_nM,
                   self.sodium_mM, self.phosphate_mM, self.edta_mM,
                   self.formamide_percent_vv, self.potassium_mM,
                   self.magnesium_mM, self.dmso_percent_vv)
        if any(not isinstance(n, (int, float)) or not math.isfinite(n) or n < 0 for n in numbers):
            raise ValueError("浓度与百分比必须为非负有限数")
        if (self.probe_concentration_nM <= 0 or self.phosphate_mM < 0
                or self.formamide_percent_vv > 100 or self.dmso_percent_vv > 100):
            raise ValueError("探针浓度或化学百分比无效")
        if self.ph is not None and (not math.isfinite(self.ph) or not 0 < self.ph <= 14):
            raise ValueError("pH 无效")
        if not isinstance(self.modified, bool) or not isinstance(self.matched_duplex, bool):
            raise ValueError("修饰与配对标志必须是布尔值")


@dataclass(frozen=True)
class ThermoResult:
    status: str
    model_id: str
    tm_celsius: float | None
    delta_h_kcal_mol: float | None
    delta_s_cal_mol_k: float | None
    delta_g37_kcal_mol: float | None
    reason: str | None = None
    scope: str = "reference_only"


def _low_salt_parameters(rna: str) -> tuple[float, float, float]:
    h = sum(_LOW_SALT_NN[rna[i:i + 2]][0] for i in range(len(rna) - 1))
    s = sum(_LOW_SALT_NN[rna[i:i + 2]][1] for i in range(len(rna) - 1))
    # Table 2 says a GC initiation applies when *either* terminal pair is GC.
    s += -6.4 if rna[0] in "GC" or rna[-1] in "GC" else -8.4
    g37 = h - 310.15 * s / 1000
    return h, s, g37


def calculate_hybrid_tm(rna: str, conditions: FishHybridizationConditions) -> ThermoResult:
    """Return a number only in a verified calculation domain, never a FISH assay Tm."""
    model = conditions.model_id
    fail = lambda status, reason: ThermoResult(status, model, None, None, None, None, reason)
    if not rna or set(rna) - set("ACGU"):
        return fail("thermo_unavailable", "ambiguous_or_invalid_base")
    if not conditions.matched_duplex or conditions.modified:
        return fail("thermo_unavailable", "mismatch_or_modification_unvalidated")
    if (conditions.formamide_percent_vv or conditions.dmso_percent_vv or
            conditions.potassium_mM or conditions.magnesium_mM):
        return fail("thermo_unavailable", "mixed_salt_or_additive_unvalidated")
    if conditions.target_concentration_nM > conditions.probe_concentration_nM:
        return fail("thermo_unavailable", "target_exceeds_probe_concentration")

    if model == BASELINE_MODEL:
        if (conditions.sodium_mM != 1000 or conditions.phosphate_mM != 0
                or conditions.edta_mM != 0 or conditions.ph is not None):
            return fail("thermo_unavailable", "baseline_buffer_mismatch")
        # Biopython expects the complementary DNA in alignment order (3'->5').
        tm = mt.Tm_NN(rna, c_seq=rna.translate(_DNA_COMPLEMENT),
                      nn_table=mt.R_DNA_NN1, dnac1=conditions.probe_concentration_nM,
                      dnac2=conditions.target_concentration_nM, Na=1000,
                      saltcorr=0, selfcomp=False, check=True, strict=True)
        return ThermoResult("calculated_reference_only", model, tm, None, None, None)

    if model == LOW_SALT_MODEL:
        if (conditions.sodium_mM != 100 or conditions.phosphate_mM != 10
                or conditions.edta_mM != 1 or conditions.ph != 7):
            return fail("thermo_unavailable", "low_salt_buffer_mismatch")
        if (conditions.probe_concentration_nM != 4000 or
                conditions.target_concentration_nM != 4000):
            return fail("thermo_unavailable", "low_salt_concentration_unvalidated")
        if not 6 <= len(rna) <= 14:
            return fail("model_validation_failed", "outside_validated_short_duplex_domain")
        h, s, g37 = _low_salt_parameters(rna)
        # Non-self-complementary duplex: paper's 8 uM total => Ct/4 = 2 uM.
        effective_molar = (conditions.probe_concentration_nM +
                           conditions.target_concentration_nM) * 1e-9 / 4
        tm = (1000 * h) / (s + 1.987 * math.log(effective_molar)) - 273.15
        return ThermoResult("calculated_reference_only", model, tm, h, s, g37)
    return fail("thermo_unavailable", "unknown_model")


@dataclass(frozen=True)
class CandidateWindow:
    candidate_id: str
    start0: int
    end0: int
    target_window_rna: str
    probe_5to3_dna: str | None
    gc_percent: float | None
    max_homopolymer_nt: int | None
    eligible_for_next_stage: bool
    rejection_reasons: tuple[str, ...]
    thermo: ThermoResult


@dataclass(frozen=True)
class CandidateReport:
    schema_version: str
    report_id: str
    target_sha256: str
    target_identity: dict
    rules: FishDesignRules
    conditions: FishHybridizationConditions
    status: str
    background_status: str
    windows: tuple[CandidateWindow, ...]
    counts: dict
    target_length_nt: int = 0

    def to_dict(self) -> dict:
        return asdict(self)


def _validate_regions(regions: tuple[tuple[int, int], ...], length: int):
    for region in regions:
        if (not isinstance(region, (tuple, list)) or len(region) != 2
                or type(region[0]) is not int or type(region[1]) is not int
                or not 0 <= region[0] < region[1] <= length):
            raise ValueError("允许/排除区域必须是靶转录本内的 0-based 半开区间")


def _homopolymer_max(seq: str) -> int:
    longest = current = 0
    previous = ""
    for base in seq:
        current = current + 1 if base == previous else 1
        longest = max(longest, current)
        previous = base
    return longest


def generate_candidates(target: FishTarget, rules: FishDesignRules = FishDesignRules(),
                        conditions: FishHybridizationConditions = FishHybridizationConditions()) -> CandidateReport:
    """Enumerate all linear windows in stable (start, length) order and retain reasons."""
    rna = target.target_sequence
    _validate_regions(rules.allowed_regions, len(rna))
    _validate_regions(rules.excluded_regions, len(rna))
    windows = []
    for start in range(len(rna)):
        for size in rules.lengths_nt:
            end = start + size
            if end > len(rna):
                continue
            segment = rna[start:end]
            reasons = []
            if rules.allowed_regions and not any(a <= start and end <= b for a, b in rules.allowed_regions):
                reasons.append("outside_allowed_region")
            if any(start < b and a < end for a, b in rules.excluded_regions):
                reasons.append("masked_region")
            ambiguous = bool(set(segment) - set("ACGU"))
            if ambiguous:
                reasons.append("ambiguous_base")
            gc = 100 * sum(base in "GC" for base in segment) / size if not ambiguous else None
            repeat = _homopolymer_max(segment) if not ambiguous else None
            if gc is not None and not rules.gc_min_percent <= gc <= rules.gc_max_percent:
                reasons.append("gc_out_of_range")
            if repeat is not None and repeat > rules.max_homopolymer_nt:
                reasons.append("low_complexity")
            thermo = calculate_hybrid_tm(segment, conditions)
            if thermo.status != "calculated_reference_only":
                reasons.append(thermo.status)
            probe = segment.translate(_DNA_COMPLEMENT)[::-1] if not ambiguous else None
            identity = {
                "target_sha256": target.sequence_sha256,
                "source_database": target.source_database,
                "accession_version": target.accession_version,
                "transcript_id": target.transcript_id,
                "source_mapping": [asdict(part) for part in target.source_mapping],
                "start0": start, "end0": end,
                "probe_5to3_dna": probe,
                "rules": asdict(rules),
            }
            cid = sha256(_stable_json(identity).encode()).hexdigest()[:24]
            windows.append(CandidateWindow(cid, start, end, segment, probe, gc, repeat,
                                           not reasons, tuple(reasons), thermo))
    counts = {"enumerated": len(windows), "eligible_for_next_stage": sum(w.eligible_for_next_stage for w in windows)}
    for window in windows:
        for reason in window.rejection_reasons:
            counts[reason] = counts.get(reason, 0) + 1
    report_identity = {"target_sha256": target.sequence_sha256,
                       "source_database": target.source_database,
                       "accession_version": target.accession_version,
                       "transcript_id": target.transcript_id,
                       "source_mapping": [asdict(part) for part in target.source_mapping],
                       "rules": asdict(rules), "conditions": asdict(conditions)}
    report_id = sha256(_stable_json(report_identity).encode()).hexdigest()
    return CandidateReport("fish_f1_report_v1", report_id, target.sequence_sha256,
                           {"name": target.name, "source_database": target.source_database,
                            "accession_version": target.accession_version,
                            "transcript_id": target.transcript_id,
                            "taxon_id": target.taxon_id,
                            "source_mapping": [asdict(part) for part in target.source_mapping]}, rules, conditions,
                           "draft_unchecked", "background_unavailable", tuple(windows), counts, len(rna))
