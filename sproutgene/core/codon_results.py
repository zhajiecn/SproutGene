"""Auditable whole-molecule codon optimization results.

The selected CDS is rewritten synonymously in its biological 5'->3' order.
Unchanged annotations keep their coordinates; changed overlapping annotations
are omitted unless they are the selected CDS and its protein is unchanged.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from hashlib import sha256
from importlib import resources
from math import exp, log, isfinite
from pathlib import Path
import json
from uuid import uuid4

from Bio.Seq import Seq
from Bio.SeqFeature import ExactPosition
from Bio.SeqRecord import SeqRecord

from sproutgene.core.codon_optimization import (
    CODON_TO_AA, USAGE_DATASET_FILE,
    _optimize_using_frequencies, _validate_frequencies,
)
from sproutgene.core.design_workspace import DesignWorkspace
from sproutgene.core.project_model import SequenceProject
from sproutgene.core.sgene_format import (
    _deserialize_feature, _serialize_feature, export_sgene,
)
from sproutgene.core.tasks import CancellationToken
from sproutgene.core import data as _data_package


MODEL = "sproutgene.codon_optimization.v1"
PROVENANCE_KEY = "sproutgene_codon_result"
_COMPLEMENT = str.maketrans("ACGT", "TGCA")
# Keep the result model's host contract independent of the current data file.
# Historical snapshot validation must not load a replacement/default table.
_MODEL_SPECIES = ("E. coli", "Human", "S. cerevisiae", "P. pastoris")


@dataclass(frozen=True)
class CodonParameters:
    species: str = "E. coli"
    weighted_variants: int = 3
    seed: int = 20260930
    gc_min: float = 0.0
    gc_max: float = 100.0

    def __post_init__(self):
        if self.species not in _MODEL_SPECIES:
            raise ValueError("不支持的目标物种")
        if type(self.weighted_variants) is not int or not 0 <= self.weighted_variants <= 8:
            raise ValueError("加权候选数须为 0–8")
        if type(self.seed) is not int or not 0 <= self.seed <= 2_147_483_647:
            raise ValueError("随机种子须为 0–2147483647")
        if not (0 <= self.gc_min <= self.gc_max <= 100):
            raise ValueError("GC 范围须满足 0 ≤ 下限 ≤ 上限 ≤ 100")


def _one_qualifier(feature, key, default):
    value = feature.qualifiers.get(key, default)
    if isinstance(value, list):
        if len(value) != 1:
            raise ValueError(f"CDS 的 {key} 限定值不唯一")
        value = value[0]
    return value


def _source_snapshot(record, feature_index, source_file, project):
    if not isinstance(record, SeqRecord) or not str(record.seq):
        raise ValueError("请先打开含 DNA 的项目")
    if len(record) > 50_000:
        raise ValueError("本批限制完整分子最多 50,000 bp")
    if record.annotations.get("topology", "linear") not in ("linear", "circular"):
        raise ValueError("来源分子拓扑须为 linear 或 circular")
    if type(feature_index) is not int or not 0 <= feature_index < len(record.features):
        raise ValueError("请选择有效 CDS")
    feature = record.features[feature_index]
    if feature.type != "CDS":
        raise ValueError("只能优化 CDS 特征")
    if feature.location is None or feature.location.strand not in (1, -1):
        raise ValueError("CDS 必须有明确的正向或反向链")
    if any(type(part.start) is not ExactPosition or type(part.end) is not ExactPosition
           or part.ref or part.ref_db or part.strand != feature.location.strand
           or not 0 <= int(part.start) < int(part.end) <= len(record)
           for part in feature.location.parts):
        raise ValueError("CDS 含模糊、外部或不一致的分段位置，暂不能安全优化")
    if len(feature.location.parts) > 1 and feature.location.operator != "join":
        raise ValueError("仅支持按顺序 join 的分段 CDS")
    if str(_one_qualifier(feature, "codon_start", "1")) != "1":
        raise ValueError("当前仅支持 codon_start=1 的完整阅读框")
    if str(_one_qualifier(feature, "transl_table", "1")) != "1":
        raise ValueError("当前仅支持标准遗传密码表 transl_table=1")
    if any(key in feature.qualifiers for key in
           ("pseudo", "pseudogene", "transl_except", "ribosomal_slippage")):
        raise ValueError("含伪基因或特殊翻译限定的 CDS 不能按标准模型优化")
    positions = list(feature.location)
    if len(positions) < 3 or len(positions) % 3:
        raise ValueError("CDS 提取长度须为 3 的倍数且至少 3 bp")
    if len(set(positions)) != len(positions):
        raise ValueError("CDS 分段位置不能重叠")
    source_sequence = str(record.seq).upper()
    coding = str(feature.extract(Seq(source_sequence))).upper()
    if set(coding) - set("ATCG"):
        raise ValueError("CDS 含不确定碱基，不能可靠优化")
    protein = "".join(CODON_TO_AA[coding[i:i + 3]] for i in range(0, len(coding), 3))
    if "*" in protein[:-1]:
        raise ValueError("CDS 含内部终止密码子")
    annotated = feature.qualifiers.get("translation")
    if annotated is not None:
        value = "".join(annotated) if isinstance(annotated, list) else str(annotated)
        if "".join(value.split()).upper() != protein.rstrip("*"):
            raise ValueError("CDS translation 注释与标准密码表翻译不一致；请核对起始密码子和遗传密码表")
    features = [_serialize_feature(item, i) for i, item in enumerate(record.features)]
    source_path = Path(source_file).resolve() if source_file else None
    if source_path and not source_path.is_file():
        raise ValueError("来源文件不存在，请重新打开项目")
    snapshot = {
        "name": record.name, "record_id": record.id,
        "sequence": source_sequence, "topology": record.annotations.get("topology", "linear"),
        "features": features, "selected_feature_index": feature_index,
        "source_file": str(source_path) if source_path else "",
        "source_file_sha256": sha256(source_path.read_bytes()).hexdigest() if source_path else "",
        "project_id": project.project_id if project else "",
        "version_id": project.current.version_id if project else "",
        "sequence_sha256": sha256(source_sequence.encode()).hexdigest(),
        "coding_sequence": coding, "protein": protein,
    }
    snapshot["snapshot_sha256"] = _snapshot_hash(snapshot)
    return snapshot, positions


def _snapshot_hash(source):
    payload = {k: v for k, v in source.items() if k != "snapshot_sha256"}
    return sha256(json.dumps(payload, ensure_ascii=False, sort_keys=True,
                             separators=(",", ":")).encode()).hexdigest()


def _make_usage_snapshot(species):
    table_bytes = resources.files(_data_package).joinpath(USAGE_DATASET_FILE).read_bytes()
    dataset = json.loads(table_bytes)
    entry = dataset["species"][species]
    snapshot = {"schema": 1, "species": species,
                "frequencies": deepcopy(entry["frequencies"]),
                "metadata": {k: deepcopy(v) for k, v in entry.items() if k != "frequencies"},
                "source": deepcopy(dataset["source"]), "unit": dataset["unit"],
                "dataset_id": dataset["dataset_id"],
                "dataset_sha256": sha256(table_bytes).hexdigest()}
    snapshot["snapshot_sha256"] = _snapshot_hash(snapshot)
    return snapshot


def _validate_usage_snapshot(snapshot, species):
    if (type(snapshot.get("schema")) is not int or snapshot.get("schema") != 1
            or snapshot.get("species") != species
            or _snapshot_hash(snapshot) != snapshot["snapshot_sha256"]
            or not isinstance(snapshot["metadata"], dict)
            or not isinstance(snapshot["source"], dict)
            or not isinstance(snapshot["unit"], str)
            or not isinstance(snapshot["dataset_id"], str)
            or len(snapshot["dataset_sha256"]) != 64
            or any(c not in '0123456789abcdef' for c in snapshot["dataset_sha256"])):
        raise ValueError("Saved usage snapshot is invalid")
    _validate_frequencies(snapshot["frequencies"])


def _relative_index(coding, frequencies):
    values = []
    for i in range(0, len(coding), 3):
        codon = coding[i:i + 3]
        aa = CODON_TO_AA[codon]
        if aa == "*":
            continue
        best = max(frequencies[c] for c, letter in CODON_TO_AA.items() if letter == aa)
        values.append(log(frequencies[codon] / best))
    return round(exp(sum(values) / len(values)), 6) if values else 1.0


def _feature_audit(source, changed_positions):
    retained, audit = [], []
    for i, data in enumerate(source["features"]):
        feature = _deserialize_feature(data, i)
        if i == source["selected_feature_index"]:
            retained.append(deepcopy(data))
            audit.append({"index": i, "type": feature.type, "status": "preserved",
                          "reason": "selected_CDS_protein_unchanged"})
        elif feature.location is None or changed_positions.isdisjoint(feature.location):
            retained.append(deepcopy(data))
            audit.append({"index": i, "type": feature.type, "status": "preserved",
                          "reason": "sequence_unchanged_at_location"})
        else:
            audit.append({"index": i, "type": feature.type, "status": "omitted",
                          "reason": "overlaps_changed_bases_requires_review"})
    return retained, audit


def simulate_codon_results(record, feature_index, parameters=None, *, source_file="",
                           project=None, cancellation_token=None, _usage_snapshot=None):
    params = parameters or CodonParameters()
    token = cancellation_token or CancellationToken()
    token.raise_if_cancelled()
    source, positions = _source_snapshot(record, feature_index, source_file, project)
    coding = source["coding_sequence"]
    usage = deepcopy(_usage_snapshot) if _usage_snapshot is not None else _make_usage_snapshot(params.species)
    _validate_usage_snapshot(usage, params.species)
    frequencies = usage["frequencies"]
    metadata = usage["metadata"]
    baseline = {"gc_percent": round(100 * (coding.count("G") + coding.count("C")) / len(coding), 3),
                "relative_frequency_index": _relative_index(coding, frequencies)}
    rows, seen, rejected = [], set(), []
    strategies = [("optimal", None)] + [("weighted", params.seed + i) for i in range(params.weighted_variants)]
    for strategy, seed in strategies:
        token.raise_if_cancelled()
        optimized = _optimize_using_frequencies(coding, frequencies, strategy, seed)[0]
        if optimized == coding:
            rejected.append({"strategy": strategy, "seed": seed, "reason": "与原 CDS 相同"})
            continue
        if optimized in seen:
            rejected.append({"strategy": strategy, "seed": seed, "reason": "与已列候选重复"})
            continue
        gc = round(100 * (optimized.count("G") + optimized.count("C")) / len(optimized), 3)
        if not params.gc_min <= gc <= params.gc_max:
            rejected.append({"strategy": strategy, "seed": seed, "reason": f"CDS GC {gc}% 超出范围"})
            continue
        protein = "".join(CODON_TO_AA[optimized[i:i + 3]] for i in range(0, len(optimized), 3))
        if protein != source["protein"] or len(optimized) != len(coding):
            raise ValueError("候选未通过蛋白或长度一致性核验")
        bases = list(source["sequence"])
        changed_positions = set()
        substitutions = []
        for i in range(0, len(coding), 3):
            before, after = coding[i:i + 3], optimized[i:i + 3]
            if before != after:
                substitutions.append({"codon_index1": i // 3 + 1, "amino_acid": CODON_TO_AA[before],
                                      "before": before, "after": after,
                                      "before_per_thousand": frequencies.get(before),
                                      "after_per_thousand": frequencies.get(after)})
            for offset, base in enumerate(after):
                pos = positions[i + offset]
                genomic_base = base if record.features[feature_index].location.strand == 1 else base.translate(_COMPLEMENT)
                if bases[pos] != genomic_base:
                    changed_positions.add(pos)
                    bases[pos] = genomic_base
        product_sequence = "".join(bases)
        retained, audit = _feature_audit(source, changed_positions)
        check_feature = _deserialize_feature(source["features"][feature_index], feature_index)
        if str(check_feature.extract(Seq(product_sequence))).upper() != optimized:
            raise ValueError("CDS 坐标映射与反向链核验失败")
        rows.append({"candidate_id": f"COD-{len(rows)+1:03d}", "strategy": strategy, "seed": seed,
                     "sequence": product_sequence, "coding_sequence": optimized, "protein": protein,
                     "changed_codons": len(substitutions), "changed_bases": len(changed_positions),
                     "gc_percent": gc, "relative_frequency_index": _relative_index(optimized, frequencies),
                     "substitutions": substitutions, "features": retained, "annotation_audit": audit})
        seen.add(optimized)
    message = (f"生成 {len(rows)} 个互异且满足约束的候选；{len(rejected)} 次尝试未列入。"
               if rows else "没有满足当前规则的优化候选；请检查同义密码子、GC 范围和过滤原因。")
    return {"schema": 2, "model": MODEL, "parameters": asdict(params), "source": source,
            "usage_metadata": metadata, "usage_source": deepcopy(usage["source"]),
            "usage_dataset_sha256": usage["dataset_sha256"],
            "usage_unit": usage["unit"], "usage_snapshot": usage,
            "baseline": baseline, "products": rows, "rejected": rejected, "message": message}


def product_document(report, index):
    if report.get("model") != MODEL or type(index) is not int or not 0 <= index < len(report["products"]):
        raise ValueError("请选择有效的密码子优化候选")
    row = deepcopy(report["products"][index])
    provenance = {key: deepcopy(report[key]) for key in
                  ("schema", "model", "parameters", "source", "usage_metadata", "usage_source",
                   "usage_dataset_sha256", "baseline")}
    if report["schema"] == 2:
        provenance.update({key: deepcopy(report[key]) for key in ("usage_unit", "usage_snapshot")})
    provenance.update({"product": row, "candidate_count": len(report["products"]),
                       "selected_index0": index, "created_utc": datetime.now(timezone.utc).isoformat(),
                       "experimental_status": "not_tested"})
    rec = SeqRecord(Seq(row["sequence"]), id=row["candidate_id"], name=row["candidate_id"],
                    description=f"Predicted codon optimization; model={MODEL}",
                    annotations={"molecule_type": "DNA", "topology": report["source"]["topology"],
                                 PROVENANCE_KEY: provenance})
    rec.features = [_deserialize_feature(data, i) for i, data in enumerate(row["features"])]
    project = SequenceProject.create(f"{row['candidate_id']}-{uuid4().hex}",
                                     row["sequence"], report["source"]["topology"])
    return rec, project, DesignWorkspace()


def save_product(report, index, filepath):
    target = Path(filepath).resolve()
    source_file = report["source"].get("source_file")
    if source_file and target == Path(source_file).resolve():
        raise ValueError("优化产物须保存为独立项目，不能覆盖来源文件")
    if source_file:
        path = Path(source_file)
        if not path.is_file() or sha256(path.read_bytes()).hexdigest() != report["source"]["source_file_sha256"]:
            raise ValueError("来源文件已变化，请重新生成候选")
    if target.exists():
        raise ValueError("目标文件已存在，请选择新的独立文件名")
    rec, project, workspace = product_document(report, index)
    if "完整优化记录与当前序列一致" not in provenance_summary(rec):
        raise ValueError("所选候选或来源审计不一致，请重新生成")
    export_sgene(rec, str(target), project=project, design_workspace=workspace)
    return rec


def _validate_structural_product(data):
    """Check source, synonymous rewrite and annotation audit without a table.

    Schema1 did not snapshot its frequencies. These checks are intentionally
    narrower than re-running its preference/weighted selection or index values.
    """
    source = data["source"]
    if (_snapshot_hash(source) != source["snapshot_sha256"]
            or sha256(source["sequence"].encode()).hexdigest() != source["sequence_sha256"]):
        raise ValueError("source hash")
    features = [_deserialize_feature(f, i) for i, f in enumerate(source["features"])]
    original = SeqRecord(Seq(source["sequence"]), id=source["record_id"], name=source["name"],
                         features=features, annotations={"topology": source["topology"]})
    checked, positions = _source_snapshot(original, source["selected_feature_index"], "", None)
    if checked["coding_sequence"] != source["coding_sequence"] or checked["protein"] != source["protein"]:
        raise ValueError("source coding sequence/protein")
    params = CodonParameters(**data["parameters"])
    product = data["product"]
    sequence = product["sequence"]
    index, count = data["selected_index0"], data["candidate_count"]
    if (type(index) is not int or type(count) is not int or not 0 <= index < count
            or not 1 <= count <= params.weighted_variants + 1
            or product["candidate_id"] != f"COD-{index+1:03d}"
            or len(sequence) != len(source["sequence"]) or set(sequence) - set("ACGT")):
        raise ValueError("product structure")
    selected = features[source["selected_feature_index"]]
    coding = str(selected.extract(Seq(sequence))).upper()
    protein = "".join(CODON_TO_AA[coding[i:i+3]] for i in range(0, len(coding), 3))
    if (coding != product["coding_sequence"] or protein != product["protein"]
            or protein != source["protein"] or len(coding) != len(source["coding_sequence"])):
        raise ValueError("product coding sequence/protein")
    changed = {i for i, (a, b) in enumerate(zip(source["sequence"], sequence)) if a != b}
    if not changed.issubset(positions) or len(changed) != product["changed_bases"]:
        raise ValueError("changed bases")
    expected = []
    for i in range(0, len(coding), 3):
        before, after = source["coding_sequence"][i:i+3], coding[i:i+3]
        if CODON_TO_AA[before] == "*" and before != after:
            raise ValueError("terminal stop changed")
        if before != after:
            expected.append({"codon_index1": i//3+1, "amino_acid": CODON_TO_AA[before],
                             "before": before, "after": after})
    if (not expected or len(expected) != product["changed_codons"]
            or [{k: item[k] for k in ("codon_index1", "amino_acid", "before", "after")}
                for item in product["substitutions"]] != expected):
        raise ValueError("substitution audit")
    retained, audit = _feature_audit(source, changed)
    if retained != product["features"] or audit != product["annotation_audit"]:
        raise ValueError("annotation audit")
    gc = round(100*(coding.count("G")+coding.count("C"))/len(coding), 3)
    original_gc = round(100*(source["coding_sequence"].count("G")+source["coding_sequence"].count("C"))/len(coding), 3)
    if (gc != product["gc_percent"] or not params.gc_min <= gc <= params.gc_max
            or original_gc != data["baseline"]["gc_percent"]):
        raise ValueError("GC audit")
    strategy, seed = product["strategy"], product["seed"]
    if (strategy == "optimal" and seed is not None
            or strategy == "weighted" and (type(seed) is not int or not params.seed <= seed < params.seed+params.weighted_variants)
            or strategy not in ("optimal", "weighted")):
        raise ValueError("strategy/seed")
    for value in (product["relative_frequency_index"], data["baseline"]["relative_frequency_index"]):
        if type(value) not in (int, float) or not isfinite(value) or not 0 <= value <= 1:
            raise ValueError("index value")
    for item in product["substitutions"]:
        for key in ("before_per_thousand", "after_per_thousand"):
            value = item[key]
            if type(value) not in (int, float) or not isfinite(value) or value <= 0:
                raise ValueError("historical frequency value")
    digest = data["usage_dataset_sha256"]
    if (not isinstance(data["usage_metadata"], dict) or not isinstance(data["usage_source"], dict)
            or not isinstance(digest, str) or len(digest) != 64
            or any(c not in "0123456789abcdef" for c in digest)):
        raise ValueError("historical usage identity")
    return original, params


def provenance_summary(record):
    data = record.annotations.get(PROVENANCE_KEY)
    if data is None:
        return ""
    try:
        schema = data["schema"]
        if type(schema) is not int or schema not in (1, 2) or data["model"] != MODEL:
            raise ValueError("model")
        original, params = _validate_structural_product(data)
        source = data["source"]
        product = data["product"]
        index = data["selected_index0"]
        if schema == 2:
            usage = data["usage_snapshot"]
            _validate_usage_snapshot(usage, params.species)
            if (usage["dataset_sha256"] != data["usage_dataset_sha256"]
                    or usage["metadata"] != data["usage_metadata"]
                    or usage["source"] != data["usage_source"]
                    or usage["unit"] != data["usage_unit"]):
                raise ValueError("usage snapshot aliases")
            # Recompute using the saved full61 table. No default table, source
            # file or online resource is read when opening historical projects.
            report = simulate_codon_results(original, source["selected_feature_index"],
                                            params, _usage_snapshot=usage)
            if (report["baseline"] != data["baseline"]
                    or len(report["products"]) != data["candidate_count"]
                    or report["products"][index] != product):
                raise ValueError("candidate mismatch")
        historical = (str(record.seq).upper() != product["sequence"]
                      or record.annotations.get("topology") != source["topology"]
                      or [_serialize_feature(f, i) for i, f in enumerate(record.features)] != product["features"])
        summary = (f"密码子优化来源：{source['name']} / CDS #{source['selected_feature_index']+1}；"
                   f"{data['parameters']['species']}；方案 {index+1}/{data['candidate_count']}；"
                   f"替换 {product['changed_codons']} 个密码子；蛋白序列保持一致。\n")
        if schema == 1:
            return (summary + "历史 schema1 记录未保存完整频率表；已核验序列、蛋白及注释审计，无法完整重算原优化候选。\n"
                    + ("当前序列/拓扑已编辑；优化记录属于历史推导。" if historical
                       else "历史优化记录与当前序列一致；实验状态 not_tested。"))
        return (summary + ("当前序列/拓扑已编辑；优化记录属于历史推导。" if historical
                           else "完整优化记录与当前序列一致；按已保存频率表核验，实验状态 not_tested。"))
    except (KeyError, TypeError, ValueError, IndexError, AttributeError, OSError, OverflowError):
        return "密码子优化来源记录版本不支持或无效，未解释为当前推导结果。"
