"""Immutable, strictly validated local DNA feature templates (schema 1).

No Qt, document mutation or implicit biological function inference occurs here.
Coordinates are exact local half-open intervals in biological source order.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from datetime import datetime, timezone
import hashlib
import json
import re
import unicodedata
from uuid import UUID, uuid4

from Bio.SeqFeature import CompoundLocation, ExactPosition, FeatureLocation

from sproutgene.core.sequence_search import normalize_search_query

FORMAT = "sproutgene.feature_templates"
SCHEMA_VERSION = 1
MAX_TEMPLATES = 200
MAX_FILE_BYTES = 5 * 1024 * 1024
MAX_SEQUENCE_LENGTH = 10_000
MAX_QUALIFIER_BYTES = 100 * 1024
APPLIED_QUALIFIERS = frozenset({"note", "gene", "product", "function", "db_xref"})
_HASH = re.compile(r"[0-9a-f]{64}\Z")
_TYPE = re.compile(r"[A-Za-z0-9_'\-]{1,80}\Z")


class TemplateValidationError(ValueError):
    """Invalid or unsupported schema, sequence or source geometry."""


def _fields(value, required, label):
    if not isinstance(value, dict) or set(value) != set(required):
        raise TemplateValidationError(f"{label}字段不完整或包含未知字段")


def _integer(value, label, minimum=1):
    if type(value) is not int or value < minimum:
        raise TemplateValidationError(f"{label}必须是不小于 {minimum} 的整数")


def _text(value, label, maximum=80):
    if (not isinstance(value, str) or not 1 <= len(value) <= maximum
            or any(unicodedata.category(c) in {"Cc", "Cf", "Cs"} for c in value)):
        raise TemplateValidationError(f"{label}需为 1–{maximum} 个字符且不能含控制字符")
    return value


def normalize_template_name(value):
    if not isinstance(value, str):
        raise TemplateValidationError("模板名称必须是字符串")
    # Validate control characters before stripping: a newline is not a harmless name.
    if any(unicodedata.category(c) in {"Cc", "Cf", "Cs"} for c in value):
        raise TemplateValidationError("模板名称不能含控制字符")
    return _text(unicodedata.normalize("NFC", value.strip()), "模板名称")


def normalize_template_sequence(value):
    try:
        sequence = normalize_search_query(value)
    except (ValueError, TypeError) as exc:
        raise TemplateValidationError(str(exc)) from exc
    if len(sequence) > MAX_SEQUENCE_LENGTH:
        raise TemplateValidationError(f"模板序列不能超过 {MAX_SEQUENCE_LENGTH} bp")
    return sequence


def sequence_digest(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _validate_digest(value):
    if not isinstance(value, str) or _HASH.fullmatch(value) is None:
        raise TemplateValidationError("序列摘要必须为小写 SHA-256")


def _strand(value):
    if value is not None and (type(value) is not int or value not in (-1, 1)):
        raise TemplateValidationError("链必须为 1、-1 或 null")


def _timestamp(value):
    if not isinstance(value, str) or re.fullmatch(
            r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(?:\.\d{1,6})?Z", value) is None:
        raise TemplateValidationError("时间必须是末尾 Z 的 UTC ISO-8601")
    try:
        return datetime.fromisoformat(value[:-1] + "+00:00")
    except ValueError as exc:
        raise TemplateValidationError("时间值无效") from exc


def utc_now():
    return datetime.now(timezone.utc).isoformat(timespec="microseconds").replace("+00:00", "Z")


def freeze_qualifiers(value, *, applied=False):
    """Detach nested containers; tuples ensure snapshots cannot be mutated later."""
    if not isinstance(value, dict):
        raise TemplateValidationError("限定词必须是字符串列表映射")
    pairs = []
    for key, items in value.items():
        _text(key, "限定词名称", 200)
        if applied and key not in APPLIED_QUALIFIERS:
            raise TemplateValidationError(f"不允许应用限定词 {key}")
        if not isinstance(items, list) or (applied and len(items) > 20):
            raise TemplateValidationError("限定词必须为字符串列表；可应用字段最多 20 项")
        if any(not isinstance(item, str) or (applied and len(item) > 2000)
               or any(unicodedata.category(c) == "Cs" for c in item) for item in items):
            raise TemplateValidationError("限定词值必须为字符串；可应用值最多 2000 字符")
        pairs.append((key, tuple(items)))
    if not applied and len(json.dumps(value, ensure_ascii=False).encode("utf-8")) > MAX_QUALIFIER_BYTES:
        raise TemplateValidationError("排除限定词不能超过 100 KiB")
    return tuple(sorted(pairs))


def qualifiers_dict(pairs):
    return {key: list(items) for key, items in pairs}


def _check_frozen_qualifiers(pairs, *, applied=False):
    if not isinstance(pairs, tuple) or any(not isinstance(p, tuple) or len(p) != 2
            or not isinstance(p[1], tuple) for p in pairs):
        raise TemplateValidationError("限定词快照必须为不可变元组")
    if freeze_qualifiers(qualifiers_dict(pairs), applied=applied) != pairs:
        raise TemplateValidationError("限定词键重复或未规范化")


@dataclass(frozen=True)
class TemplatePart:
    start0: int
    end0: int

    def __post_init__(self):
        _integer(self.start0, "分段起点", 0)
        _integer(self.end0, "分段终点")
        if self.end0 <= self.start0:
            raise TemplateValidationError("分段必须是非空半开区间")

    def as_dict(self):
        return {"start0": self.start0, "end0": self.end0}

    @classmethod
    def from_dict(cls, value):
        _fields(value, {"start0", "end0"}, "来源分段")
        return cls(**value)


def _continuous_parts(parts, strand, length, *, circular=True):
    if not isinstance(parts, tuple) or not parts or any(not isinstance(p, TemplatePart) for p in parts):
        raise TemplateValidationError("至少需要一个精确来源分段")
    if any(p.end0 > length for p in parts) or sum(p.end0 - p.start0 for p in parts) > length:
        raise TemplateValidationError("来源分段越界或超过一圈")
    physical = sorted(parts, key=lambda p: p.start0)
    if any(a.end0 > b.start0 for a, b in zip(physical, physical[1:])):
        raise TemplateValidationError("来源分段重复或重叠")
    for a, b in zip(parts, parts[1:]):
        adjacent = a.start0 == b.end0 if strand == -1 else a.end0 == b.start0
        wrapped = (a.start0 == 0 and b.end0 == length) if strand == -1 else (a.end0 == length and b.start0 == 0)
        if not adjacent and not (circular and wrapped):
            raise TemplateValidationError("仅支持按生物学顺序相邻且无间隙的分段")


@dataclass(frozen=True)
class TemplateSource:
    kind: str = "manual"
    project_id: str | None = None
    sequence_version: str | None = None
    sequence_sha256: str | None = None
    sequence_length: int | None = None
    parts: tuple[TemplatePart, ...] = ()
    strand: int | None = None
    excluded_qualifiers: tuple = ()

    def __post_init__(self):
        if self.kind not in ("manual", "selection", "feature"):
            raise TemplateValidationError("来源类型无效")
        _strand(self.strand)
        _check_frozen_qualifiers(self.excluded_qualifiers)
        if self.kind == "manual":
            if (any(v is not None for v in (self.project_id, self.sequence_version,
                                          self.sequence_sha256, self.sequence_length, self.strand))
                    or self.parts != ()):
                raise TemplateValidationError("手动模板不能伪装成项目来源")
        else:
            _text(self.project_id, "来源项目 ID", 512)
            _text(self.sequence_version, "来源序列版本", 512)
            _validate_digest(self.sequence_sha256)
            _integer(self.sequence_length, "来源全分子长度")
            _continuous_parts(self.parts, self.strand, self.sequence_length)

    def as_dict(self):
        return {"kind": self.kind, "project_id": self.project_id,
                "sequence_version": self.sequence_version, "sequence_sha256": self.sequence_sha256,
                "sequence_length": self.sequence_length, "parts": [p.as_dict() for p in self.parts],
                "strand": self.strand, "excluded_qualifiers": qualifiers_dict(self.excluded_qualifiers)}

    @classmethod
    def from_dict(cls, value):
        _fields(value, {"kind", "project_id", "sequence_version", "sequence_sha256",
                        "sequence_length", "parts", "strand", "excluded_qualifiers"}, "模板来源")
        if not isinstance(value["parts"], list):
            raise TemplateValidationError("来源分段必须为列表")
        return cls(**{**value, "parts": tuple(TemplatePart.from_dict(p) for p in value["parts"]),
                      "excluded_qualifiers": freeze_qualifiers(value["excluded_qualifiers"])})


@dataclass(frozen=True)
class FeatureTemplate:
    template_id: str
    template_version: int
    name: str
    sequence: str
    sequence_sha256: str
    feature_type: str
    strand_policy: str
    sequence_orientation: str
    qualifiers: tuple
    source: TemplateSource
    created_at: str
    updated_at: str

    def __post_init__(self):
        try:
            if not isinstance(self.template_id, str) or str(UUID(self.template_id)) != self.template_id:
                raise ValueError("non-canonical UUID")
        except ValueError as exc:
            raise TemplateValidationError("模板 ID 必须为规范小写 UUID") from exc
        _integer(self.template_version, "模板版本")
        if normalize_template_name(self.name) != self.name:
            raise TemplateValidationError("存储名称需去首尾空白并 NFC 规范化")
        if normalize_template_sequence(self.sequence) != self.sequence:
            raise TemplateValidationError("存储序列需为净大写 A/C/G/T")
        _validate_digest(self.sequence_sha256)
        if sequence_digest(self.sequence) != self.sequence_sha256:
            raise TemplateValidationError("模板序列摘要不一致")
        if not isinstance(self.feature_type, str) or _TYPE.fullmatch(self.feature_type) is None:
            raise TemplateValidationError("特征类型需为 1–80 字符的 GenBank 风格名称")
        if self.strand_policy not in ("oriented", "unstranded"):
            raise TemplateValidationError("方向策略无效")
        expected = "feature_5to3" if self.strand_policy == "oriented" else "reference_5to3"
        if self.sequence_orientation != expected:
            raise TemplateValidationError("方向策略与序列方向不一致")
        if not isinstance(self.source, TemplateSource):
            raise TemplateValidationError("来源对象无效")
        if self.source.parts and sum(p.end0 - p.start0 for p in self.source.parts) != len(self.sequence):
            raise TemplateValidationError("来源分段长度与模板序列不一致")
        _check_frozen_qualifiers(self.qualifiers, applied=True)
        payload = {"qualifiers": qualifiers_dict(self.qualifiers),
                   "excluded": qualifiers_dict(self.source.excluded_qualifiers)}
        if len(json.dumps(payload, ensure_ascii=False).encode("utf-8")) > MAX_QUALIFIER_BYTES:
            raise TemplateValidationError("模板限定词合计不能超过 100 KiB")
        if _timestamp(self.updated_at) < _timestamp(self.created_at):
            raise TemplateValidationError("更新时间不能早于创建时间")

    def as_dict(self):
        return {"template_id": self.template_id, "template_version": self.template_version,
                "name": self.name, "sequence": self.sequence, "sequence_sha256": self.sequence_sha256,
                "feature_type": self.feature_type, "strand_policy": self.strand_policy,
                "sequence_orientation": self.sequence_orientation, "qualifiers": qualifiers_dict(self.qualifiers),
                "source": self.source.as_dict(), "created_at": self.created_at, "updated_at": self.updated_at}

    @classmethod
    def from_dict(cls, value):
        _fields(value, cls.__dataclass_fields__, "模板")
        return cls(**{**value, "source": TemplateSource.from_dict(value["source"]),
                      "qualifiers": freeze_qualifiers(value["qualifiers"], applied=True)})


def create_template(name, sequence, feature_type="misc_feature", *, strand_policy="oriented",
                    qualifiers=None, source=None, timestamp=None):
    sequence = normalize_template_sequence(sequence)
    timestamp = utc_now() if timestamp is None else timestamp
    return FeatureTemplate(str(uuid4()), 1, normalize_template_name(name), sequence, sequence_digest(sequence),
                           feature_type, strand_policy,
                           "feature_5to3" if strand_policy == "oriented" else "reference_5to3",
                           freeze_qualifiers({} if qualifiers is None else qualifiers, applied=True),
                           TemplateSource() if source is None else source, timestamp, timestamp)


def edit_template(template, **changes):
    allowed = {"name", "sequence", "feature_type", "strand_policy", "qualifiers", "source"}
    if not isinstance(template, FeatureTemplate) or set(changes) - allowed:
        raise TemplateValidationError("模板编辑包含未知或不可修改字段")
    if changes.get("strand_policy", template.strand_policy) != template.strand_policy and "sequence" not in changes:
        raise TemplateValidationError("切换方向策略需明确提供重新核对的序列")
    values = dict(changes)
    if "name" in values:
        values["name"] = normalize_template_name(values["name"])
    if "sequence" in values:
        values["sequence"] = normalize_template_sequence(values["sequence"])
        if (values["sequence"] != template.sequence and template.source.kind != "manual"
                and "source" not in changes):
            raise TemplateValidationError("修改来源模板序列需重新提取来源或明确改为手动来源")
        values["sequence_sha256"] = sequence_digest(values["sequence"])
    if "qualifiers" in values:
        values["qualifiers"] = freeze_qualifiers(values["qualifiers"], applied=True)
    if "strand_policy" in values:
        values["sequence_orientation"] = "feature_5to3" if values["strand_policy"] == "oriented" else "reference_5to3"
    candidate = replace(template, **values)
    if candidate == template:
        return template
    updated = max(_timestamp(utc_now()), _timestamp(template.updated_at)).isoformat().replace("+00:00", "Z")
    return replace(candidate, template_version=template.template_version + 1, updated_at=updated)


@dataclass(frozen=True)
class FeatureTemplateLibrary:
    templates: tuple[FeatureTemplate, ...] = ()
    library_revision: int = 0

    def __post_init__(self):
        _integer(self.library_revision, "库修订号", 0)
        if (not isinstance(self.templates, tuple) or len(self.templates) > MAX_TEMPLATES
                or any(not isinstance(t, FeatureTemplate) for t in self.templates)):
            raise TemplateValidationError("模板库需为最多 200 个合法模板的不可变列表")
        if self.library_revision == 0 and self.templates:
            raise TemplateValidationError("修订号 0 仅用于未建立的空库")
        for label, keys in (
            ("ID", [t.template_id for t in self.templates]),
            ("名称", [t.name.casefold() for t in self.templates]),
            ("内容", [(t.sequence, t.feature_type, t.strand_policy) for t in self.templates]),
        ):
            if len(set(keys)) != len(keys):
                raise TemplateValidationError(f"模板{label}重复")

    def as_dict(self):
        return {"format": FORMAT, "schema_version": SCHEMA_VERSION,
                "library_revision": self.library_revision, "templates": [t.as_dict() for t in self.templates]}

    def get(self, template_id):
        for template in self.templates:
            if template.template_id == template_id:
                return template
        raise TemplateValidationError("模板 ID 不属于此库")

    @classmethod
    def from_dict(cls, value):
        _fields(value, {"format", "schema_version", "library_revision", "templates"}, "模板库")
        if value["format"] != FORMAT or type(value["schema_version"]) is not int or value["schema_version"] != SCHEMA_VERSION:
            raise TemplateValidationError("不支持的模板库格式或版本")
        _integer(value["library_revision"], "已保存库修订号")
        if not isinstance(value["templates"], list) or len(value["templates"]) > MAX_TEMPLATES:
            raise TemplateValidationError("模板列表无效或超过 200 项")
        return cls(tuple(FeatureTemplate.from_dict(t) for t in value["templates"]), value["library_revision"])


def encode_library(library):
    if not isinstance(library, FeatureTemplateLibrary) or library.library_revision == 0:
        raise TemplateValidationError("只能保存正修订号的合法库")
    encoded = (json.dumps(library.as_dict(), ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")
    if len(encoded) > MAX_FILE_BYTES:
        raise TemplateValidationError("模板库不能超过 5 MiB")
    return encoded


def _unique_json_keys(pairs):
    value = {}
    for key, item in pairs:
        if key in value:
            raise TemplateValidationError("JSON 包含重复字段")
        value[key] = item
    return value


def decode_library(content):
    try:
        if isinstance(content, str):
            content = content.encode("utf-8")
        if not isinstance(content, bytes) or len(content) > MAX_FILE_BYTES:
            raise TemplateValidationError("模板库内容无效或超过 5 MiB")
        value = json.loads(content.decode("utf-8"), object_pairs_hook=_unique_json_keys,
                           parse_constant=lambda x: (_ for _ in ()).throw(TemplateValidationError("JSON 非有限数值")))
        return FeatureTemplateLibrary.from_dict(value)
    except (UnicodeError, ValueError, TypeError, RecursionError) as exc:
        if isinstance(exc, TemplateValidationError):
            raise
        raise TemplateValidationError("模板库 JSON 无效") from exc


def template_from_feature(record, project, feature, *, name=None, strand_policy=None, direction=None):
    """Extract only exact, physically continuous features; never concatenate gaps."""
    if str(record.seq).upper() != project.current.sequence.upper():
        raise TemplateValidationError("源项目与 DNA 不一致")
    sequence = project.current.sequence.upper()
    if not sequence or set(sequence) - set("ACGT"):
        raise TemplateValidationError("来源必须为无歧义 DNA")
    location = feature.location
    if location is None or getattr(location, "operator", "join") != "join":
        raise TemplateValidationError("仅支持有精确本地 join 位置的来源")
    _strand(location.strand)
    parts = []
    for part in location.parts:
        if (type(part.start) is not ExactPosition or type(part.end) is not ExactPosition
                or part.ref is not None or part.ref_db is not None or part.strand != location.strand):
            raise TemplateValidationError("模糊、远程或混合链来源不支持")
        parts.append(TemplatePart(int(part.start), int(part.end)))
    parts = tuple(parts)
    _continuous_parts(parts, location.strand, len(sequence), circular=project.current.topology == "circular")
    policy = strand_policy if strand_policy is not None else ("unstranded" if location.strand is None else "oriented")
    _strand(direction)
    forward_parts = tuple(reversed(parts)) if location.strand == -1 else parts
    forward = "".join(sequence[p.start0:p.end0] for p in forward_parts)
    if policy == "unstranded":
        if direction is not None:
            raise TemplateValidationError("无方向模板必须按参考路径保存")
        extracted = forward
    elif policy == "oriented":
        if location.strand is not None and direction is not None and direction != location.strand:
            raise TemplateValidationError("已知链特征需保留其生物学方向")
        direction = direction if direction is not None else location.strand
        if direction is None:
            raise TemplateValidationError("有向模板需明确选择链方向")
        extracted = reverse_complement(forward) if direction == -1 else forward
    else:
        raise TemplateValidationError("方向策略无效")
    applied = {k: v for k, v in feature.qualifiers.items() if k in APPLIED_QUALIFIERS}
    excluded = {k: v for k, v in feature.qualifiers.items() if k not in APPLIED_QUALIFIERS}
    source = TemplateSource("feature", project.project_id, project.current.version_id,
                            sequence_digest(sequence), len(sequence), parts, location.strand,
                            freeze_qualifiers(excluded))
    if name is None:
        names = feature.qualifiers.get("label", [])
        name = names[0] if names else feature.type
    return create_template(name, extracted, feature.type, strand_policy=policy, qualifiers=applied, source=source)


def template_from_selection(record, project, start0, end0, *, name, direction=None, length=None,
                            feature_type="misc_feature"):
    """Reference-forward selection; length disambiguates a full circular turn."""
    n = len(record)
    _integer(start0, "选区起点", 0)
    _integer(end0, "选区终点", 0)
    _strand(direction)
    circular = project.current.topology == "circular"
    if n == 0 or start0 >= n or end0 > n:
        raise TemplateValidationError("选区坐标越界")
    size = end0 - start0 if end0 > start0 else n - start0 + end0
    if length is not None:
        _integer(length, "选区长度")
        if length != size:
            raise TemplateValidationError("选区长度与坐标不一致")
    if end0 <= start0 and (not circular or (end0 == start0 and length != n)):
        raise TemplateValidationError("跨原点/整圈选区需明确环状长度")
    ranges = [TemplatePart(start0, end0)] if end0 > start0 else [TemplatePart(start0, n)]
    if end0 <= start0 and end0:
        ranges.append(TemplatePart(0, end0))
    if direction == -1:
        ranges.reverse()
    locations = [FeatureLocation(p.start0, p.end0, strand=direction) for p in ranges]
    location = locations[0] if len(locations) == 1 else CompoundLocation(locations, "join")
    from Bio.SeqFeature import SeqFeature
    template = template_from_feature(record, project, SeqFeature(location, type=feature_type), name=name)
    return replace(template, source=replace(template.source, kind="selection"))
