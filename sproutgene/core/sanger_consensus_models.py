"""Immutable, strictly validated Sanger input and reference-mapping snapshots.

This module does not infer consensus bases or calibrated consensus quality.
Coordinates are zero-based, half-open; raw read coordinates never change.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field, fields, is_dataclass, replace
import hashlib
import math
import types
from types import MappingProxyType
from typing import Any, get_args, get_origin, get_type_hints, Union
from uuid import UUID, uuid4
from contextvars import ContextVar

DNA = frozenset('ACGTRYSWKMBDHVN')
CANONICAL = frozenset('ACGT')
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')
ENGINE = 'sproutgene-fitting-affine'
ENGINE_VERSION = '1'
VALIDATION_CHECK = ContextVar('sanger_validation_check',default=lambda:None)


class ConsensusValidationError(ValueError):
    """Malformed present data must not masquerade as missing evidence."""


class EvidenceBudgetExceeded(RuntimeError):
    """Snapshot serialization would exceed the frozen archive budget."""


def incomplete_message(reason):
    """Wrap nested service errors once, retaining the underlying reason."""
    prefix = '结果不完整：'
    reason = str(reason)
    while reason.startswith(prefix):
        reason = reason[len(prefix):]
    return prefix+reason


def bounded_json_size(value, maximum, check=lambda: None):
    """Count UTF-8 JSON bytes without materializing a copy of a snapshot tree."""
    import json
    total = 0

    def add(n):
        nonlocal total
        check()
        total += n
        if total > maximum:
            raise EvidenceBudgetExceeded('归档证据超过大小上限')

    def walk(node):
        if hasattr(node, '_wire_value'):
            walk(node._wire_value())
            return
        if is_dataclass(node):
            items = [(f.name, getattr(node, f.name)) for f in fields(node)]
        elif isinstance(node, Mapping):
            items = node.items()
        else:
            items = None
        if items is not None:
            add(2)
            for i, (key, child) in enumerate(items):
                add((1 if i else 0)+len(json.dumps(key, ensure_ascii=False).encode('utf-8'))+1)
                walk(child)
        elif isinstance(node, (tuple, list)):
            add(2)
            for i, child in enumerate(node):
                if i:
                    add(1)
                walk(child)
        else:
            add(len(json.dumps(node, ensure_ascii=False, allow_nan=False).encode('utf-8')))

    walk(value)
    return total


def require(condition, message):
    if not condition:
        raise ConsensusValidationError(message)


def integer(value, name, minimum=0, maximum=None):
    require(type(value) is int and value >= minimum and (maximum is None or value <= maximum),
            f'{name} 必须是 {minimum}..{maximum if maximum is not None else "∞"} 的整数')


def number(value, name, minimum=None):
    require(type(value) in (int, float) and math.isfinite(value) and
            (minimum is None or value >= minimum), f'{name} 必须是有限数字')


def text(value, name, empty=False):
    require(type(value) is str and (empty or bool(value.strip())), f'{name} 必须是字符串')


def identifier(value, name):
    text(value, name)
    try:
        require(str(UUID(value)) == value, f'{name} 必须是规范 UUID')
    except (ValueError, AttributeError) as exc:
        raise ConsensusValidationError(f'{name} 必须是规范 UUID') from exc


def digest(data: bytes | str) -> str:
    return hashlib.sha256(data.encode('ascii') if isinstance(data, str) else data).hexdigest()


def sha(value, name):
    require(type(value) is str and len(value) == 64 and set(value) <= set('0123456789abcdef'),
            f'{name} 必须是 SHA-256')


def sequence(value, name):
    text(value, name)
    require(set(value) <= DNA, f'{name} 必须是大写、无空白的 DNA IUPAC 序列')


def normalise_dna(value):
    text(value, 'DNA 输入')
    result = ''.join(value.split()).upper()
    sequence(result, 'DNA 输入')
    return result


def rc(value):
    return value.translate(COMPLEMENT)[::-1]


def frozen_json(value):
    """JSON-safe deep snapshot; ABI bytes use a reversible tagged encoding."""
    if isinstance(value, bytes):
        return MappingProxyType({'$bytes_hex': value.hex()})
    if value is None or type(value) in (str, bool, int):
        return value
    if type(value) is float:
        number(value, 'JSON 浮点数')
        return value
    if isinstance(value, Mapping):
        require(all(type(k) is str for k in value), 'JSON key 必须是字符串')
        if '$bytes_hex' in value:
            require(set(value) == {'$bytes_hex'} and type(value['$bytes_hex']) is str,
                    'ABI bytes 标签格式错误')
            try:
                require(bytes.fromhex(value['$bytes_hex']).hex() == value['$bytes_hex'], 'ABI bytes hex 非规范')
            except ValueError as exc:
                raise ConsensusValidationError('ABI bytes hex 错误') from exc
        return MappingProxyType({k: frozen_json(v) for k, v in value.items()})
    if isinstance(value, (tuple, list)):
        return tuple(frozen_json(v) for v in value)
    raise ConsensusValidationError(f'不能归档的值类型：{type(value).__name__}')


def plain(value):
    if hasattr(value, '_wire_value'):
        return value._wire_value()
    if is_dataclass(value):
        return {f.name: plain(getattr(value, f.name)) for f in fields(value)}
    if isinstance(value, Mapping):
        return {k: plain(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [plain(v) for v in value]
    return value


def _decode(annotation, value):
    origin, args = get_origin(annotation), get_args(annotation)
    if origin in (Union, types.UnionType):
        if value is None and type(None) in args:
            return None
        for a in args:
            if a is not type(None):
                try:
                    return _decode(a, value)
                except (ConsensusValidationError, TypeError):
                    pass
        raise ConsensusValidationError('字段联合类型不匹配')
    if isinstance(annotation, type) and issubclass(annotation, Snapshot):
        return annotation.from_dict(value)
    if origin is tuple:
        require(isinstance(value, (list, tuple)), '数组字段格式错误')
        return tuple(_decode(args[0], item) for item in value)
    if origin is Mapping:
        require(isinstance(value, Mapping), '对象字段格式错误')
        return {k: _decode(args[1], v) for k, v in value.items()}
    return value


class Snapshot:
    def to_dict(self):
        return plain(self)

    @classmethod
    def from_dict(cls, value):
        require(type(value) is dict, f'{cls.__name__} 必须是 JSON 对象')
        names = {f.name for f in fields(cls)}
        require(set(value) == names, f'{cls.__name__} 缺失或未知字段：{set(value) ^ names}')
        hints = get_type_hints(cls)
        try:
            return cls(**{k: _decode(hints[k], v) for k, v in value.items()})
        except (TypeError, KeyError, AttributeError) as exc:
            raise ConsensusValidationError(f'{cls.__name__} 类型错误') from exc


def strings(values, name):
    require(type(values) is tuple and all(type(v) is str for v in values), f'{name} 必须是字符串元组')


@dataclass(frozen=True)
class SourceSnapshot(Snapshot):
    source_id: str
    source_kind: str
    file_sha256: str
    entry_index: int = 1
    filename: str = ''
    path_hint: str = ''
    sample: str = 'Sanger'
    import_version: str = '1'
    diagnostics: tuple[str, ...] = ()

    def __post_init__(self):
        identifier(self.source_id, 'source_id')
        require(self.source_kind in {'ab1', 'fasta', 'text'}, '不支持的来源类型')
        sha(self.file_sha256, 'file_sha256')
        integer(self.entry_index, 'entry_index', 1)
        text(self.filename, 'filename', True)
        text(self.path_hint, 'path_hint', True)
        text(self.sample, 'sample')
        text(self.import_version, 'import_version')
        strings(self.diagnostics, 'diagnostics')

    @property
    def dedup_key(self):
        return self.file_sha256, self.entry_index


@dataclass(frozen=True)
class ReferenceSnapshot(Snapshot):
    project_id: str
    version_id: str
    sequence: str
    sequence_sha256: str
    topology: str = 'linear'
    origin0: int = 0
    features: tuple[Any, ...] = ()

    def __post_init__(self):
        text(self.project_id, 'project_id')
        text(self.version_id, 'version_id')
        sequence(self.sequence, '参考')
        require(self.sequence_sha256 == digest(self.sequence), '参考摘要错误')
        require(self.topology in {'linear', 'circular'}, '参考拓扑错误')
        integer(self.origin0, 'origin0', 0, len(self.sequence)-1)
        require(self.topology == 'circular' or self.origin0 == 0, '线性参考 origin 必须是 0')
        require(type(self.features) is tuple, 'features 必须是元组')
        object.__setattr__(self, 'features', frozen_json(self.features))

    @classmethod
    def create(cls, sequence_text, project_id='reference', version_id='reference:0', topology='linear', **kwargs):
        seq = normalise_dna(sequence_text)
        return cls(project_id, version_id, seq, digest(seq), topology, **kwargs)


@dataclass(frozen=True)
class TrimSelection(Snapshot):
    start0: int
    end0: int
    method: str = 'manual'
    revision: int = 1
    quality_cutoff: int = 20
    user_modified: bool = False

    def __post_init__(self):
        integer(self.start0, 'trim.start0')
        integer(self.end0, 'trim.end0')
        require(self.end0 >= self.start0, '修剪区间倒置')
        require(self.method in {'manual', 'first-last-q20'}, '修剪方法错误')
        integer(self.revision, 'trim.revision', 1)
        integer(self.quality_cutoff, 'quality_cutoff', 0, 255)
        require(type(self.user_modified) is bool, 'user_modified 必须是 bool')


@dataclass(frozen=True)
class TraceSnapshot(Snapshot):
    status: str = 'unavailable'
    peak_locations: tuple[int, ...] = ()
    channels: Mapping[str, tuple[int, ...]] = None
    base_order: str = ''
    tag_family: str = ''
    raw_tags: Mapping[str, Any] = None
    diagnostics: tuple[str, ...] = ()

    def __post_init__(self):
        require(self.status in {'complete', 'partial', 'unavailable'}, '峰图状态错误')
        require(type(self.peak_locations) is tuple, 'peak_locations 必须是元组')
        for value in self.peak_locations:
            integer(value, 'peak_locations')
        require(all(a < b for a, b in zip(self.peak_locations, self.peak_locations[1:])), '峰位置必须严格递增')
        channels = self.channels if self.channels is not None else {}
        require(isinstance(channels, Mapping) and set(channels) <= CANONICAL, '峰图通道错误')
        for values in channels.values():
            require(type(values) is tuple and bool(values), '峰图通道必须是非空元组')
            for v in values:
                # ABI numeric signal tags can be signed. Retain negative
                # baseline values rather than treating them as corrupt quality.
                require(type(v) is int, '峰图强度必须是整数')
        lengths = {len(v) for v in channels.values()}
        require(len(lengths) <= 1, '峰图通道长度不一致')
        if channels and self.peak_locations:
            require(self.peak_locations[-1] < next(iter(lengths)), '峰超出通道范围')
        text(self.base_order, 'base_order', True)
        require(not self.base_order or len(self.base_order) == 4 and set(self.base_order) == CANONICAL,
                'base_order 错误')
        text(self.tag_family, 'tag_family', True)
        complete = bool(self.peak_locations) and set(channels) == CANONICAL and bool(self.base_order)
        available = bool(self.peak_locations or channels)
        require(self.status == ('complete' if complete else 'partial' if available else 'unavailable'),
                '峰图状态和数据不符')
        strings(self.diagnostics, 'trace.diagnostics')
        object.__setattr__(self, 'channels', MappingProxyType(dict(channels)))
        object.__setattr__(self, 'raw_tags', frozen_json(self.raw_tags if self.raw_tags is not None else {}))


@dataclass(frozen=True)
class ReadSnapshot(Snapshot):
    read_id: str
    revision: int
    sample: str
    source: SourceSnapshot
    raw_sequence: str
    sequence_sha256: str
    phred: tuple[int, ...] | None
    quality_status: str
    trim: TrimSelection
    trace: TraceSnapshot
    warnings: tuple[str, ...] = ()

    def __post_init__(self):
        identifier(self.read_id, 'read_id')
        integer(self.revision, 'read.revision', 1)
        text(self.sample, 'read.sample')
        require(isinstance(self.source, SourceSnapshot), 'source 类型错误')
        sequence(self.raw_sequence, 'raw_sequence')
        require(self.sequence_sha256 == digest(self.raw_sequence), '读段摘要错误')
        if self.phred is not None:
            require(type(self.phred) is tuple and len(self.phred) == len(self.raw_sequence), '质量长度或类型错误')
            for q in self.phred:
                integer(q, 'Phred', 0, 255)
        require(self.quality_status == ('missing' if self.phred is None else 'available'), '质量状态错误')
        require(isinstance(self.trim, TrimSelection) and self.trim.end0 <= len(self.raw_sequence), '修剪越界')
        require(self.trim.start0 < self.trim.end0 or self.trim.method == 'first-last-q20',
                '手动修剪区间不能为空')
        require(self.trim.method != 'first-last-q20' or self.phred is not None, '缺质量不可自动修剪')
        if self.trim.method == 'first-last-q20' and not self.trim.user_modified:
            good = [i for i, q in enumerate(self.phred) if q >= self.trim.quality_cutoff]
            require((self.trim.start0, self.trim.end0) == ((good[0], good[-1]+1) if good else (0, 0)),
                    '自动修剪必须只移除外侧低质量区间')
        require(isinstance(self.trace, TraceSnapshot), 'trace 类型错误')
        require(not self.trace.peak_locations or len(self.trace.peak_locations) == len(self.raw_sequence), '峰位置长度错误')
        strings(self.warnings, 'read.warnings')

    @property
    def source_id(self):
        return self.source.source_id

    def with_trim(self, trim):
        return replace(self, revision=self.revision+1, trim=trim)

    def oriented(self, strand=1):
        require(type(strand) is int and strand in (1, -1), '方向必须是 ±1')
        indexes = tuple(range(self.trim.start0, self.trim.end0))
        seq = self.raw_sequence[self.trim.start0:self.trim.end0]
        if strand == -1:
            indexes, seq = indexes[::-1], rc(seq)
        return OrientedRead(seq, strand, indexes,
            None if self.phred is None else tuple(self.phred[i] for i in indexes),
            tuple(self.trace.peak_locations[i] for i in indexes) if self.trace.peak_locations else ())


@dataclass(frozen=True)
class OrientedRead:
    sequence: str
    strand: int
    raw_indexes: tuple[int, ...]
    phred: tuple[int, ...] | None
    peak_samples: tuple[int, ...]


def suggest_trim(read: ReadSnapshot, cutoff=20):
    integer(cutoff, 'quality_cutoff', 0, 255)
    if read.phred is None:
        return None
    good = [i for i, q in enumerate(read.phred) if q >= cutoff]
    a, b = (good[0], good[-1]+1) if good else (0, 0)
    return TrimSelection(a, b, 'first-last-q20', read.trim.revision+1, cutoff)


@dataclass(frozen=True)
class TaskContext(Snapshot):
    project_id: str
    version_id: str
    sequence_sha256: str
    document_token: str
    window_token: str
    activation_token: str

    def __post_init__(self):
        for key in ('project_id', 'version_id', 'document_token', 'window_token', 'activation_token'):
            text(getattr(self, key), key)
        sha(self.sequence_sha256, 'context.sequence_sha256')

    @classmethod
    def for_reference(cls, ref, document_token='headless', window_token='headless', activation_token='headless'):
        return cls(ref.project_id, ref.version_id, ref.sequence_sha256, document_token, window_token, activation_token)

    def matches(self, reference):
        return (self.project_id, self.version_id, self.sequence_sha256) == (
            reference.project_id, reference.version_id, reference.sequence_sha256)


@dataclass(frozen=True)
class MappingParameters(Snapshot):
    match: float = 2
    mismatch: float = -3
    gap_open: float = -5
    gap_extend: float = -1
    ambiguous: float = 0
    near_score_delta: float = 4
    min_aligned_bases: int = 50
    min_identity: float = .85
    profile: str = 'sanger-reference-consensus-v1'

    def __post_init__(self):
        for k in ('match', 'mismatch', 'gap_open', 'gap_extend', 'ambiguous', 'near_score_delta', 'min_identity'):
            number(getattr(self, k), k)
        require(self.match > 0 and self.mismatch <= 0 and self.gap_open < 0 and self.gap_extend < 0,
                '匹配必须正分，错配非正分，gap 必须负分')
        require(self.ambiguous == 0 and self.near_score_delta >= 0 and 0 <= self.min_identity <= 1, '定位参数错误')
        integer(self.min_aligned_bases, 'min_aligned_bases', 1)
        text(self.profile, 'profile')


@dataclass(frozen=True)
class MappingLimits(Snapshot):
    max_reference_bases: int = 20_000
    max_read_bases: int = 2_000
    max_sources: int = 32
    max_candidates: int = 32
    max_direction_cells: int = 25_000_000
    max_total_cells: int = 100_000_000
    max_matrix_bytes: int = 512 * 1024 * 1024
    max_traceback_nodes: int = 200_000
    max_frontier_nodes: int = 100_000
    task_timeout_seconds: float = 120
    read_timeout_seconds: float = 30
    max_file_bytes: int = 20 * 1024 * 1024
    max_evidence_bytes: int = 64 * 1024 * 1024

    def __post_init__(self):
        for f in fields(self):
            v = getattr(self, f.name)
            if f.name.endswith('_seconds'):
                number(v, f.name)
                require(v > 0, '超时必须大于 0')
            else:
                integer(v, f.name, 1)


@dataclass(frozen=True)
class PlacementColumn(Snapshot):
    operation: str
    reference_lifted0: int | None
    reference0: int | None
    insertion_anchor0: int | None
    raw_index: int | None
    reference_base: str
    query_base: str

    def __post_init__(self):
        require(self.operation in {'=', 'X', 'U', 'I', 'D'}, '操作列错误')
        for k in ('reference_lifted0', 'reference0', 'insertion_anchor0', 'raw_index'):
            if getattr(self, k) is not None:
                integer(getattr(self, k), k)
        require(type(self.reference_base) is str and type(self.query_base) is str and
                len(self.reference_base) == len(self.query_base) == 1, '列碱基类型错误')
        if self.operation == 'I':
            require(self.reference_base == '-' and self.query_base in DNA and self.reference0 is None and
                    self.reference_lifted0 is None and self.insertion_anchor0 is not None and self.raw_index is not None,
                    '插入列坐标错误')
        elif self.operation == 'D':
            require(self.reference_base in DNA and self.query_base == '-' and self.raw_index is None and
                    self.reference0 is not None and self.reference_lifted0 is not None and self.insertion_anchor0 is None,
                    '缺失列坐标错误')
        else:
            require(self.reference_base in DNA and self.query_base in DNA and self.raw_index is not None and
                    self.reference0 is not None and self.reference_lifted0 is not None and self.insertion_anchor0 is None,
                    '配对列坐标错误')
            expected = 'U' if self.reference_base not in CANONICAL or self.query_base not in CANONICAL else (
                '=' if self.reference_base == self.query_base else 'X')
            require(self.operation == expected, '操作列与碱基不符')


def cigar_for(columns):
    runs = []
    for c in columns:
        if runs and runs[-1][1] == c.operation:
            runs[-1][0] += 1
        else:
            runs.append([1, c.operation])
    return ''.join(f'{n}{op}' for n, op in runs)


@dataclass(frozen=True)
class PlacementCandidate(Snapshot):
    candidate_id: str
    read_id: str
    strand: int
    reference_start_lifted0: int
    reference_span: int
    score: float
    columns: tuple[PlacementColumn, ...]
    cigar: str
    matches: int
    mismatches: int
    unknowns: int
    insertions: int
    deletions: int
    engine: str = ENGINE
    engine_version: str = ENGINE_VERSION

    def __post_init__(self):
        identifier(self.candidate_id, 'candidate_id')
        identifier(self.read_id, 'candidate.read_id')
        require(type(self.strand) is int and self.strand in (1, -1), '候选方向错误')
        integer(self.reference_start_lifted0, 'reference_start_lifted0')
        integer(self.reference_span, 'reference_span', 1)
        number(self.score, 'score')
        require(type(self.columns) is tuple and bool(self.columns) and all(isinstance(c, PlacementColumn) for c in self.columns),
                '候选列错误')
        require(self.cigar == cigar_for(self.columns), 'CIGAR 错误')
        for field, op in [('matches', '='), ('mismatches', 'X'), ('unknowns', 'U'), ('insertions', 'I'), ('deletions', 'D')]:
            integer(getattr(self, field), field)
            require(getattr(self, field) == sum(c.operation == op for c in self.columns), '统计数量错误')
        require(self.reference_span == sum(c.operation != 'I' for c in self.columns), '候选 span 错误')
        require(self.columns[0].operation != 'D' and self.columns[-1].operation != 'D',
                '自由参考末端不能记为缺失事件')
        text(self.engine, 'engine')
        text(self.engine_version, 'engine_version')
        require(self.engine == ENGINE and self.engine_version == ENGINE_VERSION, '不支持的定位引擎版本')

    @property
    def identity(self):
        return self.matches / max(1, self.matches+self.mismatches+self.unknowns)


@dataclass(frozen=True)
class CompactCandidate(Snapshot):
    """Schema 2 lossless operations; shared read/reference, lazy column views.

    No inferred mapping: each operation is retained. Shared source snapshots
    are serialized once by MappingRun, never as a cache path or a per-path copy.
    """
    candidate_id: str
    read_id: str
    strand: int
    reference_start_lifted0: int
    reference_span: int
    score: float
    cigar: str
    matches: int
    mismatches: int
    unknowns: int
    insertions: int
    deletions: int
    reference: ReferenceSnapshot = field(repr=False,compare=False)
    read: ReadSnapshot = field(repr=False,compare=False)
    engine: str = ENGINE
    engine_version: str = '2'

    def __post_init__(self):
        import re
        identifier(self.candidate_id,'candidate_id');identifier(self.read_id,'candidate.read_id')
        require(isinstance(self.reference,ReferenceSnapshot) and isinstance(self.read,ReadSnapshot) and self.read.read_id==self.read_id,'紧凑路径来源错误')
        require(type(self.strand) is int and self.strand in (1,-1),'候选方向错误')
        integer(self.reference_start_lifted0,'reference_start_lifted0')
        integer(self.reference_span,'reference_span',1,len(self.reference.sequence))
        number(self.score,'score')
        require(type(self.cigar) is str and 0<len(self.cigar)<=16000 and re.fullmatch(r'(?:[1-9][0-9]*[=XUID])+',self.cigar),'紧凑操作编码错误')
        runs=tuple((int(n),op) for n,op in re.findall(r'([0-9]+)([=XUID])',self.cigar))
        require(all(runs[i][1]!=runs[i-1][1] for i in range(1,len(runs))),'操作编码不规范')
        require(runs[0][1]!='D' and runs[-1][1]!='D','自由末端不能编码缺失')
        counts={op:sum(n for n,o in runs if o==op) for op in '=XUID'}
        for name,op in [('matches','='),('mismatches','X'),('unknowns','U'),('insertions','I'),('deletions','D')]:
            integer(getattr(self,name),name)
            require(getattr(self,name)==counts[op],'紧凑候选计数错误')
        require(sum(n for n,op in runs if op!='I')==self.reference_span,'候选 span 错误')
        require(sum(n for n,op in runs if op!='D')==self.read.trim.end0-self.read.trim.start0,'紧凑路径没有消耗完整读段')
        require(self.engine==ENGINE and self.engine_version=='2','不支持的紧凑定位引擎版本')

    def _wire_value(self):
        return {f.name:plain(getattr(self,f.name)) for f in fields(self) if f.name not in {'reference','read'}}

    @classmethod
    def from_wire(cls,value,reference,read):
        require(type(value) is dict and set(value)=={f.name for f in fields(cls)}-{'reference','read'},'紧凑候选字段缺失或未知')
        return cls(**value,reference=reference,read=read)

    @classmethod
    def pack(cls,candidate,reference,read):
        return cls(**{f.name:getattr(candidate,f.name) for f in fields(cls) if f.name not in {'reference','read','engine_version'}},reference=reference,read=read)

    @property
    def columns(self):
        return _ColumnView(self)

    @property
    def identity(self):
        return self.matches/max(1,self.matches+self.mismatches+self.unknowns)


class _ColumnView:
    def __init__(self,candidate):self.candidate=candidate
    def __len__(self):return self.candidate.reference_span+self.candidate.insertions
    def __iter__(self):
        import re
        c=self.candidate;ref=c.reference;read=c.read;L=len(ref.sequence);j=c.reference_start_lifted0
        raw=read.trim.start0 if c.strand==1 else read.trim.end0-1
        for n,op in re.findall(r'([0-9]+)([=XUID])',c.cigar):
            for _ in range(int(n)):
                qb='-' if op=='D' else read.raw_sequence[raw]
                if c.strand==-1 and qb!='-':qb=rc(qb)
                yield PlacementColumn(op,None if op=='I' else j,None if op=='I' else j%L,
                    (j%L if ref.topology=='circular' else j) if op=='I' else None,
                    None if op=='D' else raw,'-' if op=='I' else ref.sequence[j%L],qb)
                if op!='D':raw+=c.strand
                if op!='I':j+=1
    def __getitem__(self,index):
        if isinstance(index,slice):return tuple(self)[index]
        if index<0:index+=len(self)
        if not 0<=index<len(self):raise IndexError(index)
        # Used by callers needing a small selected path, not all candidate pages.
        import itertools
        return next(itertools.islice(iter(self),index,index+1))


@dataclass(frozen=True)
class ReadPlacement(Snapshot):
    read_id: str
    status: str
    complete: bool
    candidates: tuple[PlacementCandidate, ...] = ()
    selected_candidate_id: str | None = None
    reason: str = ''

    def __post_init__(self):
        identifier(self.read_id, 'placement.read_id')
        require(type(self.complete) is bool, 'complete 必须是 bool')
        require(self.status in {'unique', 'ambiguous', 'no_hit', 'excluded', 'failed', 'incomplete'}, '定位状态错误')
        require(type(self.candidates) is tuple and all(isinstance(c, (PlacementCandidate, CompactCandidate)) and c.read_id == self.read_id for c in self.candidates), '候选归属错误')
        ids = [c.candidate_id for c in self.candidates]
        require(len(set(ids)) == len(ids), '候选 ID 重复')
        require(self.complete == (self.status in {'unique', 'ambiguous', 'no_hit', 'excluded'}), '定位完整性错误')
        if self.status == 'unique':
            require(len(ids) == 1 and self.selected_candidate_id == ids[0], '唯一定位选择错误')
        else:
            require(self.selected_candidate_id is None, '非唯一结果不得自动选择')
        if self.status == 'ambiguous':
            require(len(ids) >= 2, '歧义需要多个候选')
        if self.status in {'no_hit', 'excluded'}:
            require(not ids, '无命中或排除不得带候选')
        text(self.reason, 'placement.reason', True)


@dataclass(frozen=True)
class MappingRun(Snapshot):
    run_id: str
    revision: int
    reference: ReferenceSnapshot
    reads: tuple[ReadSnapshot, ...]
    parameters: MappingParameters
    limits: MappingLimits
    context: TaskContext
    placements: tuple[ReadPlacement, ...]
    status: str
    complete: bool
    reason: str
    elapsed_seconds: float
    evaluated_cells: int
    format: str = 'sproutgene.sanger_reference_mapping'
    schema_version: int = 1
    engine: str = ENGINE
    engine_version: str = ENGINE_VERSION

    def __post_init__(self):
        identifier(self.run_id, 'run_id')
        integer(self.revision, 'run.revision', 1)
        require(self.format == 'sproutgene.sanger_reference_mapping' and type(self.schema_version) is int and self.schema_version in (1,2),
                '不支持的 mapping schema')
        require(isinstance(self.reference, ReferenceSnapshot) and isinstance(self.parameters, MappingParameters) and
                isinstance(self.limits, MappingLimits) and isinstance(self.context, TaskContext), 'run 快照类型错误')
        require(self.context.matches(self.reference), '任务上下文与参考不符')
        require(type(self.reads) is tuple and all(isinstance(r, ReadSnapshot) for r in self.reads), 'reads 类型错误')
        ids = [r.read_id for r in self.reads]
        require(len(ids) == len(set(ids)), 'read ID 重复')
        sources = [r.source.dedup_key for r in self.reads]
        require(len(sources) == len(set(sources)), '重复来源不能参与定位')
        source_ids = [r.source_id for r in self.reads]
        require(len(source_ids) == len(set(source_ids)), 'source ID 重复')
        require(type(self.placements) is tuple and len(self.placements) == len(ids) and
                all(isinstance(p, ReadPlacement) for p in self.placements) and
                [p.read_id for p in self.placements] == ids, '任务读段归属或数量错误')
        require(type(self.complete) is bool and self.complete == all(p.complete for p in self.placements), '任务完整性错误')
        require(self.status in {'completed', 'cancelled', 'timed_out', 'resource_limited', 'failed'}, '任务状态错误')
        require((self.status == 'completed') == self.complete, '任务状态和完整性不符')
        text(self.reason, 'run.reason', True)
        number(self.elapsed_seconds, 'elapsed_seconds', 0)
        integer(self.evaluated_cells, 'evaluated_cells')
        text(self.engine, 'run.engine')
        text(self.engine_version, 'run.engine_version')
        require(self.engine == ENGINE and self.engine_version == str(self.schema_version), '不支持的任务引擎版本')
        require(all(isinstance(c,CompactCandidate) if self.schema_version==2 else isinstance(c,PlacementCandidate)
                    for placement in self.placements for c in placement.candidates),'候选编码与任务版本不符')
        if self.schema_version==2:
            require(self.limits.max_candidates<=8192,'容量 profile 候选硬上限为8192')
            bounded_json_size(tuple(c for p in self.placements for c in p.candidates),16*1024*1024)
        for read, placement in zip(self.reads, self.placements):
            VALIDATION_CHECK.get()()
            require(not placement.complete or len(placement.candidates) <= self.limits.max_candidates,
                    '完整任务不能截断候选')
            if placement.candidates:
                best = max(c.score for c in placement.candidates)
                require(all(c.score+1e-9 >= best-self.parameters.near_score_delta for c in placement.candidates),
                        '候选超出最优/近最优窗口')
            for c in placement.candidates:
                VALIDATION_CHECK.get()()
                self._validate_candidate(read, c)

    def _validate_candidate(self, read, c):
        if isinstance(c,CompactCandidate):
            require(c.reference==self.reference and c.read==read,'紧凑路径来源绑定错误')
            self._validate_compact(read,c)
            return
        L = len(self.reference.sequence)
        start = c.reference_start_lifted0
        require(start < L and c.reference_span <= L and
                (self.reference.topology == 'circular' or start+c.reference_span <= L), '参考范围错误')
        view = read.oriented(c.strand)
        observed = tuple(col.raw_index for col in c.columns if col.raw_index is not None)
        require(observed == view.raw_indexes, '原 read 索引不连续或越界')
        j, score, previous = start, 0.0, None
        for col in c.columns:
            if col.operation != 'I':
                require(col.reference_lifted0 == j and col.reference0 == j % L and
                        col.reference_base == self.reference.sequence[j % L], '参考映射或碱基错误')
                j += 1
            else:
                require(col.insertion_anchor0 == (j % L if self.reference.topology == 'circular' else j), '插入锚点错误')
            if col.raw_index is not None:
                base = read.raw_sequence[col.raw_index]
                require(col.query_base == (base if c.strand == 1 else rc(base)), '原 read 碱基错误')
            if col.operation in {'I', 'D'}:
                score += self.parameters.gap_extend if previous == col.operation else self.parameters.gap_open
            else:
                score += self.parameters.match if col.operation == '=' else self.parameters.mismatch if col.operation == 'X' else self.parameters.ambiguous
            previous = col.operation
        require(abs(score-c.score) < 1e-7, '候选评分与参数不符')
        require(c.matches+c.mismatches >= self.parameters.min_aligned_bases and c.identity+1e-9 >= self.parameters.min_identity,
                '候选未通过最低定位门槛')

    def _validate_compact(self,read,c):
        import re
        L=len(self.reference.sequence);j=c.reference_start_lifted0;i=0;p=self.parameters
        require(j<L and c.reference_span<=L and (self.reference.topology=='circular' or j+c.reference_span<=L),'参考范围错误')
        target=self.reference.sequence*(2 if self.reference.topology=='circular' else 1)
        query=read.oriented(c.strand).sequence;score=0.0
        for n,op in re.findall(r'([0-9]+)([=XUID])',c.cigar):
            n=int(n)
            if op in '=XU':
                a,b=target[j:j+n],query[i:i+n]
                require(len(a)==n and len(b)==n,'操作区间越界')
                if op=='=':valid=a==b and set(a)<=CANONICAL
                elif op=='X':valid=all(x in CANONICAL and y in CANONICAL and x!=y for x,y in zip(a,b))
                else:valid=all(x not in CANONICAL or y not in CANONICAL for x,y in zip(a,b))
                require(valid,'紧凑操作与原始碱基不符')
                score+=n*(p.match if op=='=' else p.mismatch if op=='X' else p.ambiguous);i+=n;j+=n
            else:
                score+=p.gap_open+(n-1)*p.gap_extend
                if op=='I':i+=n
                else:j+=n
        require(i==len(query) and j==c.reference_start_lifted0+c.reference_span,'路径消耗或坐标错误')
        require(abs(score-c.score)<1e-7,'候选评分与参数不符')
        require(c.matches+c.mismatches>=p.min_aligned_bases and c.identity+1e-9>=p.min_identity,'候选未通过最低定位门槛')

    @property
    def display_message(self):
        return '定位计算完成' if self.complete else incomplete_message(self.reason)

    @property
    def can_continue(self):
        return self.complete and all(p.status != 'ambiguous' for p in self.placements) and any(p.status == 'unique' for p in self.placements)

    def is_current_context(self, context):
        """Caller checks this before accepting an asynchronous result."""
        return isinstance(context, TaskContext) and self.context == context

    def is_current_request(self, reference, reads, parameters, context):
        """Also reject read/trim/parameter changes within the same document."""
        return (self.is_current_context(context) and self.reference == reference and
                self.reads == tuple(reads) and self.parameters == parameters)

    def _wire_value(self):
        result={f.name:plain(getattr(self,f.name)) for f in fields(self)}
        if self.schema_version==2:
            result['candidate_sets']=self._sets(result['placements'])
        return result

    @staticmethod
    def _sets(placements):
        import json
        return [dict(schema_version=2,profile='sanger-capacity-v2',read_id=p['read_id'],
                     search_complete=p['complete'],candidate_count_exact=p['complete'],
                     integrity_verified=True,path_count=len(p['candidates']),
                     group_count=len({(c['strand'],c['reference_start_lifted0'],c['reference_span']) for c in p['candidates']}),
                     sha256=digest(json.dumps(p['candidates'],ensure_ascii=False,sort_keys=True,separators=(',',':'))))
                for p in placements]

    @classmethod
    def from_dict(cls,value):
        if type(value) is not dict or value.get('schema_version')!=2:
            return super().from_dict(value)
        import json
        bounded_json_size(value,64*1024*1024,VALIDATION_CHECK.get())
        require(set(value)=={f.name for f in fields(cls)}|{'candidate_sets'},'mapping v2 缺失或未知字段')
        require(json.dumps(value['candidate_sets'],sort_keys=True)==json.dumps(cls._sets(value['placements']),sort_keys=True),'候选集合计数、分组、完整性或摘要不符')
        ref=ReferenceSnapshot.from_dict(value['reference'])
        reads=tuple(ReadSnapshot.from_dict(r) for r in value['reads'])
        by_id={r.read_id:r for r in reads};placements=[]
        for p in value['placements']:
            require(type(p) is dict and set(p)=={f.name for f in fields(ReadPlacement)},'定位集合字段错误')
            require(p['read_id'] in by_id,'候选集合来源缺失')
            require(len(p['candidates'])<=8192,'候选编码超过硬上限')
            candidates=tuple(CompactCandidate.from_wire(c,ref,by_id[p['read_id']]) for c in p['candidates'])
            placements.append(ReadPlacement(**{**p,'candidates':candidates}))
        hints=get_type_hints(cls)
        values={k:_decode(hints[k],v) for k,v in value.items() if k not in {'candidate_sets','reference','reads','placements'}}
        result=cls(**values,reference=ref,reads=reads,placements=tuple(placements))
        bounded_json_size(result,result.limits.max_evidence_bytes)
        return result


def new_id():
    return str(uuid4())
