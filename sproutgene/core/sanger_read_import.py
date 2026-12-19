"""Atomic, bounded Sanger AB1/FASTA/plain-text import without hidden trimming."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import struct
import time

from Bio import __version__ as BIO_VERSION
from Bio.SeqIO import AbiIO

from .sanger_consensus_models import (
    ConsensusValidationError, EvidenceBudgetExceeded, MappingLimits, ReadSnapshot, SourceSnapshot, TraceSnapshot,
    TrimSelection, bounded_json_size, digest, incomplete_message, new_id, normalise_dna, require,
)
from .tasks import CancellationToken, TaskCancelled


@dataclass(frozen=True)
class ImportInput:
    kind: str
    path: str | Path | None = None
    text: str | None = None
    name: str = 'DNA text'
    sample: str = 'Sanger'

    def __post_init__(self):
        require(self.kind in {'ab1', 'fasta', 'text'}, '输入类型必须是 ab1/fasta/text')
        require((self.path is None) != (self.text is None), '输入须提供路径或文本之一')
        require(self.text is None or type(self.text) is str, '输入文本类型错误')
        require(self.path is None or isinstance(self.path, (str, Path)), '输入路径类型错误')
        require(self.text is None or self.kind in {'text', 'fasta'}, 'AB1 必须是二进制文件')
        require(type(self.name) is str and bool(self.name.strip()) and type(self.sample) is str and bool(self.sample.strip()), '名称/样本不能为空')


@dataclass(frozen=True)
class ImportBatch:
    reads: tuple[ReadSnapshot, ...]
    imported_ids: tuple[str, ...]
    duplicate_sources: tuple[tuple[str, int], ...]
    status: str
    complete: bool
    reason: str = ''

    @property
    def display_message(self):
        return '导入完成' if self.complete else incomplete_message(self.reason)


class _ImportStop(RuntimeError):
    def __init__(self, status, reason):
        self.status, self.reason = status, reason
        super().__init__(reason)


class _ImportGuard:
    def __init__(self, limits, token):
        self.limits, self.token = limits, token
        self.start = self.read_start = time.perf_counter()

    def check(self):
        self.token.raise_if_cancelled()
        now = time.perf_counter()
        if now-self.start >= self.limits.task_timeout_seconds or now-self.read_start >= self.limits.read_timeout_seconds:
            raise _ImportStop('timed_out', '读段导入超时')


def _binary_tags(data, guard):
    """Validate every ABIF directory before parsing. Never decode Phred as UTF-8.

    Biopython's tag-value parser is reused behind this isolated adapter; version
    is retained in SourceSnapshot. PBAS/PCON/PLOC/DATA are independently checked.
    """
    require(data[:4] == b'ABIF' and len(data) >= 34, 'AB1 头损坏或被截断')
    head = struct.unpack('>H4sI2H3I', data[4:30])
    _, tag, _, _, stride, count, directory_size, offset = head
    # Instrument files reserve directory capacity; dataSize can exceed the
    # number of live entries * 28. Validate both live entries and that capacity.
    require(tag == b'tdir' and stride == 28 and count > 0 and directory_size >= count*stride and
            offset >= 34 and offset+directory_size <= len(data), 'AB1 目录损坏或被截断')
    tags, errors, present, raw_bytes = {}, {}, set(), {}
    for i in range(count):
        guard.check()
        pos = offset+i*stride
        tag, number, code, element_size, n, size, location, _ = struct.unpack('>4sI2H4I', data[pos:pos+28])
        try:
            name = tag.decode('ascii')+str(number)
        except UnicodeError as exc:
            raise ConsensusValidationError('AB1 标签名称损坏') from exc
        require(name not in present, 'AB1 重复标签')
        present.add(name)
        start = pos+20 if size <= 4 else location
        require(start >= 0 and start+size <= len(data) and
                (size <= 4 or start >= 34 and (start+size <= offset or start >= offset+directory_size)),
                f'AB1 {name} 字段被截断或位置损坏')
        raw = data[start:start+size]
        raw_bytes[name] = raw
        if name in {'PBAS1', 'PBAS2', 'PCON1', 'PCON2'}:
            require(element_size == 1 and code == 2 and n == size, f'AB1 {name} 字段结构损坏')
            tags[name] = raw
            continue
        try:
            require(n*element_size == size, f'AB1 {name} 长度不符')
            value = AbiIO._parse_tag_data(code, n, raw)
            tags[name] = raw if value is None else value
        except (AssertionError, ValueError, TypeError, struct.error) as exc:
            errors[name] = f'字段损坏：{name} ({type(exc).__name__})'
            tags[name] = {'raw_bytes': raw, 'diagnostic': errors[name]}
    return tags, errors, present, raw_bytes


def _int_values(value):
    if type(value) is int:
        return (value,)
    if isinstance(value, bytes):
        return tuple(value)
    require(isinstance(value, tuple) and all(type(v) is int for v in value), '数值标签类型错误')
    return value


def _trace(tags, errors, present, length, family, guard):
    diagnostics = list(errors.values())
    peaks, channels, order = (), {}, ''
    peak_tag = f'PLOC{family}'
    if peak_tag in present:
        try:
            peaks = _int_values(tags[peak_tag])
            require(len(peaks) == length and all(v >= 0 for v in peaks) and
                    all(a < b for a,b in zip(peaks, peaks[1:])), '峰位置数量、范围或顺序损坏')
        except (ConsensusValidationError, TypeError):
            diagnostics.append(f'峰图损坏：{peak_tag}，原标签保留，禁用峰跳转')
            peaks = ()
    else:
        diagnostics.append(f'峰图缺失：{peak_tag}')
    if 'FWO_1' in present:
        try:
            value = tags['FWO_1']
            order = value.decode('ascii') if isinstance(value, bytes) else value
            require(type(order) is str and len(order) == 4 and set(order) == set('ACGT'), '通道顺序损坏')
        except (UnicodeError, ConsensusValidationError):
            diagnostics.append('峰图损坏：FWO_1，禁用通道解释')
            order = ''
    else:
        diagnostics.append('峰图缺失：FWO_1')
    if order:
        for k, base in enumerate(order, 9):
            guard.check()
            tag = f'DATA{k}'
            if tag not in present:
                diagnostics.append(f'峰图缺失：{tag}')
                continue
            try:
                values = _int_values(tags[tag])
                require(bool(values), '峰图强度损坏')
                channels[base] = values
            except (ConsensusValidationError, TypeError):
                diagnostics.append(f'峰图损坏：{tag}，原标签保留')
        if len({len(v) for v in channels.values()}) > 1:
            diagnostics.append('峰图损坏：通道长度不一致，禁用通道显示')
            channels = {}
    if channels and peaks and peaks[-1] >= len(next(iter(channels.values()))):
        diagnostics.append('峰图损坏：峰位置超出通道范围，禁用峰跳转')
        peaks = ()
    status = 'complete' if peaks and len(channels) == 4 else 'partial' if peaks or channels else 'unavailable'
    return TraceSnapshot(status, peaks, channels, order,
                         f'PBAS{family}/PCON{family}/PLOC{family}/DATA9-12', tags, tuple(diagnostics))


def _read(source, seq, phred=None, trace=None, warnings=()):
    seq = normalise_dna(seq)
    return ReadSnapshot(new_id(), 1, source.sample, source, seq, digest(seq), phred,
                        'missing' if phred is None else 'available', TrimSelection(0, len(seq)),
                        trace or TraceSnapshot(), tuple(warnings))


def _ab1(data, name, path_hint, sample, guard):
    tags, errors, present, _ = _binary_tags(data, guard)
    family = 2 if 'PBAS2' in present else 1
    require(f'PBAS{family}' in present, 'AB1 没有碱基标签，不能作为 DNA 读段')
    try:
        seq = tags[f'PBAS{family}'].decode('ascii')
    except UnicodeError as exc:
        raise ConsensusValidationError('AB1 碱基编码损坏') from exc
    # AB1 called bases may not hide embedded whitespace as plain text can.
    require(not any(c.isspace() for c in seq), 'AB1 原始碱基编码错误')
    require(len(seq) <= guard.limits.max_read_bases, 'AB1 读段超过长度上限')
    quality_tag = f'PCON{family}'
    phred = tuple(tags[quality_tag]) if quality_tag in present else None
    require(phred is None or len(phred) == len(seq), 'AB1 存在但损坏的质量字段：长度不符')
    trace = _trace(tags, errors, present, len(seq), family, guard)
    warnings = trace.diagnostics + (() if phred is not None else (f'未提供与 PBAS{family} 匹配的 PCON{family} Phred 质量',))
    if sample == 'Sanger' and isinstance(tags.get('SMPL1'), bytes):
        try:
            sample = tags['SMPL1'].decode('utf-8') or name
        except UnicodeError:
            warnings += ('样本名称无法解码；原标签保留',)
    source = SourceSnapshot(new_id(), 'ab1', digest(data), 1, name, path_hint, sample,
                            f'ABIF-adapter-1/Biopython-{BIO_VERSION}', warnings)
    return (_read(source, seq, phred, trace, warnings),)


def _plain_inputs(data, kind, name, path_hint, sample, guard):
    try:
        value = data.decode('utf-8-sig')
    except UnicodeError as exc:
        raise ConsensusValidationError('普通序列须使用 UTF-8 文本') from exc
    if kind == 'text':
        entries = [(name, value)]
    else:
        entries, label, lines = [], None, []
        for line in value.splitlines():
            guard.check()
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if label is not None:
                    entries.append((label, ''.join(lines)))
                label, lines = line[1:].strip(), []
                require(bool(label), 'FASTA 条目名称为空')
            else:
                require(label is not None, 'FASTA 序列出现在首个标题之前')
                lines.append(line)
        if label is not None:
            entries.append((label, ''.join(lines)))
        require(bool(entries), 'FASTA 无条目')
    reads = []
    for index, (label, seq) in enumerate(entries, 1):
        guard.check()
        source = SourceSnapshot(new_id(), kind, digest(data), index, name, path_hint,
                                label if kind == 'fasta' else sample)
        read = _read(source, seq, warnings=('普通序列没有 Phred 质量和峰图',))
        require(len(read.raw_sequence) <= guard.limits.max_read_bases, '读段超过长度上限')
        reads.append(read)
        if len(reads) > guard.limits.max_sources:
            raise _ImportStop('resource_limited', 'FASTA 条目超过来源数量上限')
    return tuple(reads)


def _signature(read):
    return read.raw_sequence, read.phred, read.trace.to_dict()


def import_reads(inputs, *, existing=(), limits=None, cancellation=None):
    """All-or-nothing batch. On failure/cancel only the existing snapshots remain.

    Reimporting identical bytes + entry returns its existing identity, even after
    manual trimming. Equal sequences from different byte sources remain distinct.
    """
    limits = limits or MappingLimits()
    require(isinstance(limits, MappingLimits), 'limits 类型错误')
    token = cancellation or CancellationToken()
    existing = tuple(existing)
    require(all(isinstance(r, ReadSnapshot) for r in existing), 'existing 读段类型错误')
    by_key = {r.source.dedup_key: r for r in existing}
    require(len(by_key) == len(existing) and len({r.read_id for r in existing}) == len(existing) and
            len({r.source_id for r in existing}) == len(existing), 'existing ID/来源重复')
    inputs = tuple(inputs)
    require(bool(inputs) and all(isinstance(i, ImportInput) for i in inputs), '需要有效导入项')
    guard = _ImportGuard(limits, token)
    new, duplicates = [], []
    try:
        for item in inputs:
            guard.read_start = time.perf_counter()
            guard.check()
            if item.path is not None:
                path = Path(item.path)
                with path.open('rb') as stream:
                    chunks, size = [], 0
                    while True:
                        guard.check()
                        chunk = stream.read(min(65536, limits.max_file_bytes+1-size))
                        if not chunk:
                            break
                        chunks.append(chunk)
                        size += len(chunk)
                        if size > limits.max_file_bytes:
                            raise _ImportStop('resource_limited', '输入文件超过大小上限')
                    data = b''.join(chunks)
                name, hint = path.name, str(path.absolute())
            else:
                data = item.text.encode('utf-8')
                name, hint = item.name, ''
                if len(data) > limits.max_file_bytes:
                    raise _ImportStop('resource_limited', '输入文本超过大小上限')
            guard.check()
            reads = _ab1(data, name, hint, item.sample, guard) if item.kind == 'ab1' else (
                _plain_inputs(data, item.kind, name, hint, item.sample, guard))
            for read in reads:
                guard.check()
                key = read.source.dedup_key
                if key in by_key:
                    require(_signature(read) == _signature(by_key[key]), '重复来源的序列、质量或峰图不一致')
                    duplicates.append(key)
                    continue
                by_key[key] = read
                new.append(read)
                if len(by_key) > limits.max_sources:
                    raise _ImportStop('resource_limited', '来源数量超过上限')
        bounded_json_size(existing+tuple(new), limits.max_evidence_bytes, guard.check)
        guard.check()
        return ImportBatch(existing+tuple(new), tuple(r.read_id for r in new), tuple(duplicates), 'completed', True)
    except TaskCancelled:
        return ImportBatch(existing, (), (), 'cancelled', False, '导入已取消')
    except _ImportStop as exc:
        return ImportBatch(existing, (), (), exc.status, False, exc.reason)
    except EvidenceBudgetExceeded as exc:
        return ImportBatch(existing, (), (), 'resource_limited', False, str(exc))
    except (ConsensusValidationError, OSError, UnicodeError, struct.error, MemoryError) as exc:
        return ImportBatch(existing, (), (), 'failed', False, str(exc) or type(exc).__name__)
