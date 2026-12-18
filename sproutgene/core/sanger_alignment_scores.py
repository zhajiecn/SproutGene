"""C1 score-access contract and bounded checkpoint prototype.

The dense recurrence remains in sanger_reference_mapping as the reference.
This module has no Qt, file cache, seed windows or persisted candidate schema.
All reference columns are scanned; a block inherits all three affine states.
"""
from __future__ import annotations

from array import array
from collections import OrderedDict
from dataclasses import dataclass
import hashlib
import json
import struct
from typing import Protocol

from .sanger_consensus_models import CANONICAL, integer, require

NEG = float('-inf')
M, I, D = 0, 1, 2


class ScoreAccess(Protocol):
    strand: int
    width: int
    query_length: int

    def get(self, strand: int, state: int, i: int, j: int) -> float: ...
    def endpoint_upper(self) -> float: ...
    def close(self) -> None: ...


def _coordinates(access, strand, state, i, j):
    if type(strand) is not int or strand != access.strand:
        raise ValueError('评分方向不匹配')
    if type(state) is not int or state not in (M, I, D):
        raise ValueError('非法评分状态')
    if type(i) is not int or type(j) is not int or not (0 <= i <= access.query_length and 0 <= j < access.width):
        raise ValueError('评分坐标越界')
    if access.closed:
        raise ValueError('评分访问层已关闭')


class DenseScoreAccess:
    """Adapter, retaining the old dense arrays and precision unchanged."""

    def __init__(self, strand, scores, width):
        self.strand, self.scores, self.width = strand, scores, width
        self.query_length = len(scores[0]) // width - 1
        self.closed = False

    def get(self, strand, state, i, j):
        _coordinates(self, strand, state, i, j)
        return self.scores[state][i*self.width+j]

    def endpoint_upper(self):
        if self.closed:
            raise ValueError('评分访问层已关闭')
        last = self.query_length*self.width
        return max(max(self.scores[s][last+1:last+self.width]) for s in (M, I))

    def close(self):
        self.closed = True
        self.scores = ()


@dataclass(frozen=True)
class CheckpointOptions:
    """Diagnostic-only versioned budgets, separate from old logical cells.

    max_score_bytes includes checkpoints, rolling arrays, and block arrays for
    every live direction. It excludes Python container overhead (measure RSS).
    Each interior DP cell updates three states; recomputation counts again.
    """
    interval: int = 32
    cache_blocks: int = 1
    max_score_bytes: int = 64 * 1024 * 1024
    max_recurrence_updates: int = 300_000_000
    profile: str = 'sanger-checkpoint-c1-prototype-v1'
    native: bool = False

    def __post_init__(self):
        for name in ('interval', 'cache_blocks', 'max_score_bytes', 'max_recurrence_updates'):
            integer(getattr(self, name), name, 1)
        require(self.profile in ('sanger-checkpoint-c1-prototype-v1','sanger-capacity-v2'), '未知检查点评分版本')
        require(type(self.native) is bool, 'native 必须是 bool')


@dataclass
class ScoreStatistics:
    logical_cells: int = 0
    scan_updates: int = 0
    recompute_updates: int = 0
    resident_score_bytes: int = 0
    peak_score_bytes: int = 0
    checkpoint_bytes_built: int = 0
    block_builds: int = 0
    block_hits: int = 0
    block_evictions: int = 0
    peak_cached_blocks: int = 0
    resident_spool_bytes: int = 0
    spool_bytes_written: int = 0
    peak_spool_bytes: int = 0
    spool_reads: int = 0

    @property
    def recurrence_updates(self):
        return self.scan_updates + self.recompute_updates


class ScoreResourceExceeded(RuntimeError):
    pass


class ScoreStorageError(RuntimeError):
    pass


class ScoreGuard:
    """One shared allocation/work account for both directions and all reads."""

    def __init__(self, options, budget, statistics):
        self.options, self.budget, self.stats = options, budget, statistics
        self.byte_limit = min(options.max_score_bytes, budget.limits.max_matrix_bytes)

    def reserve(self, size):
        self.budget.check()
        if self.stats.resident_score_bytes+size > self.byte_limit:
            raise ScoreResourceExceeded('检查点驻留评分内存超过上限')
        self.stats.resident_score_bytes += size
        self.stats.peak_score_bytes = max(self.stats.peak_score_bytes, self.stats.resident_score_bytes)

    def release(self, size):
        self.stats.resident_score_bytes -= size
        assert self.stats.resident_score_bytes >= 0

    def allow_work(self, updates):
        self.budget.check()
        if self.stats.recurrence_updates+updates > self.options.max_recurrence_updates:
            raise ScoreResourceExceeded('评分实际递推工作（含块重算）超过上限')


@dataclass(frozen=True)
class _Checkpoint:
    row: int
    identity: str
    payloads: tuple[bytes, bytes, bytes]
    sha256: str


@dataclass(frozen=True)
class _Block:
    low: int
    high: int
    identity: str
    payloads: tuple[bytes, bytes, bytes]
    sha256: str


def _record_digest(identity, row, payloads):
    h = hashlib.sha256((identity+':'+str(row)).encode())
    for payload in payloads:
        h.update(payload)
    return h.hexdigest()


class CheckpointScoreAccess:
    """Immutable full-width checkpoints plus a finite LRU of exact blocks."""

    def __init__(self, reference, query, parameters, strand, code, guard):
        require(type(strand) is int and strand in (1, -1), '评分方向错误')
        require(code in ('f', 'd'), '评分精度错误')
        self.reference, self.query, self.parameters = reference, query, parameters
        self._reference_bytes = reference.encode('ascii')
        if guard.options.native:
            from .sanger_native_scores import load_kernel
            load_kernel()  # Fail explicitly; never silently change budget/backend.
        self.strand, self.code, self.guard = strand, code, guard
        self.width, self.query_length = len(reference)+1, len(query)
        self.itemsize = array(code).itemsize
        self.options, self.stats = guard.options, guard.stats
        self.closed, self._owned_bytes = False, 0
        self._checkpoints, self._verified, self._blocks = {}, {}, OrderedDict()
        self._verified_blocks = {}
        self._identity = hashlib.sha256(json.dumps(
            [reference, query, parameters.to_dict(), strand, code, self.width,
             self.options.interval, self.options.profile], sort_keys=True).encode()).hexdigest()
        try:
            self._scan()
        except BaseException:
            self.close()
            raise

    def _reserve(self, size):
        self.guard.reserve(size)
        self._owned_bytes += size

    def _release(self, size):
        self.guard.release(size)
        self._owned_bytes -= size

    def _snapshot(self, row, scores):
        size = 3*self.width*self.itemsize
        self._reserve(size)  # byte copy coexists with rolling arrays
        payloads = tuple(s.tobytes() for s in scores)
        self._checkpoints[row] = _Checkpoint(row, self._identity, payloads,
                                            _record_digest(self._identity, row, payloads))
        self.stats.checkpoint_bytes_built += size

    def _verify(self, row):
        self.guard.budget.check()
        record = self._checkpoints.get(row)
        if record is None:
            raise ScoreStorageError('检查点缺失，不能填零继续计算')
        # Immutable bytes/record are trusted only after verification. A replaced
        # record is verified again; no mutable decoded row is kept as evidence.
        if self._verified.get(row) is record:
            return record
        if (record.row != row or record.identity != self._identity or len(record.payloads) != 3 or
                any(type(b) is not bytes or len(b) != self.width*self.itemsize for b in record.payloads) or
                _record_digest(record.identity, row, record.payloads) != record.sha256):
            raise ScoreStorageError('检查点输入、精度、范围或摘要不符')
        self._verified[row] = record
        return record

    def _advance(self, i, previous, current, recompute):
        p, r = self.parameters, len(self.reference)
        a, b, c = current
        pa, pb, pc = previous
        a[0], b[0], c[0] = NEG, p.gap_open+(i-1)*p.gap_extend, NEG
        qb = self.query[i-1]
        subst = {rb: p.ambiguous if qb not in CANONICAL or rb not in CANONICAL else
                 p.match if qb == rb else p.mismatch for rb in set(self.reference)}
        chunk = 4096 if self.options.native else 256
        for start in range(1, r+1, chunk):
            stop = min(r+1, start+chunk)
            self.guard.allow_work(3*(stop-start))
            if self.options.native:
                from .sanger_native_scores import advance
                advance(self.code,self._reference_bytes,qb,start,stop,previous,current,p)
            else:
                for j in range(start, stop):
                    a[j] = max(pa[j-1], pb[j-1], pc[j-1])+subst[self.reference[j-1]]
                    b[j] = max(pa[j]+p.gap_open, pb[j]+p.gap_extend, pc[j]+p.gap_open)
                    c[j] = max(a[j-1]+p.gap_open, b[j-1]+p.gap_open, c[j-1]+p.gap_extend)
            if recompute:
                self.stats.recompute_updates += 3*(stop-start)
            else:
                self.stats.scan_updates += 3*(stop-start)

    def _scan(self):
        n, width = self.query_length, self.width
        cells = (n+1)*width
        budget = self.guard.budget
        if cells > budget.limits.max_direction_cells or budget.cells+cells > budget.limits.max_total_cells:
            raise ScoreResourceExceeded('定位矩阵逻辑单元超过上限')
        budget.check()
        # Reserve the predictable peak before allocating. The LRU is empty at
        # scan time; the other direction's checkpoints may already be live.
        checkpoints = n//self.options.interval+1+(n % self.options.interval != 0)
        scratch = 6*width*self.itemsize
        if self.stats.resident_score_bytes+(checkpoints*3*width*self.itemsize)+scratch > self.guard.byte_limit:
            raise ScoreResourceExceeded('检查点与滚动评分预计内存超过上限')
        budget.cells += cells
        self.stats.logical_cells += cells
        self._reserve(scratch)
        try:
            previous = [array(self.code, [NEG])*width for _ in range(3)]
            current = [array(self.code, [NEG])*width for _ in range(3)]
            for j in range(width):
                previous[M][j] = 0.0
            self._snapshot(0, previous)
            for i in range(1, n+1):
                self._advance(i, previous, current, False)
                previous, current = current, previous
                if i % self.options.interval == 0 or i == n:
                    self._snapshot(i, previous)
                if i % 16 == 0 or i == n:
                    budget.report('matrix', i/max(1, n))
        finally:
            self._release(scratch)

    def _block(self, low):
        self.guard.budget.check()
        if low in self._blocks:
            self.stats.block_hits += 1
            self._blocks.move_to_end(low)
            record = self._blocks[low]
            if self._verified_blocks.get(low) is not record:
                expected_high = min(self.query_length, low+self.options.interval)
                if (record.low != low or record.high != expected_high or record.identity != self._identity or
                        len(record.payloads) != 3 or any(type(p) is not bytes or
                        len(p) != (expected_high-low+1)*self.width*self.itemsize for p in record.payloads) or
                        _record_digest(record.identity, low, record.payloads) != record.sha256):
                    raise ScoreStorageError('缓存块输入、方向、精度、范围或摘要不符')
                self._verified_blocks[low] = record
            return record
        high = min(self.query_length, low+self.options.interval)
        record = self._verify(low)
        rows = high-low+1
        size = 3*rows*self.width*self.itemsize
        while self._blocks and (len(self._blocks) >= self.options.cache_blocks or
                                self.stats.resident_score_bytes+size > self.guard.byte_limit):
            old_low, old = self._blocks.popitem(last=False)
            self._verified_blocks.pop(old_low, None)
            self._release(sum(len(s) for s in old.payloads))
            self.stats.block_evictions += 1
            del old
        self._reserve(size)
        try:
            scores = [array(self.code, [NEG])*(rows*self.width) for _ in range(3)]
            for state in (M, I, D):
                memoryview(scores[state]).cast('B')[:self.width*self.itemsize] = record.payloads[state]
            for i in range(low+1, high+1):
                previous = [memoryview(s)[(i-low-1)*self.width:(i-low)*self.width] for s in scores]
                current = [memoryview(s)[(i-low)*self.width:(i-low+1)*self.width] for s in scores]
                self._advance(i, previous, current, True)
                self.guard.budget.report('recompute', (i-low)/(high-low))
            del previous, current  # views must not keep working arrays alive
            payloads = []
            for state in (M, I, D):
                # Account the immutable copy while its working array is live.
                # Freeze one state at a time, avoiding a second entire block.
                state_bytes = len(scores[state])*self.itemsize
                self._reserve(state_bytes)
                try:
                    payloads.append(scores[state].tobytes())
                    scores[state] = None
                finally:
                    self._release(state_bytes)
            payloads = tuple(payloads)
            record = _Block(low, high, self._identity, payloads,
                            _record_digest(self._identity, low, payloads))
        except BaseException:
            self._release(size)
            raise
        self._blocks[low] = record
        self._verified_blocks[low] = record
        self.stats.block_builds += 1
        self.stats.peak_cached_blocks = max(self.stats.peak_cached_blocks, len(self._blocks))
        return record

    def get(self, strand, state, i, j):
        _coordinates(self, strand, state, i, j)
        if i % self.options.interval == 0 or i == self.query_length:
            record = self._verify(i)
            return struct.unpack_from('='+self.code, record.payloads[state], j*self.itemsize)[0]
        low = i//self.options.interval*self.options.interval
        block = self._block(low)
        return struct.unpack_from('='+self.code, block.payloads[state],
                                  ((i-low)*self.width+j)*self.itemsize)[0]

    def endpoint_upper(self):
        if self.closed:
            raise ValueError('评分访问层已关闭')
        record = self._verify(self.query_length)
        # Iteration views do not allocate a decoded full row or retain a cache.
        return max(max(memoryview(record.payloads[s]).cast(self.code)[1:]) for s in (M, I))

    def close(self):
        if not self.closed:
            self.guard.release(self._owned_bytes)
            self._owned_bytes = 0
            self._blocks.clear()
            self._verified_blocks.clear()
            self._verified.clear()
            self._checkpoints.clear()
            self.closed = True
