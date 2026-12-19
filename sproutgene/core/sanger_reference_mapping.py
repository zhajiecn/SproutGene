"""Cancellable affine fitting alignment with complete optimal/near-best paths.

Full retained query is consumed; reference ends are free. Three-state DP bounds
an ordered traceback search (including suboptimal edges, not just optimal ties).
Explicit cell/memory/frontier/time budgets prevent unbounded path enumeration.
No result is called unique or no-hit after any interrupted search.
"""
from __future__ import annotations

from array import array
from dataclasses import dataclass
import heapq
import itertools
import json
import time
from uuid import NAMESPACE_URL, uuid5

from .sanger_consensus_models import (
    CANONICAL, EvidenceBudgetExceeded, MappingLimits, MappingParameters, MappingRun,
    PlacementCandidate, PlacementColumn, ReadPlacement, ReadSnapshot, ReferenceSnapshot,
    TaskContext, CompactCandidate, VALIDATION_CHECK, bounded_json_size, cigar_for, new_id, require,
)
from .tasks import CancellationToken, TaskCancelled
from .sanger_alignment_scores import (
    CheckpointOptions, CheckpointScoreAccess, DenseScoreAccess, ScoreGuard,
    ScoreResourceExceeded, ScoreStatistics,
)

NEG = float('-inf')
EPS = 1e-9
M, I, D = 0, 1, 2


def _matrix_storage(n, r, p):
    # Default integer scores are represented exactly by binary32 within this
    # conservative path-score bound. Fractional/large scores use binary64.
    values = (p.match, p.mismatch, p.gap_open, p.gap_extend, p.ambiguous)
    code = 'f' if all(float(v).is_integer() for v in values) and (n+r)*max(abs(v) for v in values) < 2**23 else 'd'
    return code, array(code).itemsize


class _Stop(RuntimeError):
    def __init__(self, status, reason):
        self.status, self.reason = status, reason
        super().__init__(reason)


class _Budget:
    def __init__(self, limits, token, progress):
        self.limits, self.token, self.progress = limits, token, progress
        self.started = self.read_started = time.perf_counter()
        self.cells = 0
        self.current_read = ''

    def check(self):
        self.token.raise_if_cancelled()
        now = time.perf_counter()
        if now-self.started >= self.limits.task_timeout_seconds:
            raise _Stop('timed_out', '定位任务超时')
        if now-self.read_started >= self.limits.read_timeout_seconds:
            raise _Stop('timed_out', '单读段定位超时')

    def report(self, stage, fraction):
        self.check()
        if self.progress is not None:
            self.progress(self.current_read, stage, fraction)
        self.check()


def _matrix(reference, query, p, budget):
    n, r = len(query), len(reference)
    width, cells = r+1, (n+1)*(r+1)
    if cells > budget.limits.max_direction_cells or budget.cells+cells > budget.limits.max_total_cells:
        raise _Stop('resource_limited', '定位矩阵单元超过上限')
    code, itemsize = _matrix_storage(n, r, p)
    if cells*3*itemsize > budget.limits.max_matrix_bytes:
        raise _Stop('resource_limited', '定位矩阵内存超过上限')
    budget.check()
    scores = [array(code, [NEG])*cells for _ in range(3)]
    a, b, c = scores
    for j in range(width):
        a[j] = 0.0  # free reference prefix, but no reference-only leading gaps
    budget.cells += cells
    for i, qb in enumerate(query, 1):
        row, prev = i*width, (i-1)*width
        b[row] = p.gap_open+(i-1)*p.gap_extend
        subst = {rb: p.ambiguous if qb not in CANONICAL or rb not in CANONICAL else
                 p.match if qb == rb else p.mismatch for rb in set(reference)}
        for j, rb in enumerate(reference, 1):
            if j % 256 == 0:
                budget.check()
            k, up, left, diagonal = row+j, prev+j, row+j-1, prev+j-1
            a[k] = max(a[diagonal], b[diagonal], c[diagonal])+subst[rb]
            b[k] = max(a[up]+p.gap_open, b[up]+p.gap_extend, c[up]+p.gap_open)
            c[k] = max(a[left]+p.gap_open, b[left]+p.gap_open, c[left]+p.gap_extend)
        if i % 16 == 0 or i == n:
            budget.report('matrix', i/n)
    return scores, width


@dataclass(frozen=True, slots=True)
class _Step:
    operation: str
    query_index: int | None
    reference_index: int | None
    anchor: int | None
    next: '_Step | None'
    length: int = 1


@dataclass(frozen=True)
class _DirectionResult:
    candidates: tuple[PlacementCandidate, ...]
    overflow_score: float | None = None


def _candidate(ref, read, view, start, end, strand, chain, score, p, compact=False):
    L = len(ref.sequence)
    # Only canonical starts are explored as finished paths. A second-lap copy
    # has exactly the same counterpart in the first lap, and is not a new hit.
    if start >= L or not 0 < end-start <= L:
        return None
    if compact:
        operations=[];counts={op:0 for op in '=XUID'}
        while chain is not None:
            op=chain.operation;length=chain.length;operations.extend(op*length);counts[op]+=length;chain=chain.next
        pairs=counts['=']+counts['X']+counts['U']
        if counts['=']+counts['X']<p.min_aligned_bases or counts['=']/max(1,pairs)+EPS<p.min_identity:return None
        runs=[]
        for op in operations:
            if runs and runs[-1][1]==op:runs[-1][0]+=1
            else:runs.append([1,op])
        cigar=''.join(f'{n}{op}' for n,op in runs)
        signature=json.dumps(['candidate-v2',ref.sequence_sha256,read.read_id,read.revision,
            p.to_dict(),strand,start,end-start,cigar],sort_keys=True,separators=(',',':'))
        return CompactCandidate(str(uuid5(NAMESPACE_URL,signature)),read.read_id,strand,start,end-start,score,cigar,
            counts['='],counts['X'],counts['U'],counts['I'],counts['D'],ref,read)
    columns = []
    while chain is not None:
        qi, ri = chain.query_index, chain.reference_index
        columns.append(PlacementColumn(chain.operation, ri, None if ri is None else ri % L,
            (chain.anchor % L if ref.topology == 'circular' else chain.anchor) if chain.anchor is not None else None,
            None if qi is None else view.raw_indexes[qi],
            '-' if ri is None else ref.sequence[ri % L], '-' if qi is None else view.sequence[qi]))
        chain = chain.next
    counts = {op: sum(c.operation == op for c in columns) for op in ('=', 'X', 'U', 'I', 'D')}
    pairs = counts['=']+counts['X']+counts['U']
    if counts['=']+counts['X'] < p.min_aligned_bases or counts['=']/max(1, pairs)+EPS < p.min_identity:
        return None
    signature = json.dumps([ref.sequence_sha256, read.read_id, read.revision, p.to_dict(), strand, start, end-start,
                            [(c.operation, c.raw_index, c.reference_lifted0, c.insertion_anchor0) for c in columns]],
                           sort_keys=True, separators=(',', ':'))
    return PlacementCandidate(str(uuid5(NAMESPACE_URL, signature)), read.read_id, strand, start, end-start,
                              score, tuple(columns), cigar_for(columns), counts['='], counts['X'], counts['U'],
                              counts['I'], counts['D'])


def _direction(ref, read, strand, p, budget, prepared, score_floor=None):
    view = read.oriented(strand)
    target = ref.sequence * (2 if ref.topology == 'circular' else 1)
    scores, width = prepared, prepared.width
    n, r = len(view.sequence), len(target)
    serial = itertools.count()
    frontier = []
    floor = NEG if score_floor is None else score_floor
    local_order = False
    jump_cache={}
    jump_enabled=getattr(budget,'compact',False) and all(float(v).is_integer() for v in (p.match,p.mismatch,p.gap_open,p.gap_extend,p.ambiguous)) and (n+r)*max(abs(v) for v in (p.match,p.mismatch,p.gap_open,p.gap_extend,p.ambiguous))<2**40

    def prefix_counts(seq):
        counts = {b: array('I', [0]) for b in 'ACGT'}
        for char in seq:
            for b in counts:
                counts[b].append(counts[b][-1]+(char == b))
        return counts

    ref_counts, query_counts = prefix_counts(target), prefix_counts(view.sequence)

    def push(i, j, state, tail, suffix, end, matches=0, pairs=0, canonical_pairs=0):
        # These are optimistic bounds, not another alignment algorithm. They
        # prune paths that cannot possibly pass the frozen gates, particularly
        # no-hit reads, without removing any qualifying optimal/near-best path.
        if end-j > len(ref.sequence):
            return
        possible_pairs = min(i, j, sum(query_counts[b][i] for b in 'ACGT'),
                             sum(ref_counts[b][j] for b in 'ACGT'))
        if canonical_pairs+possible_pairs < p.min_aligned_bases:
            return
        possible_matches = min(i, j, sum(min(query_counts[b][i], ref_counts[b][j]) for b in 'ACGT'))
        if (matches+possible_matches)/max(1, pairs+possible_matches)+EPS < p.min_identity:
            return
        bound = scores.get(strand, state, i, j)+suffix
        if bound == NEG or bound+EPS < floor:
            return
        if len(frontier) >= budget.limits.max_frontier_nodes:
            raise _Stop('resource_limited', '候选回溯队列超过上限')
        # Equal optimistic scores used to expand in FIFO breadth order: on a
        # long read, thousands of tied prefixes could branch before even one
        # full qualifying placement established the near-best score floor.
        # Prefer deeper paths only WITHIN the same score bound. This changes
        # traversal order, never the bounds, gates or set of accepted paths.
        depth = n-i+end-j
        node = (-bound, -depth, next(serial), i, j, state, tail, suffix, end,
                matches, pairs, canonical_pairs)
        if local_order:
            frontier.append(node)
        else:
            heapq.heappush(frontier, node)

    # Reference suffix is free. Ending in D would merely penalize that suffix
    # and create artificial terminal deletions, so only M and I are endpoints.
    for j in range(1, width):
        if j % 256 == 0:
            budget.check()
        push(n, j, M, None, 0.0, j)
        push(n, j, I, None, 0.0, j)
    best, candidates, seen, popped = None, [], set(), 0
    while frontier:
        budget.check()
        node = frontier.pop() if local_order else heapq.heappop(frontier)
        bound_neg, _, _, i, j, state, tail, suffix, end, matches, pairs, canonical_pairs = node
        if -bound_neg+EPS < floor:
            if local_order:continue
            break
        popped += 1
        if popped > budget.limits.max_traceback_nodes:
            raise _Stop('resource_limited', '候选回溯节点超过上限，尚未完成全部定位')
        if popped % 256 == 0:
            budget.report('traceback', min(1, popped/budget.limits.max_traceback_nodes))
        if i == 0:
            if state != M:
                continue
            candidate = _candidate(ref, read, view, j, end, strand, tail, suffix, p,getattr(budget,'compact',False))
            if candidate is None or candidate.candidate_id in seen:
                continue
            seen.add(candidate.candidate_id)
            if best is None:
                best = candidate.score
                floor = max(floor, best-p.near_score_delta)
                if getattr(budget,'local_traceback',False):
                    # The first qualifying path is proved best by the ordered
                    # admissible search. Only then enumerate the fixed window
                    # depth-first, keeping adjacent row blocks local. Below-floor
                    # branches are skipped individually, never terminate DFS.
                    local_order = True
                    frontier.sort(key=lambda node: node[1],reverse=True)
            if candidate.score+EPS < floor:
                continue
            if len(candidates) >= budget.limits.max_candidates:
                # This ordered (N+1)th witness proves truncation. A later better
                # opposite strand can make its score irrelevant to global delta.
                return _DirectionResult(tuple(candidates), best if local_order else candidate.score)
            candidates.append(candidate)
            continue
        if local_order and jump_enabled and state==M and floor!=NEG:
            # A score-only proof: skip a corridor only when every other
            # predecessor is below the fixed floor. Exact canonical matches
            # improve both biological gates. Cache by required prefix score,
            # never by location alone; no branch/history is merged.
            key=(i,j,floor-suffix)
            length=jump_cache.get(key)
            if length is None:
                length=0;ni,nj=i,j;ss=suffix
                while ni and nj and target[nj-1]==view.sequence[ni-1] and target[nj-1] in CANONICAL:
                    budget.check();ns=ss+p.match
                    values=[scores.get(strand,k,ni-1,nj-1)+ns for k in (M,I,D)]
                    if values[M]+EPS<floor or any(v+EPS>=floor for v in values[1:]):break
                    length+=1;ni-=1;nj-=1;ss=ns
                    popped+=1
                    if popped>budget.limits.max_traceback_nodes:raise _Stop('resource_limited','候选回溯节点超过上限，尚未完成全部定位')
                if len(jump_cache)<8192:jump_cache[key]=length
            if length:
                step=_Step('=',i-length,j-length,None,tail,length)
                push(i-length,j-length,M,step,suffix+p.match*length,end,matches+length,pairs+length,canonical_pairs+length)
                continue
        if state == M:
            if j == 0:
                continue
            rb, qb = target[j-1], view.sequence[i-1]
            op = 'U' if rb not in CANONICAL or qb not in CANONICAL else '=' if rb == qb else 'X'
            edge = p.ambiguous if op == 'U' else p.match if op == '=' else p.mismatch
            step = _Step(op, i-1, j-1, None, tail)
            for predecessor in (M, I, D):
                push(i-1, j-1, predecessor, step, suffix+edge, end,
                     matches+(op == '='), pairs+1, canonical_pairs+(op != 'U'))
        elif state == I:
            step = _Step('I', i-1, None, j, tail)
            for predecessor in (M, I, D):
                edge = p.gap_extend if predecessor == I else p.gap_open
                push(i-1, j, predecessor, step, suffix+edge, end, matches, pairs, canonical_pairs)
        elif j > 0:
            step = _Step('D', None, j-1, None, tail)
            for predecessor in (M, I, D):
                edge = p.gap_extend if predecessor == D else p.gap_open
                push(i, j-1, predecessor, step, suffix+edge, end, matches, pairs, canonical_pairs)
    budget.report('traceback', 1.0)
    return _DirectionResult(tuple(candidates))


def _map_read(ref, read, p, budget, score_guard=None):
    if read.trim.start0 == read.trim.end0:
        return ReadPlacement(read.read_id, 'excluded', True, reason='自动修剪后没有合格末端区间')
    query = read.oriented().sequence
    if min(sum(b in CANONICAL for b in query), sum(b in CANONICAL for b in ref.sequence)) < p.min_aligned_bases:
        return ReadPlacement(read.read_id, 'no_hit', True, reason='明确碱基数量不足最低定位门槛')
    target = ref.sequence * (2 if ref.topology == 'circular' else 1)
    cells = (len(query)+1)*(len(target)+1)
    _, itemsize = _matrix_storage(len(query), len(target), p)
    if score_guard is None and cells*6*itemsize > budget.limits.max_matrix_bytes:
        raise _Stop('resource_limited', '双方向定位矩阵内存超过上限')
    prepared = {}
    upper = {}
    try:
        for strand in (1, -1):
            oriented = read.oriented(strand).sequence
            if score_guard is None:
                arrays, width = _matrix(target, oriented, p, budget)
                prepared[strand] = DenseScoreAccess(strand, arrays, width)
                del arrays
            else:
                code, _ = _matrix_storage(len(oriented), len(target), p)
                if getattr(budget,'compact',False):
                    from .sanger_spooled_scores import SpooledScoreAccess
                    access=SpooledScoreAccess
                else:access=CheckpointScoreAccess
                prepared[strand] = access(target, oriented, p, strand, code, score_guard, **({'canonical_start_limit':len(ref.sequence)} if getattr(budget,'compact',False) and ref.topology=='circular' else {}))
            upper[strand] = prepared[strand].endpoint_upper()
        # Search strongest raw bound first, but only a qualifying full path may
        # establish the near-best floor. The access backend changes no gates.
        directions, best_so_far = [], None
        for strand in sorted((1, -1), key=lambda s: (-upper[s], -s)):
            scores = prepared.pop(strand)
            try:
                direction = _direction(ref, read, strand, p, budget, scores,
                                       None if best_so_far is None else best_so_far-p.near_score_delta)
            finally:
                scores.close()
            directions.append(direction)
            if direction.candidates:
                best_so_far = max(best_so_far if best_so_far is not None else NEG,
                                  max(c.score for c in direction.candidates))
    finally:
        for scores in prepared.values():
            scores.close()
    all_candidates = tuple(c for d in directions for c in d.candidates)
    if not all_candidates:
        return ReadPlacement(read.read_id, 'no_hit', True, reason='完整扫描后没有达到配对长度和 identity 门槛的候选')
    best = max(c.score for c in all_candidates)
    floor = best-p.near_score_delta
    kept = tuple(sorted((c for c in all_candidates if c.score+EPS >= floor),
                        key=lambda c: (-c.score, c.reference_start_lifted0, -c.strand, c.cigar, c.candidate_id)))
    overflow = len(kept) > budget.limits.max_candidates or any(
        d.overflow_score is not None and d.overflow_score+EPS >= floor for d in directions)
    if overflow:
        raise _Stop('resource_limited', f'可行候选超过 {budget.limits.max_candidates} 个，结果不完整')
    return ReadPlacement(read.read_id, 'unique' if len(kept) == 1 else 'ambiguous', True, kept,
                         kept[0].candidate_id if len(kept) == 1 else None,
                         '完整扫描，单一解释' if len(kept) == 1 else '多个最优或近最优解释，需明确复核')


def _map_reads(reference, reads, *, parameters=None, limits=None, context=None, cancellation=None, progress=None,
               score_options=None, score_statistics=None, compact=False):
    """Headless service, safe in a cooperative worker; returns immutable snapshots.

    Validation errors reject malformed requests. Runtime interruption is returned
    as complete=False, with unprocessed reads explicitly incomplete. No analysis
    columns or consensus product are emitted by this second-batch API.
    """
    require(isinstance(reference, ReferenceSnapshot), 'reference 类型错误')
    reads = tuple(reads)
    require(bool(reads) and all(isinstance(r, ReadSnapshot) for r in reads), '需要有效读段')
    require(len({r.read_id for r in reads}) == len(reads) and len({r.source_id for r in reads}) == len(reads) and
            len({r.source.dedup_key for r in reads}) == len(reads), '读段或来源重复，须先去重导入')
    p, lim = parameters or MappingParameters(), limits or MappingLimits()
    ctx = context or TaskContext.for_reference(reference)
    require(isinstance(p, MappingParameters) and isinstance(lim, MappingLimits) and isinstance(ctx, TaskContext), '请求参数类型错误')
    require(ctx.matches(reference), '任务上下文不匹配当前参考')
    token = cancellation or CancellationToken()
    budget = _Budget(lim, token, progress)
    budget.local_traceback = bool(score_options and score_options.native)
    budget.compact = compact
    schema = 2 if compact else 1
    guard = None if score_options is None else ScoreGuard(score_options, budget, score_statistics)
    placements, status, reason = [], 'completed', ''
    try:
        budget.check()
        if len(reference.sequence) > lim.max_reference_bases or len(reads) > lim.max_sources or any(len(r.raw_sequence) > lim.max_read_bases for r in reads):
            raise _Stop('resource_limited', '参考、原始读段长度或来源数量超过上限')
        expanded = len(reference.sequence)*(2 if reference.topology == 'circular' else 1)
        active = [r for r in reads if r.trim.end0 > r.trim.start0]
        cells = [(r.trim.end0-r.trim.start0+1)*(expanded+1) for r in active]
        if any(c > lim.max_direction_cells or (guard is None and c*6*_matrix_storage(r.trim.end0-r.trim.start0, expanded, p)[1] > lim.max_matrix_bytes)
               for r,c in zip(active,cells)) or 2*sum(cells) > lim.max_total_cells:
            raise _Stop('resource_limited', '双方向/环状扩展的预计矩阵超出单方向、任务或内存预算')
        bounded_json_size((reference, reads, p, lim, ctx), lim.max_evidence_bytes, budget.check)
        for index, read in enumerate(reads):
            budget.current_read = read.read_id
            budget.read_started = time.perf_counter()
            budget.report('read', index/len(reads))
            placements.append(_map_read(reference, read, p, budget, guard))
        budget.check()
        validation=VALIDATION_CHECK.set(budget.check)
        try:
            result = MappingRun(new_id(), 1, reference, reads, p, lim, ctx, tuple(placements), status, True, reason,
                                time.perf_counter()-budget.started, budget.cells,schema_version=schema,engine_version=str(schema))
        finally:VALIDATION_CHECK.reset(validation)
        bounded_json_size(result, lim.max_evidence_bytes, budget.check)
        budget.check()
        return result
    except TaskCancelled:
        status, reason = 'cancelled', '定位已取消'
    except _Stop as exc:
        status, reason = exc.status, exc.reason
    except ScoreResourceExceeded as exc:
        status, reason = 'resource_limited', str(exc)
    except EvidenceBudgetExceeded as exc:
        status, reason = 'resource_limited', str(exc)
    except Exception as exc:
        # Even a progress callback or allocation failure must not turn into no-hit.
        status, reason = 'failed', f'定位失败：{type(exc).__name__}: {exc}'
    for read in reads[len(placements):]:
        placements.append(ReadPlacement(read.read_id, 'failed' if status == 'failed' else 'incomplete', False, reason=reason))
    complete = status == 'completed'
    if compact and not complete:
        # No expensive validated partial pages or accepted decisions survive an
        # interrupted run; the immutable original inputs remain available.
        placements=[ReadPlacement(r.read_id,'failed' if status=='failed' else 'incomplete',False,reason=reason) for r in reads]
    if not complete and len(placements) == len(reads) and all(p.complete for p in placements):
        # Cancellation arriving just after the final read invalidates the run too.
        last = placements[-1]
        placements[-1] = ReadPlacement(last.read_id, 'incomplete', False, last.candidates, reason=reason)
    return MappingRun(new_id(), 1, reference, reads, p, lim, ctx, tuple(placements), status, complete, reason,
                      time.perf_counter()-budget.started, budget.cells,schema_version=schema,engine_version=str(schema))


def capacity_limits():
    """Versioned v2 profile, distinct from schema 1's frozen default limits."""
    return MappingLimits(max_candidates=8192,max_direction_cells=65_000_000,
        max_total_cells=500_000_000,max_matrix_bytes=64*1024*1024,
        max_traceback_nodes=5_000_000,max_frontier_nodes=200_000)


def map_reads_capacity(reference,reads,*,parameters=None,limits=None,context=None,cancellation=None,progress=None,statistics=None):
    """Full-domain schema 2 fitting alignment; compact paths and bounded native DP."""
    lim=limits or capacity_limits()
    require(lim.max_candidates<=8192,'容量 profile 候选硬上限为8192')
    options=CheckpointOptions(native=True,profile='sanger-capacity-v2',cache_blocks=1024,
        max_recurrence_updates=2_000_000_000)
    return _map_reads(reference,reads,parameters=parameters,limits=lim,context=context,cancellation=cancellation,
        progress=progress,score_options=options,score_statistics=statistics or ScoreStatistics(),compact=True)


def map_reads(reference, reads, *, parameters=None, limits=None, context=None, cancellation=None, progress=None):
    """Production API: dense scores, existing limits and schema 1 unchanged."""
    return _map_reads(reference, reads, parameters=parameters, limits=limits, context=context,
                      cancellation=cancellation, progress=progress)


@dataclass(frozen=True)
class CheckpointDiagnostic:
    """C1 diagnostic output, deliberately not a MappingRun/archive API.

    C2 must version persisted engine/candidate evidence before UI adoption.
    This result cannot be passed to build_consensus or saved as a workspace.
    """
    status: str
    complete: bool
    reason: str
    placements: tuple[ReadPlacement, ...]
    evaluated_cells: int
    elapsed_seconds: float
    statistics: ScoreStatistics
    options: CheckpointOptions


def diagnose_checkpoint_mapping(reference, reads, *, parameters=None, limits=None, context=None,
                                cancellation=None, progress=None, options=None):
    """Explicit opt-in prototype; old logical/candidate budgets still apply."""
    options = CheckpointOptions() if options is None else options
    require(isinstance(options, CheckpointOptions), '检查点原型参数类型错误')
    statistics = ScoreStatistics()
    run = _map_reads(reference, reads, parameters=parameters, limits=limits, context=context,
                     cancellation=cancellation, progress=progress,
                     score_options=options, score_statistics=statistics)
    assert statistics.resident_score_bytes == 0
    return CheckpointDiagnostic(run.status, run.complete, run.reason, run.placements,
                                run.evaluated_cells, run.elapsed_seconds, statistics, options)
