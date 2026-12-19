"""C1 dense/state/path oracles and bounded recomputation failure controls."""
from dataclasses import replace
import itertools
import json
from pathlib import Path
import random
import threading
import time

import pytest

from sproutgene.core.sanger_alignment_scores import (
    CheckpointOptions, CheckpointScoreAccess, DenseScoreAccess, ScoreGuard,
    ScoreResourceExceeded, ScoreStatistics, ScoreStorageError,
)
from sproutgene.core.sanger_consensus_models import (
    ConsensusValidationError, MappingLimits, MappingParameters, ReferenceSnapshot,
)
from sproutgene.core.sanger_reference_mapping import (
    _Budget, _matrix, _matrix_storage, diagnose_checkpoint_mapping, map_reads,
)
from sproutgene.core.sanger_consensus import build_consensus
from sproutgene.core.tasks import CancellationToken
from scripts.g5_consensus_capacity_baseline import load_cases, request, text_read
from scripts.g5_consensus_mapping_oracle import exhaustive_fitting

INTERVALS = (1, 2, 31, 32, 33, 64, 128)
FIX = Path(__file__).parent/'fixtures/g5_consensus_mapping/affine_cases.json'
FROZEN = json.loads(FIX.read_text(encoding="utf-8"))


def access(ref, query, p=None, strand=1, *, options=None, limits=None, token=None, progress=None):
    p = p or MappingParameters()
    budget = _Budget(limits or MappingLimits(), token or CancellationToken(), progress)
    stats = ScoreStatistics()
    guard = ScoreGuard(options or CheckpointOptions(), budget, stats)
    code, _ = _matrix_storage(len(query), len(ref), p)
    return CheckpointScoreAccess(ref, query, p, strand, code, guard), stats, budget


@pytest.mark.parametrize('interval', INTERVALS)
@pytest.mark.parametrize('shape', ['integer_gap', 'fractional', 'large_integer'])
@pytest.mark.parametrize('strand', [1, -1])
def test_every_state_matches_dense_across_boundaries_and_tail(interval, shape, strand):
    # A long gap crosses 31/32/33 boundaries; unknown bases and tail rows remain.
    rng = random.Random(20261006)
    ref = ''.join(rng.choice('ACGTN') for _ in range(83))
    query = ref[:17]+ref[30:]+('ACGT' if strand == 1 else 'TGCA')
    p = MappingParameters()
    if shape == 'fractional':
        p = replace(p, match=1.25, mismatch=-1.75, gap_open=-2.5, gap_extend=-.5)
    elif shape == 'large_integer':
        p = replace(p, match=1_000_000)
    dense_arrays, width = _matrix(ref, query, p, _Budget(MappingLimits(), CancellationToken(), None))
    dense = DenseScoreAccess(strand, dense_arrays, width)
    checkpoint, stats, _ = access(ref, query, p, strand, options=CheckpointOptions(interval=interval))
    try:
        assert checkpoint.code == ('f' if shape == 'integer_gap' else 'd')
        for i in range(len(query)+1):
            for j in range(len(ref)+1):
                for state in (0, 1, 2):
                    assert checkpoint.get(strand, state, i, j) == dense.get(strand, state, i, j)
        assert checkpoint.endpoint_upper() == dense.endpoint_upper()
        assert stats.scan_updates == 3*len(ref)*len(query)
        assert stats.peak_cached_blocks <= 1
        assert stats.logical_cells == (len(query)+1)*(len(ref)+1)
    finally:
        checkpoint.close(); dense.close()
    assert stats.resident_score_bytes == 0


def signatures(result):
    return {(c.reference_start_lifted0, c.reference_span, c.strand,
             ''.join(col.operation for col in c.columns)): c.score
            for placement in result.placements for c in placement.candidates}


@pytest.mark.parametrize('case', FROZEN['cases'], ids=lambda c: c['id'])
@pytest.mark.parametrize('interval', [1, 2, 3, 32])
def test_frozen_all_paths_vs_independent_enumeration(case, interval):
    p = MappingParameters(**FROZEN['parameters'])
    ref = ReferenceSnapshot.create(case['reference'], topology=case['topology'])
    read = text_read(case['query'], case['id'])
    result = diagnose_checkpoint_mapping(ref, [read], parameters=p,
        limits=MappingLimits(max_candidates=512, max_traceback_nodes=1_000_000),
        options=CheckpointOptions(interval=interval))
    expected = {(v['start0'], v['span'], v['strand'], v['operations']): v['score'] for v in case['expected']}
    assert expected == exhaustive_fitting(case['reference'], case['query'], case['topology'], p.to_dict())
    assert result.complete, result.reason
    assert signatures(result) == expected


@pytest.mark.parametrize('ref,query,topology', [
    (''.join(r), ''.join(q), t) for r in itertools.product('ACN', repeat=3)
    for q in itertools.product('ACN', repeat=2) for t in ('linear', 'circular')])
def test_486_small_spaces_vs_independent_paths(ref, query, topology):
    p = MappingParameters(**FROZEN['parameters'])
    result = diagnose_checkpoint_mapping(ReferenceSnapshot.create(ref, topology=topology),
        [text_read(query, 'small')], parameters=p, limits=MappingLimits(max_candidates=512),
        options=CheckpointOptions(interval=1 if topology == 'linear' else 2))
    assert result.complete, result.reason
    assert signatures(result) == exhaustive_fitting(ref, query, topology, p.to_dict())


CASES = [c for c in load_cases() if c['kind'] == 'text' and c['expected_status'] == 'completed']


@pytest.mark.parametrize('case', CASES, ids=lambda c: c['id'])
@pytest.mark.parametrize('interval', INTERVALS)
def test_capacity_full_sets_gap_groups_reverse_and_circle(case, interval):
    ref, reads, p, lim = request(case)
    # Old matrix-memory boundary is dense-specific, not a prototype estimate.
    lim = replace(lim, max_matrix_bytes=512*1024*1024)
    dense = map_reads(ref, reads, parameters=p, limits=lim)
    proto = diagnose_checkpoint_mapping(ref, reads, parameters=p, limits=lim,
                                       options=CheckpointOptions(interval=interval))
    assert dense.complete and proto.complete, proto.reason
    assert proto.placements == dense.placements  # IDs, raw indexes, lifted anchors, scores, order.
    assert proto.evaluated_cells == dense.evaluated_cells


@pytest.mark.parametrize('event', ['insertion', 'deletion'])
@pytest.mark.parametrize('interval', [2, 31, 32, 33, 64])
def test_traceback_gap_crosses_block_boundary(event, interval):
    rng = random.Random(41309)
    reference = ''.join(rng.choice('ACGT') for _ in range(93))
    query = reference[:29]+'TTGCA'+reference[29:] if event == 'insertion' else reference[:29]+reference[34:]
    p = MappingParameters(min_aligned_bases=80, min_identity=1, near_score_delta=0)
    lim = MappingLimits(max_candidates=512, max_traceback_nodes=1_000_000)
    ref, reads = ReferenceSnapshot.create(reference), [text_read(query, 'gap')]
    dense = map_reads(ref, reads, parameters=p, limits=lim)
    proto = diagnose_checkpoint_mapping(ref, reads, parameters=p, limits=lim,
                                       options=CheckpointOptions(interval=interval))
    assert proto.complete and dense.complete, (proto.reason, dense.reason)
    assert proto.placements == dense.placements
    assert any(c.insertions if event == 'insertion' else c.deletions for c in proto.placements[0].candidates)


def test_highest_raw_score_is_not_a_qualifying_floor():
    # Raw best is 5.5 with only three pairs; the four-pair qualifying best is 3.
    p = MappingParameters(min_aligned_bases=4, min_identity=0, match=2, mismatch=-3,
                          gap_open=-.25, gap_extend=-.25, near_score_delta=0)
    ref, reads = ReferenceSnapshot.create('ACGT'), [text_read('ATGT', 'gated')]
    expected = exhaustive_fitting('ACGT', 'ATGT', 'linear', p.to_dict())
    arrays, width = _matrix('ACGT', 'ATGT', p, _Budget(MappingLimits(), CancellationToken(), None))
    raw_upper = max(max(arrays[s][4*width+1:5*width]) for s in (0, 1))
    assert raw_upper > max(expected.values())
    proto = diagnose_checkpoint_mapping(ref, reads, parameters=p, options=CheckpointOptions(interval=2))
    assert proto.complete and signatures(proto) == expected and expected


def test_lru_evicts_before_allocation_and_recharges_rebuild():
    cp, stats, _ = access('ACGTACGT', 'ACGTA', options=CheckpointOptions(interval=2, cache_blocks=1))
    try:
        scan = stats.scan_updates
        cp.get(1, 0, 1, 1)
        assert stats.recompute_updates == 3*2*8
        cp.get(1, 1, 1, 2)
        assert stats.block_hits == 1
        cp.get(1, 0, 3, 3)
        cp.get(1, 0, 1, 1)
        assert stats.block_builds == 3 and stats.block_evictions == 2
        assert stats.recompute_updates == 3*3*2*8 and stats.scan_updates == scan
        assert stats.peak_cached_blocks == 1
    finally:
        cp.close()
    assert stats.resident_score_bytes == 0


@pytest.mark.parametrize('limit,success', [(864, True), (863, False)])
def test_exact_resident_score_memory_boundary(limit, success):
    cp, stats, _ = access('ACGTACGT', 'ACGTA', options=CheckpointOptions(interval=2, max_score_bytes=limit))
    try:
        if success:
            cp.get(1, 0, 1, 1)
            assert stats.peak_score_bytes == 864
        else:
            with pytest.raises(ScoreResourceExceeded, match='内存'):
                cp.get(1, 0, 1, 1)
            assert stats.resident_score_bytes == 432
    finally:
        cp.close()
    assert stats.resident_score_bytes == 0


@pytest.mark.parametrize('damage', ['payload', 'identity', 'range'])
def test_immutable_cached_block_replacement_is_verified(damage):
    cp, stats, _ = access('ACGTACGT', 'ACGTA', options=CheckpointOptions(interval=2))
    try:
        cp.get(1, 0, 1, 1)
        record = cp._blocks[0]
        if damage == 'payload':
            cp._blocks[0] = replace(record, payloads=(b'X'+record.payloads[0][1:], *record.payloads[1:]))
        elif damage == 'identity':
            cp._blocks[0] = replace(record, identity='wrong-strand-input')
        else:
            cp._blocks[0] = replace(record, high=3)
        with pytest.raises(ScoreStorageError): cp.get(1, 0, 1, 1)
    finally:
        cp.close()
    assert stats.resident_score_bytes == 0


@pytest.mark.parametrize('limit,success', [(168, True), (167, False)])
def test_exact_actual_work_boundary_counts_failed_partial_block(limit, success):
    cp, stats, _ = access('ACGTACGT', 'ACGTA', options=CheckpointOptions(interval=2, max_recurrence_updates=limit))
    try:
        if success:
            cp.get(1, 0, 1, 1)
            assert stats.recurrence_updates == 168
        else:
            with pytest.raises(ScoreResourceExceeded, match='递推'):
                cp.get(1, 0, 1, 1)
            assert stats.recurrence_updates == 144
            assert not cp._blocks and stats.resident_score_bytes == 432
    finally:
        cp.close()


@pytest.mark.parametrize('damage', ['missing', 'payload', 'identity', 'row', 'precision'])
def test_missing_or_tampered_checkpoint_never_becomes_zero(damage):
    cp, stats, _ = access('ACGTACGT', 'ACGTA', options=CheckpointOptions(interval=2))
    try:
        cp.get(1, 0, 0, 1)  # Check again even if old immutable record was verified.
        record = cp._checkpoints[0]
        if damage == 'missing':
            del cp._checkpoints[0]
        elif damage == 'payload':
            cp._checkpoints[0] = replace(record, payloads=(b'X'+record.payloads[0][1:], *record.payloads[1:]))
        elif damage == 'identity':
            cp._checkpoints[0] = replace(record, identity='different-input')
        elif damage == 'row':
            cp._checkpoints[0] = replace(record, row=2)
        else:
            cp._checkpoints[0] = replace(record, payloads=tuple(p[:-4] for p in record.payloads))
        with pytest.raises(ScoreStorageError):
            cp.get(1, 0, 1, 1)
    finally:
        cp.close()
    assert stats.resident_score_bytes == 0


@pytest.mark.parametrize('args', [(-1, 0, 0, 0), (1, 3, 0, 0), (1, 0, -1, 0),
                                   (1, 0, 0, 9), (1, 0, True, 0)])
def test_score_access_rejects_wrong_direction_state_or_coordinates(args):
    cp, _, _ = access('ACGTACGT', 'ACGTA')
    try:
        with pytest.raises(ValueError): cp.get(*args)
    finally:
        cp.close()
    with pytest.raises(ValueError): cp.get(1, 0, 0, 0)


@pytest.mark.parametrize('stage', ['pre', 'matrix', 'recompute', 'traceback'])
def test_cancel_all_computation_stages_is_incomplete_and_releases_storage(stage):
    token = CancellationToken()
    if stage == 'pre': token.cancel()
    def progress(read_id, seen, fraction):
        if stage == seen: token.cancel()
    result = diagnose_checkpoint_mapping(ReferenceSnapshot.create('A'*180),
        [text_read('A'*140, stage)], cancellation=token, progress=progress,
        parameters=MappingParameters(min_aligned_bases=140, min_identity=1, near_score_delta=0))
    assert result.status == 'cancelled' and not result.complete
    assert all(p.status == 'incomplete' for p in result.placements)
    assert result.statistics.resident_score_bytes == 0
    with pytest.raises((ConsensusValidationError, TypeError, AttributeError)):
        build_consensus(result)  # Prototype is deliberately not a persisted MappingRun.


@pytest.mark.parametrize('change,reason', [
    ({'max_score_bytes': 1}, '内存'), ({'max_recurrence_updates': 1}, '递推')])
def test_prototype_budgets_never_produce_no_hit_or_complete_partial(change, reason):
    result = diagnose_checkpoint_mapping(ReferenceSnapshot.create('AAAAA'), [text_read('AAA', 'budget')],
        parameters=MappingParameters(min_aligned_bases=3), options=CheckpointOptions(**change))
    assert not result.complete and result.status == 'resource_limited' and reason in result.reason
    assert result.placements[0].status == 'incomplete'
    assert result.statistics.resident_score_bytes == 0


@pytest.mark.parametrize('field,value', [('max_direction_cells', 44), ('max_total_cells', 89)])
def test_old_logical_cell_limits_keep_old_meaning(field, value):
    result = diagnose_checkpoint_mapping(ReferenceSnapshot.create('AGCTACGA'), [text_read('ACGA', 'limit')],
        parameters=MappingParameters(min_aligned_bases=4), limits=replace(MappingLimits(), **{field: value}))
    assert not result.complete and '预计矩阵' in result.reason
    assert result.evaluated_cells == result.statistics.logical_cells == result.statistics.scan_updates == 0


@pytest.mark.parametrize('field', ['read_timeout_seconds', 'task_timeout_seconds'])
def test_real_timeout_is_incomplete(field):
    result = diagnose_checkpoint_mapping(ReferenceSnapshot.create('ACGT'*300),
        [text_read('ACGT'*60, field)], limits=replace(MappingLimits(), **{field: .005}))
    assert result.status == 'timed_out' and not result.complete and result.elapsed_seconds < 1
    assert result.statistics.resident_score_bytes == 0


def test_real_thread_cancellation_responds_without_waiting_for_scan_completion():
    token = CancellationToken()
    timer = threading.Timer(.025, token.cancel); timer.start()
    try:
        result = diagnose_checkpoint_mapping(ReferenceSnapshot.create('ACGT'*1000),
            [text_read('ACGT'*200, 'cancel-thread')], cancellation=token)
    finally:
        timer.join()
    assert result.status == 'cancelled' and not result.complete and result.elapsed_seconds < 1
    assert result.statistics.resident_score_bytes == 0


def test_exception_in_recompute_callback_fails_closed():
    def progress(read_id, stage, fraction):
        if stage == 'recompute': raise RuntimeError('C1 injected recompute failure')
    result = diagnose_checkpoint_mapping(ReferenceSnapshot.create('A'*180), [text_read('A'*140, 'callback')],
        progress=progress, parameters=MappingParameters(min_aligned_bases=140, min_identity=1, near_score_delta=0))
    assert result.status == 'failed' and not result.complete and 'C1 injected' in result.reason
    assert result.placements[0].status == 'failed' and result.statistics.resident_score_bytes == 0


def test_candidate_limit_and_prototype_archive_boundary_remain_closed():
    ref, reads = ReferenceSnapshot.create('A'*180), [text_read('A'*140, 'candidate-limit')]
    result = diagnose_checkpoint_mapping(ref, reads,
        parameters=MappingParameters(min_aligned_bases=140, min_identity=1, near_score_delta=0))
    assert result.status == 'resource_limited' and '可行候选超过 32' in result.reason
    assert not result.complete and result.placements[0].status == 'incomplete'
    assert not hasattr(result, 'to_dict') and not hasattr(result, 'can_continue')


@pytest.mark.parametrize('change', [{'interval': True}, {'cache_blocks': 0}, {'max_score_bytes': -1},
                                   {'max_recurrence_updates': 0}, {'profile': 'unknown'}])
def test_options_strict_version_and_positive_budgets(change):
    with pytest.raises(ConsensusValidationError): CheckpointOptions(**change)
