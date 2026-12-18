"""Long tied paths must establish a score floor without losing explanations."""
from dataclasses import replace

import pytest

from sproutgene.core.sanger_consensus_models import (
    MappingLimits, MappingParameters, ReferenceSnapshot, incomplete_message,
)
from sproutgene.core.sanger_consensus import build_consensus
from sproutgene.core.sanger_reference_mapping import map_reads
from sproutgene.core.sanger_read_import import ImportInput, import_reads
from sproutgene.core.sanger_consensus_workspace import ConsensusWorkspace
from sproutgene.core.tasks import CancellationToken
from sproutgene.ui.sanger_consensus_dialog import ConsensusWorker


def request():
    # Forty-one real, equal-scoring placements. FIFO traceback used to hit the
    # frontier limit before any full placement, obscuring candidate overflow.
    ref = ReferenceSnapshot.create('A'*180)
    read = import_reads([ImportInput('text', text='A'*140)]).reads[0]
    return ref, read, MappingParameters(min_aligned_bases=140, min_identity=1, near_score_delta=0)


def test_long_repeat_reports_proven_candidate_overflow_not_frontier_explosion():
    ref, read, parameters = request()
    run = map_reads(ref, [read], parameters=parameters, limits=MappingLimits(max_frontier_nodes=2000))
    assert run.status == 'resource_limited' and not run.complete
    assert '可行候选超过 32' in run.reason
    assert not run.can_continue and not build_consensus(run).can_save


def test_long_repeat_complete_set_matches_independent_exact_coordinates():
    ref, read, parameters = request()
    run = map_reads(ref, [read], parameters=parameters,
                    limits=MappingLimits(max_candidates=64, max_frontier_nodes=2000))
    assert run.complete and run.placements[0].status == 'ambiguous', run.reason
    actual = {(c.reference_start_lifted0, c.reference_span, c.strand, c.cigar, c.score)
              for c in run.placements[0].candidates}
    assert actual == {(i, 140, 1, '140=', 280) for i in range(41)}
    assert not build_consensus(run).can_save  # Complete ambiguous != selected.


def test_cancel_during_long_traceback_remains_incomplete():
    ref, read, parameters = request()
    token = CancellationToken()
    def progress(read_id, stage, fraction):
        if stage == 'traceback':
            token.cancel()
    run = map_reads(ref, [read], parameters=parameters, cancellation=token, progress=progress)
    assert run.status == 'cancelled' and not run.complete
    assert not build_consensus(run).can_save


@pytest.mark.parametrize('reason', ['定位已取消', '结果不完整：定位已取消',
                                   '结果不完整：结果不完整：定位已取消'])
def test_nested_incomplete_prefix_is_idempotent(reason):
    assert incomplete_message(reason) == '结果不完整：定位已取消'


def test_mapping_consensus_and_worker_cancel_prefix_once():
    ref, read, parameters = request()
    token = CancellationToken(); token.cancel()
    mapping = map_reads(ref, [read], parameters=parameters, cancellation=token)
    run = build_consensus(mapping)
    assert run.display_message == '结果不完整：定位已取消'
    ws = ConsensusWorkspace(reads=(read,), mapping_parameters=parameters)
    worker = ConsensusWorker(ws, ref, mapping.context, 'calculate')
    worker.token.cancel(); worker.run()
    assert worker.output is None and worker.error.count('结果不完整：') == 1
    assert '取消' in worker.error
