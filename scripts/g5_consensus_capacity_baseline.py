"""Shared helpers for the synthetic capacity regression tests."""
from itertools import groupby
import json
from pathlib import Path
import sys
import time
from uuid import NAMESPACE_URL, uuid5

from Bio.Seq import Seq
from sproutgene.core.sanger_consensus_models import (
    MappingLimits, MappingParameters, ReferenceSnapshot, ReadSnapshot,
    SourceSnapshot, TraceSnapshot, TrimSelection, digest,
)
from sproutgene.core.sanger_reference_mapping import map_reads
from sproutgene.core.sanger_consensus import build_consensus
from sproutgene.core.tasks import CancellationToken

FIX = Path(__file__).resolve().parents[1] / 'tests/fixtures/g5_consensus_capacity'


def peak_bytes():
    if sys.platform != "win32":
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)

    import ctypes
    from ctypes import wintypes

    class ProcessMemoryCounters(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                    ("PeakWorkingSetSize", ctypes.c_size_t), ("remaining", ctypes.c_size_t * 7)]

    api = ctypes.WinDLL("kernel32", use_last_error=True)
    api.GetCurrentProcess.restype = wintypes.HANDLE
    query = api.K32GetProcessMemoryInfo
    query.argtypes = [wintypes.HANDLE, ctypes.POINTER(ProcessMemoryCounters), wintypes.DWORD]
    query.restype = wintypes.BOOL
    counters = ProcessMemoryCounters()
    counters.cb = ctypes.sizeof(counters)
    if not query(api.GetCurrentProcess(), ctypes.byref(counters), counters.cb):
        raise ctypes.WinError(ctypes.get_last_error())
    return counters.PeakWorkingSetSize


def stable_id(name):
    return str(uuid5(NAMESPACE_URL, 'sproutgene-capacity-fixture-v1:' + name))


def text_read(seq, name):
    source = SourceSnapshot(stable_id(name + ':source'), 'text', digest(seq))
    return ReadSnapshot(stable_id(name + ':read'), 1, name, source, seq,
                        digest(seq), None, 'missing', TrimSelection(0, len(seq)), TraceSnapshot())


def cigar(ops):
    return ''.join(str(sum(1 for _ in group)) + op for op, group in groupby(ops))


def exact_expectation(reference, query, circular):
    """Exact max-score oracle only for min-pairs=len(query), identity=1, delta=0."""
    L, n = len(reference), len(query)
    return sorted([[start, n, strand, str(n) + '=', 2 * n]
                   for start in range(L if circular else L - n + 1)
                   for strand, oriented in ((1, query), (-1, str(Seq(query).reverse_complement())))
                   if n <= L and ''.join(reference[(start + i) % L] for i in range(n)) == oriented])


def estimates(n, L, topology, parameters):
    """Independent arithmetic from the frozen storage/shape specification."""
    expanded = L * (2 if topology == 'circular' else 1)
    scores = [parameters[k] for k in ('match', 'mismatch', 'gap_open', 'gap_extend', 'ambiguous')]
    item = 4 if all(float(s).is_integer() for s in scores) and (n + expanded) * max(map(abs, scores)) < 2**23 else 8
    cells = (n + 1) * (expanded + 1)
    # Proposed checkpoint profile is ONLY an estimate, not executed or accepted.
    k = 32
    checkpoint_rows = n // k + 1 + (n % k != 0)
    block_rows = min(n + 1, k + 1)
    return dict(expanded_reference_nt=expanded, item_bytes=item,
                cells_per_direction=cells, cells_both_directions=2*cells,
                current_both_direction_score_bytes=6*cells*item,
                proposed_checkpoint_score_bytes=3*(expanded+1)*item*(checkpoint_rows+block_rows+2),
                proposed_checkpoint_interval=k,
                estimate_scope='score arrays only; no heap, traces, evidence, scratch, interpreter or repeated-work allowance')


def load_cases():
    return json.loads((FIX/'cases.json').read_text(encoding="utf-8"))['cases']


def request(case):
    if case['kind']=='text':
        ref=ReferenceSnapshot.create(case['reference'],topology=case['topology'],project_id=case['id'],version_id=case['id']+':0')
        reads=(text_read(case['query'],case['id']),)
    else:
        raise ValueError("Only text fixtures include input data")
    return ref,reads,MappingParameters.from_dict(case['parameters']),MappingLimits.from_dict(case['limits'])


def measure(case):
    ref,reads,parameters,limits=request(case)
    token=CancellationToken(); cancelled_at=None
    if case['control']=='pre_cancel': token.cancel();cancelled_at=time.monotonic()
    def progress(read_id,stage,fraction):
        nonlocal cancelled_at
        if case['control']==stage+'_cancel':
            cancelled_at=time.monotonic();token.cancel()
        elif case['control']=='progress_failure':
            raise RuntimeError('capacity baseline injected failure')
    before=peak_bytes()
    started=time.monotonic()
    run=map_reads(ref,reads,parameters=parameters,limits=limits,cancellation=token,progress=progress)
    ended=time.monotonic();peak=peak_bytes()
    actual=sorted([[c.reference_start_lifted0,c.reference_span,c.strand,c.cigar,c.score]
                   for placement in run.placements for c in placement.candidates])
    assert run.status==case['expected_status'] and run.complete==case['expected_complete'],(case['id'],run.status,run.reason)
    assert case['expected_reason_contains'] in run.reason,(case['id'],run.reason)
    if case['expected_signatures'] is not None: assert actual==case['expected_signatures'],case['id']
    consensus=build_consensus(run)
    if not run.complete:
        assert not consensus.can_save and all(p.status!='no_hit' for p in run.placements)
    if actual and len(actual)>1: assert not consensus.can_save
    result=dict(id=case['id'],passed=True,status=run.status,complete=run.complete,reason=run.reason,
        elapsed_mapping_seconds=ended-started,lifetime_peak_rss_bytes=peak,
        lifetime_peak_rss_before_mapping_bytes=before,evaluated_cells=run.evaluated_cells,
        cancellation_response_seconds=None if cancelled_at is None else ended-cancelled_at,
        candidate_count=len(actual),candidate_signatures=actual,
        candidate_groups_by_interval_strand=len({tuple(c[:3]) for c in actual}),
        can_save=consensus.can_save,display_message=run.display_message,
        parameters=parameters.to_dict(),limits=limits.to_dict(),
        budget_estimate=estimates(reads[0].trim.end0-reads[0].trim.start0,len(ref.sequence),ref.topology,parameters.to_dict()))
    return result
