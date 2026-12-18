"""F3 independent subset oracle, provenance gates, conflict explanations and saving."""
from copy import deepcopy
from dataclasses import replace
from itertools import combinations
import json
import random

import pytest

from sproutgene.core.design_workspace import DesignWorkspace, FishTarget
from sproutgene.core.fish_candidates import FishDesignRules, FishHybridizationConditions, LOW_SALT_MODEL, generate_candidates
from sproutgene.core.fish_selection import (SelectionRules, longest_complement_nt, longest_hairpin_stem_nt,
                                           select_probe_set, selection_workspace_run)
from sproutgene.core.fish_specificity import ProbeQuery, ScreeningHit, ScreeningReport
from sproutgene.core.sgene_format import export_sgene, import_sgene_document
from sproutgene.core.tasks import CancellationToken, TaskCancelled


def fixture(starts=(0, 18, 25, 43, 66, 90, 116, 150), sequence=None):
    rng = random.Random(926)
    sequence = sequence or ''.join(rng.choice('ACGU') for _ in range(max(starts) + 30))
    target = FishTarget.from_input(sequence, name='F3 fixture', source_kind='pasted_rna',
                                   representation='rna_u', transcript_id='target.1', accession_version='target.1')
    f1 = generate_candidates(target, FishDesignRules(gc_min_percent=0, gc_max_percent=100, max_homopolymer_nt=30))
    f1 = replace(f1, windows=tuple(w for w in f1.windows if w.start0 in starts))
    from dataclasses import asdict
    queries = [ProbeQuery(w.candidate_id, w.target_window_rna, w.start0, 'target.1') for w in f1.windows]
    hits = tuple(ScreeningHit(w.candidate_id, 'target.1', 'gene', w.start0, w.end0, '+', 'full_exact',
                              20, 0, 20, True, True, 'expected_target', True) for w in f1.windows)
    f2 = ScreeningReport('screened', None, 'fixture', 'a' * 64, 'BLAST+fixture', 'offtarget_rules_v0',
                         {'all_required_complete': True}, {w.candidate_id: 'no_rule_hit' for w in f1.windows},
                         hits, {}, (), True, False,
                         {'schema_version': 'fish_f2_inputs_v1', 'queries': [asdict(q) for q in queries],
                          'allowed_target_ids': ['target.1']})
    return target, f1, f2


def rules(**kw):
    return SelectionRules(**{'target_count': 4, 'minimum_count': 2, 'pair_reject_at_nt': None,
                             'self_reject_at_nt': None, 'hairpin_reject_at_nt': None, **kw})


def test_exact_selection_against_independent_all_subset_oracle():
    for seed in range(8):
        rng = random.Random(seed)
        starts = sorted(rng.sample(range(150), 10))
        _, f1, f2 = fixture(starts)
        result = select_probe_set(f1, [f2], rules())
        candidates = f1.windows
        best_key, best_ids = None, None
        for size in range(5):
            for chosen in combinations(candidates, size):
                if any(a.end0 + 2 > b.start0 for a, b in zip(chosen, chosen[1:])):
                    continue
                if len({w.probe_5to3_dna for w in chosen}) != len(chosen):
                    continue
                bins = set()
                for w in chosen:
                    for base in range(w.start0, w.end0):
                        # Use continuous interval intersection, independently of the core inequalities.
                        for bin_index in range(8):
                            left, right = bin_index * f1.target_length_nt / 8, (bin_index + 1) * f1.target_length_nt / 8
                            if max(base, left) < min(base + 1, right):
                                bins.add(bin_index)
                span = chosen[-1].end0 - chosen[0].start0 if chosen else 0
                structure = sum(longest_complement_nt(w.probe_5to3_dna, w.probe_5to3_dna) +
                                longest_hairpin_stem_nt(w.probe_5to3_dna) for w in chosen)
                key = (size, 0, 0, len(bins), span, size * 20, 0,
                       -sum(abs(w.gc_percent - 50) for w in chosen), -structure)
                ids = tuple(sorted(w.candidate_id for w in chosen))
                if best_key is None or key > best_key or key == best_key and ids < best_ids:
                    best_key, best_ids = key, ids
        assert tuple(sorted(result.selected_ids)) == best_ids
        assert tuple(result.metrics['objective_value']) == best_key
        assert result.metrics['optimality_proven']


def test_pair_and_hairpin_metrics_against_literal_substring_oracle():
    rng = random.Random(92)
    complement = str.maketrans('ACGT', 'TGCA')
    for _ in range(30):
        a, b = (''.join(rng.choice('ACGT') for _ in range(20)) for _ in range(2))
        expected = max([0] + [size for size in range(1, 21) for start in range(21 - size)
                              if a[start:start + size].translate(complement)[::-1] in b])
        assert longest_complement_nt(a, b) == expected
        hairpin = max([0] + [size for size in range(1, 9) for i in range(20) for j in range(i + size + 3, 21 - size)
                             if len(a[i:i + size]) == size and
                             a[i:i + size] == a[j:j + size].translate(complement)[::-1]])
        assert longest_hairpin_stem_nt(a) == hairpin
    assert longest_complement_nt('AAAACCCC', 'GGGGTTTT') == 8
    assert longest_hairpin_stem_nt('GCGCAAAGCGC') == 4


def test_spacing_boundary_and_locked_conflicts_are_never_silently_dropped():
    _, f1, f2 = fixture((0, 21, 22, 60))
    ids = [w.candidate_id for w in f1.windows]
    fail = select_probe_set(f1, [f2], rules(locked_ids=(ids[0], ids[1])))
    assert fail.selection_status == 'locked_conflict' and not fail.selected_ids
    assert any('overlap_or_spacing' in row['reasons'] for row in fail.conflicts)
    ok = select_probe_set(f1, [f2], rules(locked_ids=(ids[0], ids[2])))
    assert {ids[0], ids[2]} <= set(ok.selected_ids)
    exclude = select_probe_set(f1, [f2], rules(locked_ids=(ids[0],), excluded_ids=(ids[0],)))
    assert exclude.selection_status == 'locked_conflict'
    overflow = select_probe_set(f1, [f2], rules(target_count=1, minimum_count=0, locked_ids=(ids[0], ids[-1])))
    assert any('locked_count_exceeds_target' in c['reasons'] for c in overflow.conflicts)
    with pytest.raises(ValueError, match='未知'):
        select_probe_set(f1, [f2], rules(locked_ids=('missing',)))


def test_duplicate_order_sequences_and_pair_complement_rejected():
    seq = 'AUGCCAUUGAAGCUACGUAA'
    _, f1, f2 = fixture((0, 24), seq + 'AAAA' + seq)
    result = select_probe_set(f1, [f2], rules())
    assert len(result.selected_ids) == 1
    assert 'duplicate_probe_sequence' in next(d for d in result.decisions if not d['selected'])['conflicts_with_selected'][0]['reasons']
    rc = seq.replace('U', 'T').translate(str.maketrans('ACGT', 'TGCA'))[::-1].replace('T', 'U')
    _, f1, f2 = fixture((0, 24), seq + 'AAAA' + rc)
    result = select_probe_set(f1, [f2], rules(pair_reject_at_nt=8))
    assert len(result.selected_ids) == 1
    ids = tuple(w.candidate_id for w in f1.windows)
    assert select_probe_set(f1, [f2], rules(pair_reject_at_nt=8, locked_ids=ids)).selection_status == 'locked_conflict'


def test_shared_offtargets_are_counted_only_for_selected_distinct_probes_on_positive_strand():
    _, f1, f2 = fixture((0, 24, 48))
    ids = [w.candidate_id for w in f1.windows]
    extra = tuple(ScreeningHit(cid, 'off.1', 'off', 0, 20, '+', 'near_20nt', 20, 2, 10,
                               False, False, 'non_target_transcript') for cid in ids)
    # Multiple binding locations must count a probe once, not inflate probe count.
    f2 = replace(f2, hits=f2.hits + extra + (replace(extra[0], start0=30, end0=50),),
                 candidate_status={cid: 'needs_review' for cid in ids})
    out = select_probe_set(f1, [f2], rules())
    assert out.shared_offtargets == {'off.1': sorted(ids)}
    assert out.metrics['shared_offtarget_excess'] == 2
    capped = select_probe_set(f1, [f2], rules(max_shared_offtarget_probes=1))
    assert len(capped.selected_ids) == 1
    assert not capped.shared_offtargets
    conflict = select_probe_set(f1, [f2], rules(max_shared_offtarget_probes=1, locked_ids=tuple(ids[:2])))
    assert conflict.selection_status == 'locked_conflict'
    reverse = replace(f2, hits=tuple(replace(h, strand='-') if h.transcript_id == 'off.1' else h for h in f2.hits))
    assert not select_probe_set(f1, [reverse], rules()).shared_offtargets


@pytest.mark.parametrize('change,reason', [
    ({'complete': False}, 'screening_incomplete'), ({'truncated': True}, 'screening_incomplete'),
    ({'status': 'cancelled'}, 'screening_incomplete'), ({'input_context': {}}, 'screening_provenance_missing'),
    ({'hits': ()}, 'expected_site_evidence_missing'),
])
def test_incomplete_legacy_cancelled_and_missing_target_cannot_enter_set(change, reason):
    _, f1, f2 = fixture()
    result = select_probe_set(f1, [replace(f2, **change)], rules())
    assert not result.selected_ids and result.status == 'incomplete'
    assert all(reason in row['reasons'] for row in result.decisions)


def test_wrong_query_mixed_background_and_hard_reject_gates():
    _, f1, f2 = fixture((0, 24))
    wrong = deepcopy(f2.input_context)
    wrong['queries'][0]['target_window_rna'] = 'A' * 20
    out = select_probe_set(f1, [replace(f2, input_context=wrong)], rules())
    cid = wrong['queries'][0]['candidate_id']
    assert cid not in out.selected_ids
    assert 'screening_query_mismatch' in next(row for row in out.decisions if row['candidate_id'] == cid)['reasons']
    with pytest.raises(ValueError, match='混用'):
        select_probe_set(f1, [f2, replace(f2, background_sha256='b' * 64)], rules())
    wrong_allowed = deepcopy(f2.input_context)
    wrong_allowed['allowed_target_ids'].append('other.1')
    with pytest.raises(ValueError, match='混用'):
        select_probe_set(f1, [f2, replace(f2, input_context=wrong_allowed)], rules())
    extra = ScreeningHit(cid, 'off.1', None, 0, 20, '+', 'full_exact', 20, 0, 20,
                         False, False, 'non_target_transcript')
    # Recompute hard rejection even if a malformed status claims no_rule_hit.
    out = select_probe_set(f1, [replace(f2, hits=f2.hits + (extra,))], rules())
    assert cid not in out.selected_ids
    assert any('specificity_hard_reject' in row['reasons'] for row in out.decisions)


def test_shortfall_tm_modes_and_low_salt_gate():
    target, f1, f2 = fixture((0, 24))
    result = select_probe_set(f1, [f2], rules())
    assert result.metrics['shortfall'] == 2
    assert result.status == 'incomplete'
    assert result.thermodynamics['status'] == 'not_used_for_selection'
    ref = select_probe_set(f1, [f2], rules(tm_mode='reference_only'))
    assert ref.status == 'incomplete' and ref.thermodynamics['experimental_validation'] == 'not_validated'
    low = generate_candidates(target, conditions=FishHybridizationConditions(model_id=LOW_SALT_MODEL,
                              sodium_mM=100, phosphate_mM=10, edta_mM=1, ph=7))
    # Query identities differ when the F1 filter rules differ; no F2 reuse is attempted.
    blocked = select_probe_set(low, [], rules())
    assert not blocked.selected_ids
    assert all('model_validation_failed' in row['reasons'] for row in blocked.decisions)
    short = FishTarget.from_input('AUGC', name='short', source_kind='pasted_rna', representation='rna_u')
    empty = select_probe_set(generate_candidates(short), [], rules())
    assert not empty.selected_ids and empty.metrics['shortfall'] == 4


def test_determinism_heuristic_hard_constraints_and_rule_identity():
    _, f1, f2 = fixture(tuple(range(0, 300, 7)))
    r = rules(exact_limit=0)
    out = select_probe_set(f1, [f2], r)
    assert out.algorithm == 'deterministic_two_order_greedy_v1' and not out.metrics['optimality_proven']
    reverse = replace(f1, windows=tuple(reversed(f1.windows)))
    assert out.to_dict() == select_probe_set(reverse, [f2], r).to_dict()
    positions = {w.candidate_id: w for w in f1.windows}
    assert all(positions[a].end0 + 2 <= positions[b].start0 for a, b in zip(out.selected_ids, out.selected_ids[1:]))
    assert select_probe_set(f1, [f2], replace(r, min_gap_nt=3)).result_id != out.result_id
    token = CancellationToken()
    token.cancel()
    with pytest.raises(TaskCancelled):
        select_probe_set(f1, [f2], r, cancellation_token=token)


def test_small_heuristic_compared_with_exact_without_claiming_global_optimum():
    _, f1, f2 = fixture()
    exact = select_probe_set(f1, [f2], rules())
    heuristic = select_probe_set(f1, [f2], rules(exact_limit=0))
    assert tuple(heuristic.metrics['objective_value']) <= tuple(exact.metrics['objective_value'])
    assert len(heuristic.selected_ids) == len(exact.selected_ids)


def test_sgene_roundtrip_contains_full_explanation_and_rejects_changed_inputs(tmp_path):
    target, f1, f2 = fixture()
    result = select_probe_set(f1, [f2], rules())
    run = selection_workspace_run(target, f1, [f2], result)
    workspace = DesignWorkspace(fish_targets=(target,), probe_runs=(run,))
    path = tmp_path / 'f3.sgene'
    export_sgene(None, path, design_workspace=workspace)
    loaded = import_sgene_document(path)[2]
    assert loaded == workspace
    saved = json.loads(loaded.probe_runs[0].background_manifest_json)['f3_selection']
    assert saved['result_id'] == result.result_id
    assert saved['decisions'] == list(result.decisions)
    assert loaded.probe_runs[0].status == 'incomplete'
    assert loaded.probe_runs[0].experimental_status == 'not_tested'
    assert selection_workspace_run(target, f1, [f2], result).run_id != run.run_id
    with pytest.raises(ValueError, match='F2 输入已改变'):
        selection_workspace_run(target, f1, [replace(f2, background_id='changed')], result)
    with pytest.raises(ValueError, match='F1 输入已改变'):
        selection_workspace_run(target, replace(f1, report_id='changed'), [f2], result)


def test_self_structure_rejection_and_lock_reports_exact_reason():
    seq = 'GCGCGCGCAAAGCGCGCGCUA'
    _, f1, f2 = fixture((0,), seq)
    cid = f1.windows[0].candidate_id
    result = select_probe_set(f1, [f2], rules(self_reject_at_nt=8, hairpin_reject_at_nt=6, locked_ids=(cid,)))
    assert result.selection_status == 'locked_conflict'
    assert {'self_complement_threshold', 'hairpin_stem_threshold'} <= set(result.decisions[0]['reasons'])


def test_changed_allowed_membership_and_forged_thermo_eligibility_are_blocked():
    _, f1, f2 = fixture((0,))
    altered_hit = replace(f2.hits[0], transcript_id='other.1', expected_target_site=False)
    result = select_probe_set(f1, [replace(f2, hits=f2.hits + (altered_hit,))], rules())
    assert not result.selected_ids
    assert 'screening_allowed_set_mismatch' in result.decisions[0]['reasons']
    window = replace(f1.windows[0], thermo=replace(f1.windows[0].thermo, tm_celsius=None, status='model_validation_failed'))
    out = select_probe_set(replace(f1, windows=(window,)), [f2], rules())
    assert not out.selected_ids and 'thermo_calculation_unavailable' in out.decisions[0]['reasons']


def test_cli_replays_frozen_synthetic_fixture(tmp_path):
    from pathlib import Path
    from scripts.run_fish_f3 import main
    root = Path(__file__).resolve().parents[1] / 'docs/fish_design/fixtures'
    out = tmp_path / 'result.json'
    assert main([str(root / 'f3_synthetic_f1.json'), '--f2', str(root / 'f3_synthetic_f2.json'),
                 '--target-count', '4', '--minimum-count', '2', '--pair-reject-at-nt', 'off',
                 '--self-reject-at-nt', 'off', '--hairpin-reject-at-nt', 'off', '--output', str(out)]) == 0
    assert json.loads(out.read_text()) == json.loads((root / 'f3_synthetic_result.json').read_text())


def test_source_identity_invalidates_but_display_name_does_not():
    target, f1, f2 = fixture()
    selected = select_probe_set(f1, [f2], rules())
    renamed = replace(f1, target_identity={**f1.target_identity, 'name': 'new display name'})
    assert select_probe_set(renamed, [f2], rules()).result_id == selected.result_id
    selection_workspace_run(replace(target, name='renamed'), renamed, [f2], selected)
    with pytest.raises(ValueError, match='来源身份'):
        selection_workspace_run(replace(target, transcript_id='target.2'), f1, [f2], selected)


def test_exact_cardinality_with_pair_and_shared_conflicts_against_brute_force():
    _, f1, f2 = fixture((0, 24, 48, 72, 96, 120, 144, 168))
    ids = [w.candidate_id for w in f1.windows]
    off_ids = {ids[i] for i in (0, 3, 5)}
    off_hits = tuple(ScreeningHit(cid, 'off.1', 'off', 1, 21, '+', 'near_20nt', 20, 2, 10,
                                  False, False, 'non_target_transcript') for cid in sorted(off_ids))
    f2 = replace(f2, hits=f2.hits + off_hits,
                 candidate_status={cid: 'needs_review' if cid in off_ids else 'no_rule_hit' for cid in ids})
    result = select_probe_set(f1, [f2], rules(target_count=8, pair_reject_at_nt=6,
                             max_shared_offtarget_probes=1, locked_ids=(ids[0],)))
    valid = []
    comp = str.maketrans('ACGT', 'TGCA')
    for size in range(1, 9):
        for subset in combinations(f1.windows, size):
            cids = {w.candidate_id for w in subset}
            if ids[0] not in cids or len(cids & off_ids) > 1:
                continue
            if any(any(a.probe_5to3_dna[i:i+6].translate(comp)[::-1] in b.probe_5to3_dna
                       for i in range(15)) for a, b in combinations(subset, 2)):
                continue
            valid.append(cids)
    assert len(result.selected_ids) == max(map(len, valid))
    assert set(result.selected_ids) in valid


def test_active_cancellation_interrupts_before_a_result_is_returned():
    _, f1, f2 = fixture(tuple(range(0, 300)))
    class CountingToken(CancellationToken):
        checks = 0
        def raise_if_cancelled(self):
            self.checks += 1
            if self.checks == 50:
                self.cancel()
            super().raise_if_cancelled()
    with pytest.raises(TaskCancelled):
        select_probe_set(f1, [f2], rules(exact_limit=0), cancellation_token=CountingToken())


def test_reference_tm_balancing_changes_a_tied_selection_without_clearing_gate():
    _, f1, f2 = fixture((0, 1, 2))
    settings = rules(target_count=1, minimum_count=1, coverage_bins=1)
    baseline = select_probe_set(f1, [f2], settings)
    other = [w.candidate_id for w in f1.windows if w.candidate_id not in baseline.selected_ids]
    # Synthetic ranking inputs, not experimentally measured temperatures.
    values = {baseline.selected_ids[0]: 90.0, other[0]: 60.0, other[1]: 61.0}
    f1 = replace(f1, windows=tuple(replace(w, thermo=replace(w.thermo, tm_celsius=values[w.candidate_id]))
                                  for w in f1.windows))
    assert select_probe_set(f1, [f2], settings).selected_ids == baseline.selected_ids
    balanced = select_probe_set(f1, [f2], replace(settings, tm_mode='reference_only'))
    assert balanced.selected_ids == (other[1],)
    assert balanced.thermodynamics['reference_center_celsius'] == 61.0
    assert balanced.status == 'incomplete'
