"""Frozen CURRENT-profile behavior and independent capacity fixture checks.

This does not test an implemented checkpoint engine or a candidate-set schema 2.
Only synthetic cases are executed. Public long-read expectations are metadata.
"""
import hashlib
import json

import pytest

from scripts.g5_consensus_capacity_baseline import (
    FIX, estimates, exact_expectation, load_cases, measure,
)

CASES = load_cases()
TEXT_CASES = [case for case in CASES if case['kind'] == 'text']


@pytest.mark.parametrize('case', TEXT_CASES, ids=lambda case: case['id'])
def test_current_profile_matches_frozen_independent_expectation(case):
    result = measure(case)
    assert result['passed']
    if not result['complete']:
        assert not result['can_save']
        assert result['display_message'].count('结果不完整：') == 1
    if case['expected_reason_contains'] == '预计矩阵':
        assert result['evaluated_cells'] == 0


def test_frozen_case_digest_and_scope():
    manifest = json.loads((FIX / 'freeze_manifest.json').read_text())
    relative = 'tests/fixtures/g5_consensus_capacity/cases.json'
    assert hashlib.sha256((FIX / 'cases.json').read_bytes()).hexdigest() == manifest['hashes'][relative]
    assert manifest['case_count'] == len(CASES) == 25 and manifest['scientific_truth'] is False
    assert manifest['default_limits']['max_candidates'] == 32
    assert len(TEXT_CASES) == 23
    assert {c['kind'] for c in CASES} == {'text', 'frozen_public'}
    assert not any('file' in c or 'reference_file' in c for c in CASES)


def test_gap_group_must_not_become_one_interpretation():
    case = next(c for c in CASES if c['id'] == 'same_interval_gap_explanations')
    expected = case['expected_signatures']
    assert len(expected) == 3
    assert len({tuple(c[:3]) for c in expected}) == 1
    assert len({c[3] for c in expected}) == 3
    result = measure(case)
    assert result['complete'] and result['candidate_count'] == 3 and not result['can_save']


def test_public_optimal_truth_is_alignment_only_and_not_default_near_best():
    case = next(c for c in CASES if c['id'] == 'public_all_optimal_explicit')
    assert len(case['expected_signatures']) == 240
    assert len({tuple(c[:3]) for c in case['expected_signatures']}) == 1
    assert case['parameters']['near_score_delta'] == 0
    assert case['limits']['max_candidates'] == 512
    default = next(c for c in CASES if c['id'] == 'public_full_default')
    assert default['parameters']['near_score_delta'] == 4
    assert default['limits']['max_candidates'] == 32
    assert default['expected_complete'] is False


@pytest.mark.parametrize('topology,expanded,cells', [('linear',14873,17432328),('circular',29746,34863484)])
def test_array_memory_and_work_are_distinct(topology, expanded, cells):
    parameters = CASES[0]['parameters']
    value = estimates(1171,14873,topology,parameters)
    assert value['expanded_reference_nt'] == expanded
    assert value['cells_per_direction'] == cells
    assert value['current_both_direction_score_bytes'] == 24*cells
    assert value['cells_both_directions'] == 2*cells
    assert 'score arrays only' in value['estimate_scope']
    assert value['proposed_checkpoint_score_bytes'] < value['current_both_direction_score_bytes']


def test_fractional_scores_keep_binary64_budget_estimate():
    parameters = next(c for c in CASES if c['id']=='near_best_fractional')['parameters']
    value = estimates(4,5,'linear',parameters)
    assert value['item_bytes'] == 8 and value['current_both_direction_score_bytes'] == 1440


def test_circular_exact_oracle_does_not_count_copy_of_second_lap():
    case = next(c for c in CASES if c['id']=='circular_cross_origin_forward')
    hits = exact_expectation(case['reference'],case['query'],True)
    assert hits == [[172,80,1,'80=',160]]
    assert hits == case['expected_signatures']
