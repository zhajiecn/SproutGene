"""A5 冻结基准的覆盖、可复跑性与安全性测试。"""

from sproutgene.core.project_benchmark import build_case, frozen_cases, run_benchmark


def test_frozen_a5_corpus_has_240_unique_topology_operation_profile_cases():
    cases = frozen_cases()

    assert len(cases) == 240
    assert len({case.case_id for case in cases}) == 240
    assert {case.topology for case in cases} == {"linear", "circular"}
    assert {case.operation_name for case in cases} == {
        "replace_overlap", "replace_disjoint", "copy", "invert", "rotate", "reverse_complement",
    }
    assert {case.profile for case in cases} == {
        "annotation", "cds", "primer_reverse", "cross_origin", "all_with_enzyme",
    }
    for case in cases:
        project, _operation, plan = build_case(case)
        assert project.dependencies
        assert plan.validate_for(project.dependencies) == ()


def test_a5_checked_incremental_matches_independent_reference_and_never_false_valid():
    report = run_benchmark(repetitions=1)

    assert report.accepted_cases + report.expected_rejected_cases == report.case_count
    assert report.expected_rejected_cases == 20
    assert report.reference_equal_cases == report.accepted_cases
    assert report.a3_false_valid == 0
    assert report.retained_valid_baseline_unsafe > 0
    assert report.fallback_cases > 0
    assert all(value > 0 for value in report.peak_bytes.values())
