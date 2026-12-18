"""路线 A / A5 的确定性正确性和成本基准。

本模块固定比较三种机制：

* ``retained_valid_baseline``：编辑后继续把原依赖对象标为 valid 的消融基线；
* ``full_reference``：A1 映射候选后仅运行 A2 全量参考计算；
* ``incremental_checked``：A3 局部影响分析、全量复核和原子状态合并。

第一项是故意去除版本绑定与参考校验的对照，不是对历史发布版本的声明。A3
当前仍调用 A2 复核，因此本基准预期它不会比全量参考更快；该结果用于防止在
尚无优化证据时做性能主张。
"""

from __future__ import annotations

import gc
import tracemalloc
from collections import Counter
from dataclasses import dataclass
from statistics import median
from time import perf_counter_ns
from typing import Iterable

from Bio.Seq import Seq

from sproutgene.core.project_incremental import ReferencePlan, apply_incremental
from sproutgene.core.project_model import (
    DependencyObject,
    DependencyState,
    EditOperation,
    OrderedLocation,
    OrderedRange,
    SequenceProject,
)
from sproutgene.core.project_reference import AnnotationSpec, CdsSpec, PrimerSpec, full_recompute


_SEVERITY = {
    DependencyState.VALID: 0,
    DependencyState.STALE: 1,
    DependencyState.UNSUPPORTED: 2,
    DependencyState.FAILED: 3,
}
_OPERATIONS = (
    "replace_overlap", "replace_disjoint", "copy", "invert", "rotate", "reverse_complement",
)
_PROFILES = ("annotation", "cds", "primer_reverse", "cross_origin", "all_with_enzyme")


@dataclass(frozen=True)
class BenchmarkCase:
    """一个可重建的 A5 案例，不依赖随机输入或外部文件。"""

    case_id: str
    topology: str
    operation_name: str
    profile: str
    repeat: int


@dataclass(frozen=True)
class BenchmarkReport:
    """可直接 JSON 化的聚合结果。"""

    case_count: int
    samples_per_strategy: int
    median_ns: dict[str, int]
    p95_ns: dict[str, int]
    peak_bytes: dict[str, int]
    accepted_cases: int
    expected_rejected_cases: int
    reference_equal_cases: int
    a3_false_valid: int
    retained_valid_baseline_unsafe: int
    fallback_cases: int
    fallback_reasons: dict[str, int]
    status_counts: dict[str, int]

    def as_dict(self) -> dict:
        return {
            "case_count": self.case_count,
            "samples_per_strategy": self.samples_per_strategy,
            "median_ns": self.median_ns,
            "p95_ns": self.p95_ns,
            "peak_bytes": self.peak_bytes,
            "accepted_cases": self.accepted_cases,
            "expected_rejected_cases": self.expected_rejected_cases,
            "reference_equal_cases": self.reference_equal_cases,
            "a3_false_valid": self.a3_false_valid,
            "retained_valid_baseline_unsafe": self.retained_valid_baseline_unsafe,
            "fallback_cases": self.fallback_cases,
            "fallback_reasons": self.fallback_reasons,
            "status_counts": self.status_counts,
        }


def frozen_cases() -> tuple[BenchmarkCase, ...]:
    """返回 240 个固定组合：2 拓扑 × 6 编辑 × 5 对象配置 × 4 重复。"""
    cases = []
    for topology in ("linear", "circular"):
        for operation_name in _OPERATIONS:
            for profile in _PROFILES:
                for repeat in range(4):
                    cases.append(BenchmarkCase(
                        f"{topology}-{operation_name}-{profile}-{repeat}",
                        topology, operation_name, profile, repeat,
                    ))
    return tuple(cases)


def _sequence() -> str:
    """固定 DNA：含一个 CDS、一个 EcoRI 位点和唯一的引物目标。"""
    return "ATGAAATAG" + "CCGTTACGATGC" + "TACGAGTCATGC" + "AAGCTT" + "GAATTC" + "CGATGCTAGTCGATCG" + "TTGACCGATGACCTGA" + "CGTATCGATGCATGCA"


def _location(*parts: tuple[int, int], strand: int | None = 1) -> OrderedLocation:
    return OrderedLocation(tuple(OrderedRange(*part) for part in parts), strand)


def _operation(case: BenchmarkCase) -> EditOperation:
    if case.operation_name == "replace_overlap":
        return EditOperation.replace(3, 6, "CCC", "A5：CDS 内替换")
    if case.operation_name == "replace_disjoint":
        return EditOperation.replace(54, 57, "GGA", "A5：非对象区替换")
    if case.operation_name == "copy":
        return EditOperation.copy(0, 9, 62, "A5：复制 CDS")
    if case.operation_name == "invert":
        return EditOperation.invert(0, 9, "A5：倒位 CDS")
    if case.operation_name == "rotate":
        return EditOperation.rotate(13 + case.repeat, "A5：原点旋转")
    return EditOperation.reverse_complement("A5：全序列反向互补")


def build_case(case: BenchmarkCase) -> tuple[SequenceProject, EditOperation, ReferencePlan]:
    """按冻结案例构造项目、操作和可执行参考计划。"""
    sequence = _sequence()
    project = SequenceProject.create(case.case_id, sequence, case.topology)
    length = len(sequence)
    forward_primer_location = _location((9, 21))
    reverse_primer_location = _location((21, 33), strand=-1)
    cross_location = (
        _location((length - 6, length), (0, 6)) if case.topology == "circular"
        else _location((0, 6), (length - 6, length))
    )
    dependencies: list[DependencyObject] = []
    annotations: list[AnnotationSpec] = []
    cds: list[CdsSpec] = []
    primers: list[PrimerSpec] = []

    def add_annotation(dependency_id: str, location: OrderedLocation):
        expected = "".join(sequence[part.start:part.end] for part in location.parts)
        if location.strand == -1:
            expected = str(Seq(expected).reverse_complement())
        dependencies.append(DependencyObject(
            dependency_id, "annotation", location, project.current.version_id, "a5-v1",
        ))
        annotations.append(AnnotationSpec(dependency_id, location, expected))

    if case.profile in ("annotation", "all_with_enzyme"):
        add_annotation("annotation", _location((0, 9)))
    if case.profile in ("cds", "all_with_enzyme"):
        location = _location((0, 9))
        dependencies.append(DependencyObject(
            "cds", "cds", location, project.current.version_id, "a5-v1",
        ))
        cds.append(CdsSpec("cds", location, expected_translation="MK*"))
    if case.profile in ("primer_reverse", "all_with_enzyme"):
        location = reverse_primer_location if case.profile == "primer_reverse" else forward_primer_location
        target = "".join(sequence[part.start:part.end] for part in location.parts)
        primer = str(Seq(target).reverse_complement()) if location.strand == -1 else target
        dependency_id = "primer"
        dependencies.append(DependencyObject(
            dependency_id, "primer", location, project.current.version_id, "a5-v1",
        ))
        primers.append(PrimerSpec(dependency_id, primer, location.strand or 1, location))
    if case.profile == "cross_origin":
        add_annotation("cross-origin", cross_location)

    project = project.with_dependencies(dependencies)
    return project, _operation(case), ReferencePlan(
        annotations=tuple(annotations), cds=tuple(cds), primers=tuple(primers),
        enzyme_names=("EcoRI",) if case.profile == "all_with_enzyme" else (),
    )


def _percentile_95(samples: Iterable[int]) -> int:
    values = sorted(samples)
    if not values:
        return 0
    return values[(len(values) * 95 + 99) // 100 - 1]


def _reference_from_staged(project: SequenceProject, operation: EditOperation, plan: ReferencePlan):
    staged = project.apply(operation)
    if not staged.accepted:
        raise AssertionError("冻结案例的 A1 暂存版本必须可提交")
    annotations, cds, primers = plan.materialize(staged.dependencies)
    return staged, full_recompute(
        staged.version, annotations=annotations, cds=cds, primers=primers,
        enzyme_names=plan.enzyme_names,
    )


def _is_expected_rejection(case: BenchmarkCase) -> bool:
    """线性 DNA 上的原点旋转按 A1 契约必须拒绝。"""
    return case.topology == "linear" and case.operation_name == "rotate"


def _peak_bytes(strategy: str, cases: Iterable[tuple[SequenceProject, EditOperation, ReferencePlan]]) -> int:
    """测量单次完整语料运行期间的 Python 分配峰值。

    此值只用于同一解释器、同一语料下的策略比较；它不是进程常驻内存，也不能
    用作跨机器容量估算。
    """
    gc.collect()
    tracemalloc.start()
    for project, operation, plan in cases:
        if strategy == "retained_valid_baseline":
            _ = project.current.sequence
        elif strategy == "full_reference":
            _reference_from_staged(project, operation, plan)
        else:
            apply_incremental(project, operation, plan)
    _current, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return peak


def run_benchmark(repetitions: int = 5) -> BenchmarkReport:
    """运行冻结语料，并返回正确性与成本数据。

    ``repetitions`` 仅用于计时，正确性计数每个案例只计一次。默认值足以比较
    当前原型的数量级；微秒级结果受机器与 Python 运行时影响，不作为跨机器的
    绝对性能结论。
    """
    if repetitions < 1:
        raise ValueError("repetitions 必须至少为 1")
    cases = frozen_cases()
    timings = {"retained_valid_baseline": [], "full_reference": [], "incremental_checked": []}
    accepted_cases = expected_rejected_cases = reference_equal_cases = 0
    a3_false_valid = retained_valid_baseline_unsafe = fallback_cases = 0
    fallback_reasons: Counter[str] = Counter()
    status_counts: Counter[str] = Counter()
    accepted_inputs: list[tuple[SequenceProject, EditOperation, ReferencePlan]] = []

    for case in cases:
        project, operation, plan = build_case(case)
        if _is_expected_rejection(case):
            result = apply_incremental(project, operation, plan)
            if result.accepted or result.project is not project:
                raise AssertionError("线性原点旋转必须原子拒绝")
            expected_rejected_cases += 1
            continue
        accepted_inputs.append((project, operation, plan))
        staged, independent_reference = _reference_from_staged(project, operation, plan)
        reference_by_id = {
            item.dependency_id: item.state
            for group in (independent_reference.annotations, independent_reference.cds, independent_reference.primers)
            for item in group
        }
        result = apply_incremental(project, operation, plan)
        if result.accepted:
            accepted_cases += 1
        if result.reference == independent_reference:
            reference_equal_cases += 1
        if result.fallback_used:
            fallback_cases += 1
            fallback_reasons.update(result.fallback_reasons)
        for dependency in result.project.dependencies:
            status_counts[dependency.state.value] += 1
            reference_state = reference_by_id[dependency.dependency_id]
            if dependency.state is DependencyState.VALID and reference_state is not DependencyState.VALID:
                a3_false_valid += 1
            expected_state = max(
                staged.dependencies[[item.dependency_id for item in staged.dependencies].index(dependency.dependency_id)].state,
                reference_state,
                key=lambda state: _SEVERITY[state],
            )
            if expected_state is not DependencyState.VALID:
                retained_valid_baseline_unsafe += 1

        for _ in range(repetitions):
            start = perf_counter_ns()
            # 消融基线只保留父对象的 valid 标签；不做映射、参考或状态更新。
            _ = project.current.sequence
            timings["retained_valid_baseline"].append(perf_counter_ns() - start)

            start = perf_counter_ns()
            _reference_from_staged(project, operation, plan)
            timings["full_reference"].append(perf_counter_ns() - start)

            start = perf_counter_ns()
            apply_incremental(project, operation, plan)
            timings["incremental_checked"].append(perf_counter_ns() - start)

    return BenchmarkReport(
        case_count=len(cases),
        samples_per_strategy=len(timings["full_reference"]),
        median_ns={name: int(median(values)) for name, values in timings.items()},
        p95_ns={name: _percentile_95(values) for name, values in timings.items()},
        peak_bytes={name: _peak_bytes(name, accepted_inputs) for name in timings},
        accepted_cases=accepted_cases,
        expected_rejected_cases=expected_rejected_cases,
        reference_equal_cases=reference_equal_cases,
        a3_false_valid=a3_false_valid,
        retained_valid_baseline_unsafe=retained_valid_baseline_unsafe,
        fallback_cases=fallback_cases,
        fallback_reasons=dict(sorted(fallback_reasons.items())),
        status_counts=dict(sorted(status_counts.items())),
    )
