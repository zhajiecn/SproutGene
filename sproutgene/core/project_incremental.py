"""路线 A / A3：依赖范围索引、暂存增量更新与全量参考校验。

这是正确性优先的原型：先用 A1 来源映射构造局部候选，再用 A2 的
``full_recompute`` 复核。局部性无法证明、全局变换、限制酶扫描或结果不一致
时，事务会记录全量回退原因；任何配置错误都会拒绝提交并保留原项目。
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Iterable

from sproutgene.core.project_model import (
    DependencyObject,
    DependencyState,
    EditOperation,
    OrderedRange,
    SequenceProject,
    UpdateResult,
)
from sproutgene.core.project_reference import (
    AnnotationSpec,
    CdsSpec,
    FullReferenceResult,
    PrimerSpec,
    full_recompute,
)


_STATE_SEVERITY = {
    DependencyState.VALID: 0,
    DependencyState.STALE: 1,
    DependencyState.UNSUPPORTED: 2,
    DependencyState.FAILED: 3,
}


@dataclass(frozen=True)
class ImpactAnalysis:
    dependency_ids: tuple[str, ...]
    requires_full_recompute: bool
    reasons: tuple[str, ...] = ()


@dataclass(frozen=True)
class IncrementalUpdateResult:
    accepted: bool
    project: SequenceProject
    staged: UpdateResult | None
    impact: ImpactAnalysis
    reference: FullReferenceResult | None = None
    fallback_used: bool = False
    fallback_reasons: tuple[str, ...] = ()
    mismatches: tuple[str, ...] = ()
    errors: tuple[str, ...] = ()


class DependencyRangeIndex:
    """按每个实际 part 建立的依赖索引，绝不使用复合位置的包络范围。"""

    def __init__(self, dependencies: Iterable[DependencyObject]):
        self._dependencies = {dependency.dependency_id: dependency for dependency in dependencies}
        self._entries = tuple(
            (dependency.dependency_id, part)
            for dependency in self._dependencies.values()
            if dependency.location is not None
            for part in dependency.location.parts
        )

    @property
    def dependency_ids(self) -> tuple[str, ...]:
        return tuple(self._dependencies)

    def query(self, interval: OrderedRange) -> tuple[str, ...]:
        matches = {
            dependency_id for dependency_id, part in self._entries
            if part.start < interval.end and part.end > interval.start
        }
        return tuple(sorted(matches))

    def analyze(self, operation: EditOperation, *, has_enzyme_rules: bool = False) -> ImpactAnalysis:
        all_ids = self.dependency_ids
        reasons: list[str] = []
        if operation.kind in ("rotate", "reverse_complement"):
            reasons.append("全分子方向或原点变换，局部性无法证明")
            return ImpactAnalysis(all_ids, True, tuple(reasons))
        if operation.kind == "copy":
            impacted = self.query(OrderedRange(operation.start, operation.end))
            reasons.append("复制产生一对多来源映射，必须全量复核")
            return ImpactAnalysis(impacted, True, tuple(reasons))
        if operation.kind in ("replace", "invert"):
            impacted = self.query(OrderedRange(operation.start, operation.end))
            if operation.kind == "invert":
                reasons.append("倒位改变方向，必须全量复核")
                return ImpactAnalysis(impacted, True, tuple(reasons))
            if has_enzyme_rules:
                reasons.append("限制酶位点需直接扫描完整候选序列")
                return ImpactAnalysis(impacted, True, tuple(reasons))
            return ImpactAnalysis(impacted, False)
        return ImpactAnalysis(all_ids, True, ("未知编辑操作，必须全量复核",))


@dataclass(frozen=True)
class ReferencePlan:
    """A3 事务可验证的规则集合。

    规格只保留规则内容；每次候选事务都会以候选 ``DependencyObject`` 的
    当前位置材料化，避免用父版本坐标冒充当前坐标。
    """

    annotations: tuple[AnnotationSpec, ...] = ()
    cds: tuple[CdsSpec, ...] = ()
    primers: tuple[PrimerSpec, ...] = ()
    enzyme_names: tuple[str, ...] = ()

    def validate_for(self, dependencies: Iterable[DependencyObject]) -> tuple[str, ...]:
        dependencies = tuple(dependencies)
        ids = [dependency.dependency_id for dependency in dependencies]
        dependency_ids = set(ids)
        rules = (*self.annotations, *self.cds, *self.primers)
        rule_ids = [rule.dependency_id for rule in rules]
        errors = []
        duplicate_dependencies = sorted({dependency_id for dependency_id in ids if ids.count(dependency_id) > 1})
        if duplicate_dependencies:
            errors.append(f"项目包含重复依赖对象 ID: {', '.join(duplicate_dependencies)}")
        duplicates = sorted({rule_id for rule_id in rule_ids if rule_ids.count(rule_id) > 1})
        if duplicates:
            errors.append(f"参考规则重复绑定依赖对象: {', '.join(duplicates)}")
        missing = sorted(set(rule_ids) - dependency_ids)
        if missing:
            errors.append(f"参考规则引用不存在的依赖对象: {', '.join(missing)}")
        return tuple(errors)

    def materialize(self, dependencies: Iterable[DependencyObject]) -> tuple[tuple[AnnotationSpec, ...], tuple[CdsSpec, ...], tuple[PrimerSpec, ...]]:
        by_id = {dependency.dependency_id: dependency for dependency in dependencies}

        def location_for(rule_id: str):
            location = by_id[rule_id].location
            if location is None:
                raise ValueError(f"依赖对象 {rule_id} 缺少当前位置，无法全量复核")
            return location

        return (
            tuple(replace(spec, location=location_for(spec.dependency_id)) for spec in self.annotations),
            tuple(replace(spec, location=location_for(spec.dependency_id)) for spec in self.cds),
            tuple(
                replace(
                    spec,
                    expected_location=location_for(spec.dependency_id),
                    strand=by_id[spec.dependency_id].location.strand or spec.strand,
                )
                for spec in self.primers
            ),
        )


def apply_incremental(
    project: SequenceProject,
    operation: EditOperation,
    reference_plan: ReferencePlan,
) -> IncrementalUpdateResult:
    """执行一个可审计的 A3 事务。

    该函数从不修改 ``project``。失败配置、编辑异常或不可材料化的规则都会
    返回 ``accepted=False``；可计算但发现失效的依赖会以 ``stale``/``failed``
    状态随新版本原子提交，绝不继续伪装为 ``valid``。
    """
    configuration_errors = reference_plan.validate_for(project.dependencies)
    empty_impact = ImpactAnalysis((), True, ("事务未开始",))
    if configuration_errors:
        return IncrementalUpdateResult(False, project, None, empty_impact, errors=configuration_errors)

    index = DependencyRangeIndex(project.dependencies)
    try:
        impact = index.analyze(operation, has_enzyme_rules=bool(reference_plan.enzyme_names))
        staged = project.apply(operation)
    except Exception as exc:
        return IncrementalUpdateResult(False, project, None, empty_impact, errors=(str(exc),))
    if not staged.accepted:
        return IncrementalUpdateResult(False, project, staged, impact, errors=staged.errors)

    try:
        annotations, cds, primers = reference_plan.materialize(staged.dependencies)
        reference = full_recompute(
            staged.version,
            annotations=annotations,
            cds=cds,
            primers=primers,
            enzyme_names=reference_plan.enzyme_names,
        )
    except Exception as exc:
        return IncrementalUpdateResult(
            False, project, staged, impact, errors=(f"全量参考校验失败: {exc}",),
        )

    reconciled, mismatches = _reconcile(staged.dependencies, reference, reference_plan)
    fallback_reasons = list(impact.reasons)
    if mismatches:
        fallback_reasons.append("局部状态与全量参考不一致")
    fallback_used = bool(fallback_reasons)
    committed = SequenceProject(
        project.project_id, staged.version, reconciled, project.revision + 1,
    )
    return IncrementalUpdateResult(
        True, committed, staged, impact, reference, fallback_used,
        tuple(fallback_reasons), mismatches,
    )


def _reconcile(
    local_dependencies: tuple[DependencyObject, ...],
    reference: FullReferenceResult,
    plan: ReferencePlan,
) -> tuple[tuple[DependencyObject, ...], tuple[str, ...]]:
    reference_states: dict[str, tuple[DependencyState, str]] = {}
    for item in reference.annotations:
        reference_states[item.dependency_id] = (item.state, item.reason)
    for item in reference.cds:
        reference_states[item.dependency_id] = (item.state, item.reason)
    for item in reference.primers:
        reference_states[item.dependency_id] = (item.state, item.reason)

    reconciled = []
    mismatches = []
    for dependency in local_dependencies:
        reference_state = reference_states.get(dependency.dependency_id)
        if reference_state is None:
            reconciled.append(replace(
                dependency,
                state=DependencyState.UNSUPPORTED,
                reason="缺少可执行的全量参考规则",
            ))
            continue
        state, reason = reference_state
        final_state = dependency.state if _STATE_SEVERITY[dependency.state] >= _STATE_SEVERITY[state] else state
        if dependency.state != state:
            mismatches.append(
                f"{dependency.dependency_id}: local={dependency.state.value}, reference={state.value}",
            )
        final_reason = dependency.reason if final_state == dependency.state and dependency.reason else reason
        reconciled.append(replace(dependency, state=final_state, reason=final_reason))
    return tuple(reconciled), tuple(mismatches)
