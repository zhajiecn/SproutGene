"""F3 deterministic probe-set selection and explanations, independent of Qt.

Structural scores are sequence-only engineering checks, never folding energies.
A complete selection does not clear the independent F1 thermodynamic gate.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from functools import lru_cache
from hashlib import sha256
import json
import math
from statistics import median
from uuid import uuid4

from sproutgene.core.tasks import CancellationToken

RULE_VERSION = "fish_set_rules_v1"
RC = str.maketrans("ACGT", "TGCA")
OBJECTIVE = ("count", "negative_shared_offtarget_excess", "negative_review_count",
             "covered_bins", "span_nt", "covered_nt", "negative_reference_tm_deviation",
             "negative_gc_deviation", "negative_structure_score")


def _json(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _digest(value):
    return sha256(_json(value).encode()).hexdigest()


def _payload(value):
    return value.to_dict() if hasattr(value, "to_dict") else value


def _f1_digest(f1):
    # Display names do not change scientific inputs or invalidate a cached selection.
    return _digest({**f1, "target_identity": {k: v for k, v in f1["target_identity"].items() if k != "name"},
                    "windows": sorted(f1["windows"], key=lambda w: (w["start0"], w["end0"], w["candidate_id"]))})


def longest_complement_nt(a, b):
    """Longest contiguous antiparallel Watson-Crick match, including overhangs."""
    reverse = b.translate(RC)[::-1]
    previous = [0] * (len(reverse) + 1)
    longest = 0
    for x in a:
        current = [0]
        for j, y in enumerate(reverse):
            run = previous[j] + 1 if x == y else 0
            current.append(run)
            longest = max(longest, run)
        previous = current
    return longest


def longest_hairpin_stem_nt(sequence, min_loop_nt=3):
    """Ungapped contiguous complementary arms separated by at least min_loop_nt."""
    longest = 0
    for left in range(len(sequence)):
        for right in range(left + min_loop_nt + 1, len(sequence)):
            stem = 0
            while (right - left - 2 * stem - 1 >= min_loop_nt and
                   sequence[left + stem] == sequence[right - stem].translate(RC)):
                stem += 1
            longest = max(longest, stem)
    return longest


@dataclass(frozen=True)
class SelectionRules:
    target_count: int = 48
    minimum_count: int = 24
    min_gap_nt: int = 2
    pair_reject_at_nt: int | None = 8
    self_reject_at_nt: int | None = 8
    hairpin_reject_at_nt: int | None = 6
    max_shared_offtarget_probes: int | None = None
    coverage_bins: int = 8
    tm_mode: str = "disabled"
    exact_limit: int = 18
    locked_ids: tuple[str, ...] = ()
    excluded_ids: tuple[str, ...] = ()
    version: str = RULE_VERSION

    def __post_init__(self):
        if (type(self.target_count) is not int or self.target_count < 1 or
                type(self.minimum_count) is not int or not 0 <= self.minimum_count <= self.target_count or
                type(self.min_gap_nt) is not int or self.min_gap_nt < 0 or
                type(self.coverage_bins) is not int or not 1 <= self.coverage_bins <= 100 or
                type(self.exact_limit) is not int or not 0 <= self.exact_limit <= 20):
            raise ValueError("集合数量、间距、覆盖分箱或穷举上限无效")
        for value in (self.pair_reject_at_nt, self.self_reject_at_nt,
                      self.hairpin_reject_at_nt, self.max_shared_offtarget_probes):
            if value is not None and (type(value) is not int or value < 1):
                raise ValueError("风险阈值必须为正整数或 None")
        if self.tm_mode not in {"disabled", "reference_only"} or self.version != RULE_VERSION:
            raise ValueError("不支持的集合规则或 Tm 模式")
        for ids in (self.locked_ids, self.excluded_ids):
            if len(ids) != len(set(ids)) or any(not isinstance(cid, str) or not cid for cid in ids):
                raise ValueError("锁定/排除 ID 必须唯一且非空")


@dataclass(frozen=True)
class SelectionReport:
    schema_version: str
    result_id: str
    status: str
    selection_status: str
    algorithm: str
    rules: dict
    input_identity: dict
    selected_ids: tuple[str, ...]
    decisions: tuple[dict, ...]
    conflicts: tuple[dict, ...]
    metrics: dict
    interactions: tuple[dict, ...]
    shared_offtargets: dict
    thermodynamics: dict
    issues: tuple[str, ...]

    def to_dict(self):
        return asdict(self)


def select_probe_set(f1_report, screening_reports, rules=SelectionRules(), *, cancellation_token=None):
    """Select only eligible, provenance-matched, fully screened candidates.

    Small pools use exact subset search. Larger pools compare two deterministic
    greedy orders; shortages in this mode are not proofs of infeasibility.
    """
    token = cancellation_token or CancellationToken()
    token.raise_if_cancelled()
    f1 = _payload(f1_report)
    reports = sorted((_payload(r) for r in screening_reports), key=_digest)
    if f1.get("schema_version") != "fish_f1_report_v1":
        raise ValueError("需要 F1 候选报告")
    length = f1.get("target_length_nt")
    if type(length) is not int or length < 1:
        raise ValueError("F1 缺少明确靶长度，请重新生成候选报告")
    windows = sorted(f1["windows"], key=lambda w: (w["start0"], w["end0"], w["candidate_id"]))
    by_id = {w["candidate_id"]: w for w in windows}
    if len(by_id) != len(windows):
        raise ValueError("候选 ID 重复")
    if (set(rules.locked_ids) | set(rules.excluded_ids)) - by_id.keys():
        raise ValueError("锁定/排除引用了未知候选")
    evidence, common_context = {}, None
    for report in reports:
        token.raise_if_cancelled()
        if report.get("rules_version") != "offtarget_rules_v0":
            raise ValueError("F3 尚未支持此 F2 风险规则版本")
        context = report.get("input_context", {})
        if context:
            if context.get("schema_version") != "fish_f2_inputs_v1":
                raise ValueError("F2 输入证据版本不符")
            common = {key: report.get(key) for key in
                      ("background_id", "background_sha256", "index_version", "rules_version", "coverage")}
            common["allowed_target_ids"] = sorted(context.get("allowed_target_ids", []))
            if common_context is not None and common != common_context:
                raise ValueError("不可混用不同背景、规则或允许转录本集合的 F2 结果")
            common_context = common
        queries = {q["candidate_id"]: q for q in context.get("queries", [])}
        if len(queries) != len(context.get("queries", [])):
            raise ValueError("F2 查询 ID 重复")
        for cid, verdict in report["candidate_status"].items():
            if cid not in by_id:
                raise ValueError("F2 包含 F1 不存在的候选")
            if cid in evidence:
                raise ValueError("同一候选存在多份 F2 证据，请明确选择一次运行")
            evidence[cid] = (report, queries.get(cid), verdict)
    rows, available, off_targets = {}, [], {}
    for window in windows:
        token.raise_if_cancelled()
        cid = window["candidate_id"]
        start, end, probe = window["start0"], window["end0"], window["probe_5to3_dna"]
        if (type(start) is not int or type(end) is not int or not 0 <= start < end <= length or
                end - start != len(window["target_window_rna"])):
            raise ValueError("候选坐标或长度无效")
        if probe is not None and (set(probe) - set("ACGT") or
                probe.translate(RC)[::-1] != window["target_window_rna"].replace("U", "T")):
            raise ValueError("候选探针方向/序列不符合 F1 靶窗口")
        reasons = list(window["rejection_reasons"])
        if not window["eligible_for_next_stage"]:
            reasons.append("f1_ineligible")
        thermo = window["thermo"]
        if (thermo["status"] != "calculated_reference_only" or
                thermo["model_id"] != f1["conditions"]["model_id"] or
                not isinstance(thermo["tm_celsius"], (int, float)) or
                not math.isfinite(thermo["tm_celsius"])):
            reasons.append("thermo_calculation_unavailable")
        if cid in rules.excluded_ids:
            reasons.append("user_excluded")
        structural = {"homodimer_contiguous_nt": longest_complement_nt(probe, probe),
                      "hairpin_stem_nt": longest_hairpin_stem_nt(probe)} if probe else {}
        for name, limit, reason in (("homodimer_contiguous_nt", rules.self_reject_at_nt, "self_complement_threshold"),
                                    ("hairpin_stem_nt", rules.hairpin_reject_at_nt, "hairpin_stem_threshold")):
            if limit is not None and structural.get(name, 0) >= limit:
                reasons.append(reason)
        verdict, hits = "unchecked", []
        if cid not in evidence:
            reasons.append("screening_missing")
        else:
            report, query, verdict = evidence[cid]
            hits = [h for h in report["hits"] if h["candidate_id"] == cid]
            allowed = set(report.get("input_context", {}).get("allowed_target_ids", []))
            if query and any(h["allowed_target"] != (h["transcript_id"] in allowed) for h in hits):
                reasons.append("screening_allowed_set_mismatch")
            if not query:
                reasons.append("screening_provenance_missing")
            elif (query["target_window_rna"] != window["target_window_rna"] or
                  query["expected_start0"] != start or
                  query["expected_transcript_id"] not in report["input_context"]["allowed_target_ids"] or
                  (f1["target_identity"].get("transcript_id") and
                   f1["target_identity"]["transcript_id"] != query["expected_transcript_id"])):
                reasons.append("screening_query_mismatch")
            if (report["status"] != "screened" or not report["complete"] or report["truncated"] or
                    not report["background_sha256"] or not report["coverage"].get("all_required_complete")):
                reasons.append("screening_incomplete")
            expected = [h for h in hits if h["expected_target_site"] and h["strand"] == "+" and
                        h["kind"] == "full_exact" and h["start0"] == start and h["end0"] == end and
                        query and h["transcript_id"] == query["expected_transcript_id"] and h["allowed_target"]]
            if not expected:
                reasons.append("expected_site_evidence_missing")
            if verdict == "hard_reject" or any(h["strand"] == "+" and not h["allowed_target"] and
                                               h["kind"] == "full_exact" for h in hits):
                reasons.append("specificity_hard_reject")
            elif verdict not in {"no_rule_hit", "needs_review"}:
                reasons.append("specificity_unresolved")
        off_targets[cid] = {h["transcript_id"] for h in hits if h["strand"] == "+" and not h["allowed_target"]}
        review = (verdict == "needs_review" or bool(off_targets[cid]) or
                  any(h["strand"] == "+" and not h["expected_target_site"] for h in hits))
        gc = window.get("gc_percent")
        if not probe or gc is None or not math.isfinite(gc):
            reasons.append("sequence_metrics_unavailable")
        row = {"candidate_id": cid, "start0": start, "end0": end,
               "probe_5to3_dna": probe, "specificity_verdict": verdict,
               "review_required": review, "reasons": sorted(set(reasons)),
               "structure": structural, "gc_deviation_from_50": abs(gc - 50) if gc is not None else None,
               "positive_offtarget_ids": sorted(off_targets[cid])}
        rows[cid] = row
        if not row["reasons"]:
            available.append(cid)
    tm_values = {cid: by_id[cid]["thermo"]["tm_celsius"] for cid in available}
    tm_enabled = (rules.tm_mode == "reference_only" and bool(available) and all(
        by_id[cid]["thermo"]["status"] == "calculated_reference_only" and
        isinstance(v, (int, float)) and math.isfinite(v) for cid, v in tm_values.items()))
    tm_center = median(tm_values.values()) if tm_enabled else None
    for cid, row in rows.items():
        row["reference_tm_deviation"] = abs(tm_values[cid] - tm_center) if tm_enabled and cid in tm_values else None

    @lru_cache(maxsize=200000)
    def pair_nt(a, b):
        return longest_complement_nt(by_id[a]["probe_5to3_dna"], by_id[b]["probe_5to3_dna"])

    def pair_conflicts(a, b):
        x, y = by_id[a], by_id[b]
        conflicts = []
        if not (x["end0"] + rules.min_gap_nt <= y["start0"] or
                y["end0"] + rules.min_gap_nt <= x["start0"]):
            conflicts.append("overlap_or_spacing")
        if x["probe_5to3_dna"] == y["probe_5to3_dna"]:
            conflicts.append("duplicate_probe_sequence")
        if rules.pair_reject_at_nt is not None and pair_nt(*sorted((a, b))) >= rules.pair_reject_at_nt:
            conflicts.append("pair_complement_threshold")
        return conflicts

    def compatible(cid, chosen):
        token.raise_if_cancelled()
        if any(pair_conflicts(cid, other) for other in chosen):
            return False
        if rules.max_shared_offtarget_probes is not None:
            for subject in off_targets[cid]:
                if sum(subject in off_targets[other] for other in chosen) >= rules.max_shared_offtarget_probes:
                    return False
        return True

    def metrics(chosen):
        chosen = sorted(chosen)
        counts = Counter(subject for cid in chosen for subject in off_targets[cid])
        bins = {index for cid in chosen for index in range(rules.coverage_bins)
                if by_id[cid]["start0"] * rules.coverage_bins < (index + 1) * length and
                by_id[cid]["end0"] * rules.coverage_bins > index * length}
        covered = sum(by_id[cid]["end0"] - by_id[cid]["start0"] for cid in chosen)
        span = max((by_id[cid]["end0"] for cid in chosen), default=0) - min(
            (by_id[cid]["start0"] for cid in chosen), default=0)
        return {"count": len(chosen), "shared_offtarget_excess": sum(max(0, n - 1) for n in counts.values()),
                "review_count": sum(rows[cid]["review_required"] for cid in chosen),
                "covered_bins": len(bins), "span_nt": span, "covered_nt": covered,
                "target_coverage_fraction": covered / length,
                "reference_tm_deviation": sum(rows[cid]["reference_tm_deviation"] for cid in chosen) if tm_enabled else 0,
                "gc_deviation": sum(rows[cid]["gc_deviation_from_50"] for cid in chosen),
                "structure_score": sum(sum(rows[cid]["structure"].values()) for cid in chosen)}

    def score(chosen):
        m = metrics(chosen)
        return (m["count"], -m["shared_offtarget_excess"], -m["review_count"], m["covered_bins"],
                m["span_nt"], m["covered_nt"], -m["reference_tm_deviation"],
                -m["gc_deviation"], -m["structure_score"])

    def better(a, b):
        return score(a) > score(b) or (score(a) == score(b) and tuple(sorted(a)) < tuple(sorted(b)))

    locked = sorted(rules.locked_ids)
    conflicts = [{"candidate_ids": [cid], "reasons": rows[cid]["reasons"]} for cid in locked if cid not in available]
    if len(locked) > rules.target_count:
        conflicts.append({"candidate_ids": locked, "reasons": ["locked_count_exceeds_target"]})
    for i, a in enumerate(locked):
        for b in locked[i + 1:]:
            if by_id[a]["probe_5to3_dna"] and by_id[b]["probe_5to3_dna"]:
                why = pair_conflicts(a, b)
                if why:
                    conflicts.append({"candidate_ids": [a, b], "reasons": why})
    locked_counts = Counter(s for cid in locked for s in off_targets[cid])
    if rules.max_shared_offtarget_probes is not None:
        for subject, n in sorted(locked_counts.items()):
            if n > rules.max_shared_offtarget_probes:
                conflicts.append({"transcript_id": subject, "reasons": ["locked_shared_offtarget_limit"]})
    selected, algorithm = [], "not_run_due_to_lock_conflict"
    if not conflicts:
        rest = [cid for cid in available if cid not in locked]
        selected = list(locked)
        if len(available) <= rules.exact_limit:
            algorithm = "exact_subset_v1"
            def visit(index, chosen):
                nonlocal selected
                token.raise_if_cancelled()
                if better(chosen, selected):
                    selected = list(chosen)
                if len(chosen) == rules.target_count or index == len(rest):
                    return
                if len(chosen) + len(rest) - index < len(selected):
                    return
                cid = rest[index]
                if compatible(cid, chosen):
                    visit(index + 1, chosen + [cid])
                visit(index + 1, chosen)
            visit(0, list(locked))
        else:
            algorithm = "deterministic_two_order_greedy_v1"
            for mode in ("earliest_end", "objective"):
                chosen = list(locked)
                pending = list(rest)
                while len(chosen) < rules.target_count:
                    token.raise_if_cancelled()
                    feasible = [cid for cid in pending if compatible(cid, chosen)]
                    if not feasible:
                        break
                    if mode == "earliest_end":
                        best = min(feasible, key=lambda c: (by_id[c]["end0"], by_id[c]["start0"], c))
                    else:
                        best = min(feasible, key=lambda c: (tuple(-v for v in score(chosen + [c])), c))
                    chosen.append(best)
                    pending = [cid for cid in feasible if cid != best]
                if better(chosen, selected):
                    selected = chosen
    selected = sorted(selected, key=lambda c: (by_id[c]["start0"], by_id[c]["end0"], c))
    final_metrics = metrics(selected)
    final_metrics.update({"requested_count": rules.target_count, "shortfall": rules.target_count - len(selected),
                          "minimum_count": rules.minimum_count, "below_minimum": len(selected) < rules.minimum_count,
                          "eligible_pool_count": len(available), "input_candidate_count": len(windows),
                          "screening_missing_count": sum(cid not in evidence for cid in by_id),
                          "objective_order": list(OBJECTIVE), "objective_value": list(score(selected)),
                          "optimality_proven": algorithm == "exact_subset_v1"})
    shared = defaultdict(list)
    for cid in selected:
        for subject in off_targets[cid]:
            shared[subject].append(cid)
    shared = {s: sorted(ids) for s, ids in sorted(shared.items()) if len(ids) >= 2}
    interactions = [{"candidate_ids": [a, b], "longest_complement_nt": pair_nt(*sorted((a, b))),
                     "scope": "sequence_only_not_delta_g"}
                    for i, a in enumerate(selected) for b in selected[i + 1:]]
    for cid, row in rows.items():
        token.raise_if_cancelled()
        row["locked"] = cid in locked
        row["selected"] = cid in selected
        row["conflicts_with_selected"] = []
        if cid in selected:
            row["decision"] = "selected"
            row["reasons"] = ["locked_by_user" if cid in locked else "selected_by_objective"]
        elif row["reasons"]:
            row["decision"] = "rejected"
        elif conflicts:
            row["decision"] = "not_selected"
            row["reasons"] = ["selection_blocked_by_locked_conflicts"]
        else:
            row["decision"] = "not_selected"
            row["conflicts_with_selected"] = [{"candidate_id": other, "reasons": pair_conflicts(cid, other)}
                                              for other in selected if pair_conflicts(cid, other)]
            row["reasons"] = ["conflicts_with_selected"] if row["conflicts_with_selected"] else [
                "shared_offtarget_limit" if not compatible(cid, selected) else
                "target_count_reached" if len(selected) == rules.target_count else "not_chosen_by_search"]
    ranking = sorted(available, key=lambda cid: (rows[cid]["review_required"],
                     rows[cid]["reference_tm_deviation"] or 0, rows[cid]["gc_deviation_from_50"],
                     sum(rows[cid]["structure"].values()), by_id[cid]["start0"], cid))
    ranks = {cid: rank for rank, cid in enumerate(ranking, 1)}
    selected_order = {cid: rank for rank, cid in enumerate(selected, 1)}
    for cid, row in rows.items():
        row["individual_rank"] = ranks.get(cid)
        row["selected_order1"] = selected_order.get(cid)
    issues = ["f1_experimental_condition_tm_not_validated", "sequence_only_structure_not_thermodynamic_validation"]
    if len(evidence) < len(windows):
        issues.append("only_screened_subset_was_selectable")
    if conflicts:
        issues.append("locked_conflicts_require_resolution")
    if len(selected) < rules.target_count:
        issues.append("count_shortfall")
        if not conflicts:
            issues.append("maximum_feasible_count_in_eligible_pool" if algorithm == "exact_subset_v1" else
                          "heuristic_shortfall_not_proof_of_infeasibility")
    if shared:
        issues.append("shared_offtarget_review_required")
    if any(rows[cid]["review_required"] for cid in selected):
        issues.append("selected_candidates_require_review")
    if rules.tm_mode == "reference_only" and not tm_enabled:
        issues.append("reference_tm_balance_unavailable")
    frozen_rules = asdict(rules)
    for key in ("locked_ids", "excluded_ids"):
        frozen_rules[key] = sorted(frozen_rules[key])
    identity = {"f1_report_id": f1["report_id"], "target_sha256": f1["target_sha256"],
                "f1_content_sha256": _f1_digest(f1),
                "f2_content_sha256": [_digest(r) for r in reports], "background": common_context,
                "target_length_nt": length}
    thermodynamics = {"status": "reference_only" if tm_enabled else "not_used_for_selection",
                      "model_id": f1["conditions"]["model_id"], "conditions": f1["conditions"],
                      "reference_center_celsius": tm_center, "experimental_validation": "not_validated"}
    payload = {"schema_version": "fish_f3_selection_v1", "status": "incomplete",
               "selection_status": "locked_conflict" if conflicts else "complete",
               "algorithm": algorithm, "rules": frozen_rules, "input_identity": identity,
               "selected_ids": tuple(selected), "decisions": tuple(rows[w["candidate_id"]] for w in windows),
               "conflicts": tuple(conflicts), "metrics": final_metrics, "interactions": tuple(interactions),
               "shared_offtargets": shared, "thermodynamics": thermodynamics, "issues": tuple(issues)}
    return SelectionReport(result_id=_digest(payload), **payload)


def selection_workspace_run(target, f1_report, screening_reports, selection, *, run_id=None):
    """Preserve the complete F3 audit in G1's existing JSON snapshot; no schema migration."""
    from sproutgene.core.design_workspace import ProbeCandidate, ProbeDesignRun, ProbeSet, SpecificityResult
    f1 = _payload(f1_report)
    if target.sequence_sha256 != selection.input_identity["target_sha256"]:
        raise ValueError("F3 结果不属于当前靶序列")
    for key in ("source_database", "accession_version", "transcript_id", "taxon_id"):
        if f1["target_identity"].get(key, "") != getattr(target, key):
            raise ValueError("靶标来源身份已改变，F3 结果失效")
    if f1["target_identity"].get("source_mapping", []) != [asdict(part) for part in target.source_mapping]:
        raise ValueError("靶标来源坐标已改变，F3 结果失效")
    if _f1_digest(f1) != selection.input_identity["f1_content_sha256"]:
        raise ValueError("F1 输入已改变，F3 结果失效")
    reports = sorted((_payload(r) for r in screening_reports), key=_digest)
    if [_digest(r) for r in reports] != selection.input_identity["f2_content_sha256"]:
        raise ValueError("F2 输入已改变，F3 结果失效")
    decisions = {row["candidate_id"]: row for row in selection.decisions}
    candidates = tuple(ProbeCandidate(w["candidate_id"], target.target_id, target.sequence_sha256,
                                      w["start0"], w["end0"], w["probe_5to3_dna"], f1["rules"]["version"],
                                      "incomplete", tuple(decisions[w["candidate_id"]]["reasons"]))
                       for w in f1["windows"] if w["probe_5to3_dna"])
    valid = {c.candidate_id for c in candidates}
    results = tuple(SpecificityResult(cid, r["background_id"], r["background_sha256"], r["index_version"],
                                      r["status"], _json([h for h in r["hits"] if h["candidate_id"] == cid]),
                                      r["truncated"], r["complete"])
                    for r in reports for cid in sorted(r["candidate_status"]) if cid in valid)
    return ProbeDesignRun(run_id or str(uuid4()), target.target_id, target.sequence_sha256, "incomplete",
                          _json(f1["conditions"]), f1["conditions"]["model_id"], RULE_VERSION,
                          _json({"f3_selection": selection.to_dict(),
                                 "f2_reports": [{k: v for k, v in r.items() if k != "blast_hits"} for r in reports]}),
                          candidates, results,
                          (ProbeSet(selection.result_id, target.target_id, selection.selected_ids, "incomplete"),),
                          selection.issues)
