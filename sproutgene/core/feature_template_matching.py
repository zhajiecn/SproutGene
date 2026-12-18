"""Bounded, cancellable exact multi-template search; no Qt or document mutation."""
from __future__ import annotations

from dataclasses import dataclass
import json
import math
import time
from uuid import UUID

from Bio.SeqFeature import CompoundLocation, FeatureLocation

from sproutgene.core.feature_templates import (
    FeatureTemplateLibrary, TemplateValidationError, reverse_complement, sequence_digest,
)
from sproutgene.core.tasks import CancellationToken, TaskCancelled

MAX_TARGET_LENGTH = 1_000_000
SCAN_BLOCK_SIZE = 4096
_UNSET = object()


class IncompleteTemplateSearchError(ValueError):
    pass


@dataclass(frozen=True)
class TemplateMatch:
    template_id: str
    template_version: int
    feature_type: str
    strand_policy: str
    start0: int
    end0: int
    length: int
    match_strand: int
    wraps_origin: bool
    is_palindromic: bool

    def __post_init__(self):
        try:
            if not isinstance(self.template_id, str) or str(UUID(self.template_id)) != self.template_id:
                raise ValueError("invalid UUID")
        except ValueError as exc:
            raise TemplateValidationError("命中模板 ID 无效") from exc
        if (type(self.template_version) is not int or self.template_version < 1
                or type(self.start0) is not int or self.start0 < 0
                or type(self.end0) is not int or self.end0 < 0
                or type(self.length) is not int or self.length < 2
                or type(self.match_strand) is not int or self.match_strand not in (-1, 1)
                or type(self.wraps_origin) is not bool or type(self.is_palindromic) is not bool
                or self.strand_policy not in ("oriented", "unstranded")):
            raise TemplateValidationError("命中模型字段无效")

    @property
    def requires_orientation_choice(self):
        return self.strand_policy == "oriented" and self.is_palindromic

    @property
    def annotation_strand(self):
        """None alone is not a confirmed palindromic choice; check the flag too."""
        return None if self.strand_policy == "unstranded" or self.is_palindromic else self.match_strand

    def resolve_annotation_strand(self, choice=_UNSET):
        if choice is not _UNSET and (choice is not None and (type(choice) is not int or choice not in (-1, 1))):
            raise TemplateValidationError("注释链选择无效")
        if self.requires_orientation_choice:
            if choice is _UNSET:
                raise TemplateValidationError("有向回文命中需明确选择注释方向")
            return choice
        strand = self.annotation_strand
        if choice is not _UNSET and choice != strand:
            raise TemplateValidationError("非回文命中的注释链不能覆盖匹配方向策略")
        return strand

    def location(self, sequence_length, *, choice=_UNSET):
        if (type(sequence_length) is not int or sequence_length <= 0 or type(self.start0) is not int
                or not 0 <= self.start0 < sequence_length or not 2 <= self.length <= sequence_length):
            raise TemplateValidationError("命中位置或长度无效")
        raw_end = self.start0 + self.length
        wraps = raw_end > sequence_length
        end = raw_end - sequence_length if wraps else raw_end
        if self.wraps_origin != wraps or self.end0 != end:
            raise TemplateValidationError("命中终点与跨原点状态不一致")
        strand = self.resolve_annotation_strand(choice)
        intervals = [(self.start0, sequence_length), (0, end)] if wraps else [(self.start0, end)]
        if strand == -1:
            intervals.reverse()
        parts = [FeatureLocation(a, b, strand=strand) for a, b in intervals]
        return parts[0] if len(parts) == 1 else CompoundLocation(parts, "join")


@dataclass(frozen=True)
class TemplateScan:
    template_id: str
    complete: bool = False
    reason: str = "not_scanned"


@dataclass(frozen=True)
class TemplateMatchResult:
    library: FeatureTemplateLibrary
    library_sha256: str
    target_sha256: str
    sequence_length: int
    topology: str
    context_json: str
    matches: tuple[TemplateMatch, ...]
    scans: tuple[TemplateScan, ...]
    complete: bool
    reason: str
    diagnostic: str
    max_matches: int
    timeout_seconds: float
    elapsed_seconds: float

    @property
    def requested_templates(self):
        return len(self.scans)

    @property
    def completed_templates(self):
        return sum(scan.complete for scan in self.scans)

    @property
    def can_submit(self):
        return self.complete and self.completed_templates == self.requested_templates and bool(self.matches)

    @property
    def message(self):
        if not self.complete or self.completed_templates != self.requested_templates:
            return f"结果不完整：{self.diagnostic or self.reason}"
        if not self.scans:
            return "未选择模板"
        if not self.matches:
            return "完整检索：无精确匹配"
        return f"完整检索：{len(self.matches)} 处精确匹配"

    def require_complete(self):
        if not self.complete or self.completed_templates != self.requested_templates:
            raise IncompleteTemplateSearchError(self.message)

    def require_submittable(self, selected, *, orientation_choices=None):
        """Mandatory pure-core gate for the future document/UI submit path."""
        self.require_complete()
        selected = tuple(selected)
        membership = set(self.matches)
        if not selected or len(set(selected)) != len(selected) or any(m not in membership for m in selected):
            raise TemplateValidationError("需选择本次结果内非重复的命中")
        choices = {} if orientation_choices is None else orientation_choices
        for match in selected:
            template = self.library.get(match.template_id)
            if ((template.template_version, template.feature_type, template.strand_policy, len(template.sequence))
                    != (match.template_version, match.feature_type, match.strand_policy, match.length)):
                raise TemplateValidationError("命中与冻结模板快照不一致")
        return tuple(m.location(self.sequence_length, choice=choices.get(m, _UNSET)) for m in selected)


class _Stopped(Exception):
    def __init__(self, reason):
        self.reason = reason


def match_feature_templates(target, library, *, template_ids=None, topology="linear",
                            include_reverse_complement=True, max_matches=5000, timeout_seconds=30.0,
                            cancellation=None, progress=None, context=None, library_sha256=None,
                            clock=time.monotonic):
    """Return partial diagnostics on runtime failure/cancel/timeout, never false zero.

    API/input validation errors raise before scanning. A future worker must present
    these as explicit invalid input; it must not fabricate an empty success result.
    Finite bounded blocks allow cooperatively cancelling even a no-hit search.
    """
    if not isinstance(library, FeatureTemplateLibrary):
        raise TemplateValidationError("模板库对象无效")
    if type(max_matches) is not int or max_matches < 1:
        raise TemplateValidationError("结果上限必须为正整数")
    if (type(timeout_seconds) not in (int, float) or not math.isfinite(timeout_seconds)
            or timeout_seconds <= 0):
        raise TemplateValidationError("时间预算必须是有限正数")
    if type(include_reverse_complement) is not bool or topology not in ("linear", "circular"):
        raise TemplateValidationError("双链选项或拓扑无效")
    if cancellation is not None and not isinstance(cancellation, CancellationToken):
        raise TemplateValidationError("取消令牌无效")
    if not isinstance(target, str) or len(target) > MAX_TARGET_LENGTH * 2:
        raise TemplateValidationError("目标必须为不超过 1 Mb 的 DNA")
    normalized = "".join(target.split()).upper()
    if not normalized or len(normalized) > MAX_TARGET_LENGTH or set(normalized) - set("ACGT"):
        raise TemplateValidationError("目标必须为 1–1,000,000 bp 的无歧义 A/C/G/T DNA")
    if context is not None and not isinstance(context, dict):
        raise TemplateValidationError("来源上下文必须为 JSON 对象")
    try:
        context_json = json.dumps({} if context is None else context, ensure_ascii=False, sort_keys=True, allow_nan=False)
        if len(context_json.encode("utf-8")) > 64 * 1024:
            raise ValueError("context too large")
    except (ValueError, TypeError, UnicodeError, RecursionError) as exc:
        raise TemplateValidationError("来源上下文无效或超过 64 KiB") from exc
    if library_sha256 is None:
        library_sha256 = sequence_digest(json.dumps(library.as_dict(), sort_keys=True, ensure_ascii=True))
    if (not isinstance(library_sha256, str) or len(library_sha256) != 64
            or set(library_sha256) - set("0123456789abcdef")):
        raise TemplateValidationError("库摘要无效")
    if template_ids is None:
        templates = library.templates
    else:
        if not isinstance(template_ids, (tuple, list)) or any(not isinstance(t, str) for t in template_ids):
            raise TemplateValidationError("请求模板 ID 必须为列表")
        if len(set(template_ids)) != len(template_ids):
            raise TemplateValidationError("请求模板 ID 重复")
        templates = tuple(library.get(t) for t in template_ids)
    n = len(normalized)
    start_time = clock()
    deadline = start_time + timeout_seconds
    scans = [TemplateScan(t.template_id) for t in templates]
    matches = []
    complete, reason, diagnostic = True, "complete", ""

    def checkpoint():
        if cancellation is not None:
            cancellation.raise_if_cancelled()
        if clock() >= deadline:
            raise _Stopped("timeout")

    try:
        checkpoint()
        for template_index, template in enumerate(templates):
            checkpoint()
            scans[template_index] = TemplateScan(template.template_id, False, "in_progress")
            query = template.sequence
            length = len(query)
            if length > n:
                scans[template_index] = TemplateScan(template.template_id, True, "template_longer_than_target")
                if progress is not None:
                    progress(template_index + 1, len(templates))
                checkpoint()
                continue
            reverse = reverse_complement(query)
            palindrome = query == reverse
            patterns = [(1, query)]
            if include_reverse_complement and not palindrome:
                patterns.append((-1, reverse))
            scan_limit = n if topology == "circular" else n - length + 1
            scan_target = normalized + normalized[:length - 1] if topology == "circular" else normalized
            for block_start in range(0, scan_limit, SCAN_BLOCK_SIZE):
                checkpoint()
                block_end = min(scan_limit, block_start + SCAN_BLOCK_SIZE)
                window = scan_target[block_start:block_end + length - 1]
                block_hits = []
                for strand, pattern in patterns:
                    cursor = 0
                    while True:
                        position = window.find(pattern, cursor)
                        if position < 0 or block_start + position >= block_end:
                            break
                        start = block_start + position
                        raw_end = start + length
                        wraps = raw_end > n
                        end = raw_end - n if wraps else raw_end
                        block_hits.append(TemplateMatch(template.template_id, template.template_version,
                                                       template.feature_type, template.strand_policy, start, end,
                                                       length, strand, wraps, palindrome))
                        cursor = position + 1
                        if len(block_hits) % 128 == 0:
                            checkpoint()
                block_hits.sort(key=lambda m: (m.start0, -m.match_strand))
                for match in block_hits:
                    if len(matches) == max_matches:
                        raise _Stopped("result_limit")
                    matches.append(match)
                checkpoint()
            scans[template_index] = TemplateScan(template.template_id, True, "complete")
            if progress is not None:
                progress(template_index + 1, len(templates))
            checkpoint()
        checkpoint()
    except TaskCancelled:
        complete, reason, diagnostic = False, "cancelled", "任务已取消"
    except _Stopped as exc:
        complete, reason = False, exc.reason
        diagnostic = "扫描超时" if reason == "timeout" else f"达到全请求结果上限 {max_matches}"
    except Exception as exc:
        complete, reason, diagnostic = False, "failed", f"任务失败（{type(exc).__name__}）：{exc}"
    if not complete:
        scans = [TemplateScan(s.template_id, s.complete, reason if s.reason == "in_progress" else s.reason)
                 for s in scans]
    matches.sort(key=lambda m: (m.start0, m.length, m.feature_type, m.template_id, -m.match_strand))
    return TemplateMatchResult(library, library_sha256, sequence_digest(normalized), n, topology, context_json,
                               tuple(matches), tuple(scans), complete, reason, diagnostic, max_matches,
                               float(timeout_seconds), max(0.0, clock() - start_time))
