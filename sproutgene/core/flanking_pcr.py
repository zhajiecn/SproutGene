"""An oriented, single-turn interval for validating an insertion on its parent."""
from dataclasses import dataclass
from hashlib import sha256

from .pcr_results import PCRTemplate, backfill_product, simulate_pcr
from .selection_copy import SequenceSelection


@dataclass(frozen=True)
class FlankWindow:
    selection: SequenceSelection
    topology: str
    left: int
    right: int

    @classmethod
    def build(cls, selection, topology, width):
        n = selection.sequence_length
        if len(selection.sequence) != n or type(width) is not int or width < 18:
            raise ValueError("请核对母分子长度及两侧搜索范围")
        if topology == "linear":
            if selection.crosses_origin:
                raise ValueError("线性模板不能跨原点")
            left, right = min(width, selection.start), min(width, n - selection.end)
        elif topology == "circular":
            free = n - selection.length
            left, right = min(width, free // 2), min(width, free - free // 2)
        else:
            raise ValueError("请确认模板拓扑")
        if min(left, right) < 18:
            raise ValueError(f"选区外空间不足（左 {left} bp，右 {right} bp），两侧各需至少 18 bp")
        return cls(selection, topology, left, right)

    @property
    def start(self):
        return (self.selection.start - self.left) % self.selection.sequence_length

    @property
    def template(self):
        s = self.selection
        return SequenceSelection(self.start, self.start + self.left + s.length + self.right,
                                 s.sequence_length, s.sequence).sequence_5_to_3.upper()

    @property
    def target(self):
        return self.left, self.selection.length

    def ranges(self, offset, length):
        n = self.selection.sequence_length
        start = (self.start + offset) % n
        if start + length <= n:
            return ((start, start + length),)
        return ((start, n), (0, start + length - n))

    def inspect(self, result, index, template, control, token):
        data = result.raw
        f, fl = data[f"PRIMER_LEFT_{index}"]
        last, rl = data[f"PRIMER_RIGHT_{index}"]
        r = last + 1 - rl
        size = last + 1 - f
        if not 0 <= f < f + fl <= self.left < self.left + self.selection.length <= r < last + 1 <= len(result.request.template):
            raise ValueError("引物结合区侵入选区或超出搜索范围")
        forward, reverse = self.ranges(f, fl), self.ranges(r, rl)
        locations = self.ranges(f, size), forward, reverse
        pair = tuple(data[f"PRIMER_{side}_{index}_SEQUENCE"] for side in ("LEFT", "RIGHT"))
        mapped = None
        try:
            report = simulate_pcr(template, *pair, cancellation_token=token)
            count = len(report.products)
            if count == 1:
                product = report.products[0]
                if (product.forward.intervals(len(template.sequence)) != forward
                        or product.reverse.intervals(len(template.sequence)) != reverse
                        or product.forward.primer_sequence != pair[0]
                        or product.reverse.primer_sequence != pair[1]
                        or len(product.sequence) != size):
                    status = "位置或长度不符"
                else:
                    mapped = backfill_product(report, 0)
                    status = "唯一匹配" if mapped else "引物跨原点，仅预览"
            else:
                status = f"{count} 个产物，需核对" if count else "无产物"
        except ValueError as exc:
            status = f"未验证，{exc}"
        comparison = "未提供"
        if control:
            try:
                check = simulate_pcr(control, *pair, cancellation_token=token)
                sizes = [len(p.sequence) for p in check.products]
                comparison = ("无产物" if not sizes else
                              f"{sizes[0]} bp" if len(sizes) == 1 else f"{len(sizes)} 个产物")
            except ValueError:
                comparison = "无法模拟"

        def label(intervals):
            return " / ".join(f"{a+1}–{b}" for a, b in intervals)

        details = (label(forward), label(reverse),
                   f"{self.left-f-fl} / {r-self.left-self.selection.length}", status, comparison)
        return FlankCandidate(locations, details, mapped)


@dataclass(frozen=True)
class FlankCandidate:
    locations: tuple
    details: tuple
    mapped: tuple | None


def verify_candidates(window, result, control, token, progress):
    progress("正在母分子上验证结合区和产物…")
    template = PCRTemplate(window.selection.sequence.upper(), window.topology)
    if result.request.template != window.template:
        raise ValueError("设计模板与来源选区不符")
    rows = tuple(window.inspect(result, i, template, control, token)
                 for i in range(result.raw["PRIMER_PAIR_NUM_RETURNED"]))
    result.provenance["flanking_pcr"] = dict(
        topology=window.topology, window_start0=window.start, left=window.left,
        right=window.right, target=window.selection.ranges, min_anneal=13,
        control_sha256=sha256(control.sequence.encode()).hexdigest() if control else None,
        control_topology=control.topology if control else None)
    return result, rows
