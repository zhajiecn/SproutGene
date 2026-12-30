"""Project half-open intervals through the exact extraction order used by SeqFeature."""


def segments(feature, offset, size):
    cursor = -offset
    for part in feature.location.parts:
        left, right = int(part.start), int(part.end)
        lo, hi = max(0, cursor), min(3 * size, cursor + right - left)
        if lo < hi:
            yield lo, hi, (left - cursor if part.strand == 1 else right + cursor), part.strand
        cursor += right - left


def to_dna(feature, offset, size, ranges):
    out = []
    for a, b in ranges:
        for lo, hi, base, strand in segments(feature, offset, size):
            x, y = max(lo, 3 * a), min(hi, 3 * b)
            if x < y:
                out.append((base + x, base + y) if strand == 1 else (base - y, base - x))
    return tuple(out)


def to_protein(feature, offset, size, ranges):
    out = []
    covered = 0
    for lo, hi, base, strand in segments(feature, offset, size):
        for a, b in sorted(ranges, reverse=strand == -1):
            x, y = (a - base, b - base) if strand == 1 else (base - b, base - a)
            x, y = max(lo, x), min(hi, y)
            if x >= y:
                continue
            covered += y - x
            start, end = x // 3, (y + 2) // 3
            if out and start <= out[-1][1]:
                out[-1] = (out[-1][0], max(out[-1][1], end))
            else:
                out.append((start, end))
    if not out:
        raise ValueError("选区没有覆盖可定位的完整翻译区")
    warnings = []
    if covered != sum(b - a for a, b in ranges):
        warnings.append("仅定位选区与翻译区相交的部分")
    if covered != 3 * sum(b - a for a, b in out):
        warnings.append("部分密码子按所涉及的整个残基显示")
    return tuple(out), " · ".join(warnings)
