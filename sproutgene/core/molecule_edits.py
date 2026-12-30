"""Isolated, linear RNA and protein document edits. DNA objects never enter this layer."""

from copy import deepcopy
from dataclasses import replace

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, ExactPosition, SimpleLocation
from Bio.SeqRecord import SeqRecord

from .molecule_type import Preview


def independent(kind, name, text, original=None):
    name = name.strip()
    if not name or len(name) > 100 or not name.isprintable():
        raise ValueError("请填写 1–100 个可显示字符的文档名称")
    if kind not in ("RNA", "PROTEIN"):
        raise ValueError("独立编辑只适用于 RNA 或蛋白质")
    record = (
        deepcopy(original)
        if original is not None
        else SeqRecord(Seq("".join(text.split())), description="")
    )
    record.id = record.name = name
    record.annotations.update(
        molecule_type="protein" if kind == "PROTEIN" else "RNA", topology="linear"
    )
    return Preview(record, kind, source="独立文档", editable=True)


def shift_annotation(feature, a, b, delta, old_length):
    if feature.location is None:
        return
    parts = []
    touched = False
    for part in feature.location.parts:
        if part.ref or part.ref_db:
            parts.append(part)
            continue
        if not (
            type(part.start) is ExactPosition
            and type(part.end) is ExactPosition
            and 0 <= part.start < part.end <= old_length
        ):
            if delta:
                raise ValueError("存在不确定坐标。请先核对该注释再改变序列长度。")
            touched = True
            parts.append(part)
            continue
        left, right = int(part.start), int(part.end)
        if right <= a:
            parts.append(part)
        elif left >= b:
            parts.append(part + delta)
        else:
            touched = True
            if delta:
                left = min(left, a)
                right = max(right, b) + delta
            if left < right:
                parts.append(SimpleLocation(left, right, strand=part.strand))
    if touched:
        feature.qualifiers["sg_review"] = ["待核对"]
    feature.location = (
        CompoundLocation(parts, operator=feature.location.operator)
        if len(parts) > 1
        else parts[0]
        if parts
        else None
    )


def edit(doc, a, b, insert):
    if not doc.editable or not 0 <= a <= b <= len(doc.record):
        raise ValueError("只读文档或选区无效")
    text = "".join(insert.split())
    old = str(doc.record.seq)
    if not text and a == 0 and b == len(old):
        raise ValueError("请至少保留一个字符，或使用替换操作")
    if old[a:b] == text:
        return doc
    rec = deepcopy(doc.record)
    rec.seq = Seq(old[:a] + text + old[b:])
    updated = replace(doc, record=rec)
    for f in rec.features:
        shift_annotation(f, a, b, len(text) - (b - a), len(old))
    return updated
