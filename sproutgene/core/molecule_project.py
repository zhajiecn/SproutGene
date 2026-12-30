"""Versioned .sgene workspaces for independent linear molecules."""

import json
import os
from copy import deepcopy
from pathlib import Path
from tempfile import NamedTemporaryFile

from Bio import SeqIO
from Bio.SeqFeature import Reference

from .document_session import DocumentSession, feature_signature
from .molecule_edits import independent
from .molecule_type import declared, records
from .sgene_format import (
    _atomic_write_json,
    _deserialize_feature,
    _deserialize_location,
    _json_value,
    _serialize_feature,
    _serialize_location,
)

FORMAT = "sproutgene-molecule"


def validate_view(doc, view):
    if not isinstance(view, dict) or any(
        type(view.get(k, True)) is not bool for k in ("labels", "colors")
    ):
        raise ValueError("无效的视图设置")
    bounds = dict(
        tab=(0, 2),
        size=(10, 28),
        first=(0, len(doc.record) - 1),
        scale=(1, 16),
        map_x=(0, 10**8),
        map_y=(0, 10**8),
        feature=(-1, len(doc.record.features) - 1),
    )
    for key, (low, high) in bounds.items():
        if key in view and (type(view[key]) is not int or not low <= view[key] <= high):
            raise ValueError(f"无效的浏览位置 {key}")
    for a, b in view.get("ranges", []):
        if type(a) is not int or type(b) is not int or not 0 <= a < b <= len(doc.record):
            raise ValueError("无效的浏览选区")


def write(doc, view, path):
    if not doc.editable:
        raise ValueError("必须先创建独立副本")
    validate_view(doc, view)
    rec = doc.record
    meta = rec.annotations.copy()
    refs = []
    for ref in meta.pop("references", []):
        fields = vars(ref).copy()
        fields["location"] = [_serialize_location(x) for x in ref.location]
        refs.append(fields)
    data = dict(
        format=FORMAT,
        version=1,
        kind=doc.kind,
        name=rec.id,
        sequence=str(rec.seq),
        description=rec.description,
        metadata=meta,
        refs=refs,
        dbxrefs=rec.dbxrefs,
        features=[_serialize_feature(f, i) for i, f in enumerate(rec.features)],
        view=view,
    )
    _atomic_write_json(_json_value(data, "document"), str(path))


def load(path, *, required=False):
    data = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if not isinstance(data, dict) or data.get("format") != FORMAT:
        if required:
            raise ValueError("不是独立分子项目")
        return None
    if (
        data.get("version") != 1
        or not isinstance(data.get("sequence"), str)
        or any(c.isspace() for c in data["sequence"])
    ):
        raise ValueError("不支持的项目版本或无效的序列")
    doc = independent(data["kind"], data["name"], data["sequence"])
    rec = doc.record
    rec.annotations = data["metadata"]
    if declared(rec) != doc.kind or rec.annotations.get("topology") != "linear":
        raise ValueError("独立项目的分子类型或拓扑与声明冲突")
    rec.description = data["description"]
    rec.dbxrefs = data.get("dbxrefs", [])
    for item in data.get("refs", []):
        ref = Reference()
        for key in vars(ref).keys():
            if key != "location" and key in item:
                setattr(ref, key, item[key])
        ref.location = [_deserialize_location(loc, "references") for loc in item["location"]]
        rec.annotations.setdefault("references", []).append(ref)
    rec.features = [_deserialize_feature(f, i) for i, f in enumerate(data["features"])]
    for feature in rec.features:
        for p in getattr(feature.location, "parts", ()):
            if (
                not p.ref
                and isinstance(p.start, int)
                and isinstance(p.end, int)
                and not 0 <= p.start <= p.end <= len(rec)
            ):
                raise ValueError("注释坐标超出序列")
    view = data.get("view", {})
    validate_view(doc, view)
    return DocumentSession(
        preview=doc,
        path=str(path),
        view_state=view,
        saved_sequence=str(rec.seq),
        saved_features=feature_signature(rec.features),
    )


def export(doc, path):
    """Validate a temporary export by reading it back before atomic replacement."""
    rec = deepcopy(doc.record)
    target = Path(path)
    fmt = "genbank" if target.suffix.lower() in (".gb", ".gbk", ".gp") else "fasta"
    if fmt == "genbank" and any(f.location is None for f in rec.features):
        raise ValueError("部分特征没有坐标，请先补充位置或另存为项目")
    # GenBank represents an unmarked RNA interval on the forward strand.
    # Normalize only the export copy; the project retains the original metadata.
    if fmt == "genbank" and doc.kind == "RNA":
        for feature in rec.features:
            for part in feature.location.parts:
                if part.strand is None:
                    part.strand = 1
    rec.id = rec.name = "_".join(rec.id.split())
    rec.annotations["molecule_type"] = "protein" if doc.kind == "PROTEIN" else doc.kind
    rec.annotations["topology"] = "linear"
    with NamedTemporaryFile(dir=target.parent, suffix=target.suffix, delete=False) as f:
        temp = Path(f.name)
    try:
        SeqIO.write(rec, temp, fmt)
        check = records(temp)[0][0]
        if str(check.seq).upper() != str(rec.seq).upper() or (
            fmt == "genbank"
            and (
                declared(check) != doc.kind
                or len(check.features) != len(rec.features)
                or any(a.location != b.location for a, b in zip(check.features, rec.features))
            )
        ):
            raise ValueError("导出后序列、类型或特征位置不一致，原文件未修改")
        os.replace(temp, target)
    finally:
        temp.unlink(missing_ok=True)
