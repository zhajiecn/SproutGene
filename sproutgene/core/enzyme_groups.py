"""Versioned local enzyme groups; filter rules never contain document cut positions."""
from dataclasses import dataclass
import csv
import io
import json
from pathlib import Path
import os
import tempfile

from sproutgene.core.enzymes import COMMON_ENZYMES

ENZYME_NAMES = tuple(name for name, _ in COMMON_ENZYMES)
FILTER_MODES = {"all": "全部酶", "cutting": "有切点", "unique": "唯一切点", "noncutting": "无切点"}
FORMAT = "sproutgene.enzyme_groups"
VERSION = 1
MAX_GROUPS = 100
MAX_FILE_BYTES = 1024 * 1024


@dataclass(frozen=True)
class EnzymeGroup:
    name: str
    enzymes: tuple[str, ...]
    filter_mode: str = "all"
    query: str = ""

    def __post_init__(self):
        if not isinstance(self.name, str) or not self.name.strip() or len(self.name) > 80:
            raise ValueError("酶组名称需为 1–80 个字符")
        if any(c in self.name for c in "\r\n\t"):
            raise ValueError("酶组名称不能包含换行或制表符")
        if not isinstance(self.enzymes, (tuple, list)) or not self.enzymes:
            raise ValueError("酶组至少需要一个酶")
        if any(not isinstance(n, str) or n not in ENZYME_NAMES for n in self.enzymes):
            raise ValueError("酶组包含当前 23 种常用酶库之外的酶")
        if len(set(self.enzymes)) != len(self.enzymes):
            raise ValueError("酶组包含重复酶名")
        if not isinstance(self.filter_mode, str) or self.filter_mode not in FILTER_MODES:
            raise ValueError("酶组筛选规则无效")
        if not isinstance(self.query, str) or len(self.query) > 80:
            raise ValueError("酶名搜索词最多 80 个字符")
        object.__setattr__(self, "name", self.name.strip())
        object.__setattr__(self, "enzymes", tuple(n for n in ENZYME_NAMES if n in self.enzymes))
        object.__setattr__(self, "query", self.query.strip())

    def as_dict(self):
        return {"name": self.name, "enzymes": list(self.enzymes),
                "filter_mode": self.filter_mode, "query": self.query}


BUILTIN_GROUPS = (
    EnzymeGroup("全部常用酶", ENZYME_NAMES),
    EnzymeGroup("Type IIS（常用）", ("BsaI", "BbsI", "BsmBI")),
)


def validate_library(groups):
    groups = tuple(groups)
    if len(groups) > MAX_GROUPS:
        raise ValueError(f"最多保存 {MAX_GROUPS} 个自定义酶组")
    if any(not isinstance(g, EnzymeGroup) for g in groups):
        raise ValueError("酶组对象无效")
    names = [g.name for g in groups]
    if len(set(names)) != len(names):
        raise ValueError("酶组名称重复，请先重命名再导入")
    if set(names) & ({g.name for g in BUILTIN_GROUPS} | {"__auto__", "__custom__"}):
        raise ValueError("不能覆盖内置酶组名称")
    return groups


def encode_groups(groups):
    groups = validate_library(groups)
    return json.dumps({"format": FORMAT, "version": VERSION,
                       "groups": [g.as_dict() for g in groups]}, ensure_ascii=False, indent=2) + "\n"


def decode_groups(text):
    try:
        data = json.loads(text)
    except (ValueError, TypeError) as exc:
        raise ValueError("酶组 JSON 无效") from exc
    if (not isinstance(data, dict) or data.get("format") != FORMAT
            or type(data.get("version")) is not int or data["version"] != VERSION
            or not isinstance(data.get("groups"), list)):
        raise ValueError("不支持的酶组格式或版本")
    groups = []
    for value in data["groups"]:
        if not isinstance(value, dict) or set(value) != {"name", "enzymes", "filter_mode", "query"}:
            raise ValueError("酶组字段不完整或包含未知字段")
        groups.append(EnzymeGroup(**value))
    return validate_library(groups)


def export_groups(path, groups):
    path = Path(path)
    groups = validate_library(groups)
    if path.suffix.lower() == ".json":
        content = encode_groups(groups)
    elif path.suffix.lower() == ".csv":
        stream = io.StringIO(newline="")
        writer = csv.writer(stream)
        writer.writerow(["format", "version", "group", "enzyme", "filter_mode", "query"])
        for group in groups:
            for enzyme in group.enzymes:
                writer.writerow([FORMAT, VERSION, group.name, enzyme, group.filter_mode, group.query])
        content = stream.getvalue()
    else:
        raise ValueError("酶组导出仅支持 .json 或 .csv")
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="",
                                         dir=path.parent, delete=False) as output:
            temporary = Path(output.name)
            output.write(content)
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def import_groups(path):
    path = Path(path)
    if path.stat().st_size > MAX_FILE_BYTES:
        raise ValueError("酶组文件不能超过 1 MB")
    text = path.read_text(encoding="utf-8-sig")
    if path.suffix.lower() == ".json":
        return decode_groups(text)
    if path.suffix.lower() != ".csv":
        raise ValueError("酶组导入仅支持 .json 或 .csv")
    reader = csv.DictReader(io.StringIO(text, newline=""))
    fields = ["format", "version", "group", "enzyme", "filter_mode", "query"]
    if reader.fieldnames != fields:
        raise ValueError("酶组 CSV 列名或顺序不正确")
    grouped = {}
    for row in reader:
        if (set(row) != set(fields) or any(v is None for v in row.values())
                or row["format"] != FORMAT or row["version"] != str(VERSION)):
            raise ValueError("酶组 CSV 行格式或版本不正确")
        name = row["group"]
        rules = row["filter_mode"], row["query"]
        if name not in grouped:
            grouped[name] = {"rules": rules, "enzymes": []}
        if grouped[name]["rules"] != rules:
            raise ValueError("同一酶组包含冲突的筛选规则")
        grouped[name]["enzymes"].append(row["enzyme"])
    return validate_library(EnzymeGroup(name, tuple(g["enzymes"]), *g["rules"])
                            for name, g in grouped.items())


def matches_filter(name, positions, mode="all", query=""):
    """None means not analyzed; it must never be reported as a non-cutter."""
    if query.strip().casefold() not in name.casefold():
        return False
    if mode == "all":
        return True
    if positions is None:
        return False
    if mode == "noncutting":
        return len(positions) == 0
    if mode == "unique":
        return len(positions) == 1
    if mode == "cutting":
        return len(positions) > 0
    raise ValueError("未知酶筛选模式")
