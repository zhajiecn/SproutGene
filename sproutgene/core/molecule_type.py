"""Typed, non-editable records. Never attach these to the DNA command model."""

import re
from dataclasses import dataclass
from hashlib import sha256
from io import StringIO
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

SYMBOLS = dict(DNA="ACGTRYSWKMBDHVN", RNA="ACGURYSWKMBDHVN", PROTEIN="ACDEFGHIKLMNPQRSTVWYBXZJUO*")
LABELS = dict(DNA="DNA", RNA="RNA", PROTEIN="蛋白质")
UNITS = dict(DNA="bp", RNA="nt", PROTEIN="aa")
GENBANK = (".gb", ".gbk", ".gbff", ".gp", ".gpff")
READABLE = GENBANK + (".fa", ".fasta", ".faa", ".fna", ".frn")


def declared(record):
    return declared_kind(record.annotations.get("molecule_type"))


def declared_kind(value):
    raw = str(value or "").upper().strip()
    if raw in ("PROTEIN", "AA"):
        return "PROTEIN"
    if raw.endswith("RNA"):
        return "RNA"
    if raw.endswith("DNA"):
        return "DNA"
    return None


def candidates(record):
    seq = str(record.seq)
    if not seq:
        raise ValueError("记录没有序列")
    letters = set(seq.upper())
    options = [k for k, chars in SYMBOLS.items() if letters.issubset(chars)]
    if not options or not seq.isascii():
        i = next(
            i for i, c in enumerate(seq) if not c.isascii() or c.upper() not in SYMBOLS["PROTEIN"]
        )
        raise ValueError(f"第 {i + 1} 位字符 {seq[i]!r} 无效。请使用未比对的单条序列。")
    kind = declared(record)
    conflict = ""
    if kind and kind not in options:
        pos = next(i for i, c in enumerate(seq.upper()) if c not in SYMBOLS[kind])
        conflict = f"文件声明为 {kind}，第 {pos + 1} 位 {seq[pos]} 与声明冲突。\n"
    if kind in options:
        options = [kind]
    return options, conflict


def records(path):
    path = Path(path)
    raw = path.read_bytes()
    text = raw.decode("utf-8-sig")
    fmt = "genbank" if path.suffix.lower() in GENBANK else "fasta"
    if fmt == "fasta" and not text.lstrip().startswith(">"):
        raise ValueError("需要 FASTA 标题或有效的 GenBank 文件")
    result = list(SeqIO.parse(StringIO(text.lstrip() if fmt == "fasta" else text), fmt))
    if not result:
        raise ValueError("文件没有可浏览的序列记录")
    return result, sha256(raw).hexdigest()


@dataclass(frozen=True)
class Preview:
    record: SeqRecord
    kind: str
    digest: str = ""
    index: int = 0
    source: str = "粘贴"
    editable: bool = False

    def __post_init__(self):
        if self.kind not in candidates(self.record)[0]:
            raise ValueError("序列类型与内容不一致")
        if self.kind == "RNA":
            meta = self.record.annotations
            if str(meta.get("topology", "")).lower() == "circular" or re.search(
                r"\b(ds[- ]?|double[- ]stranded )rna", str(meta.get("molecule_type")), re.I
            ):
                raise ValueError("当前仅支持线性单链 RNA")

    @property
    def label(self):
        return LABELS[self.kind]

    @property
    def unit(self):
        return UNITS[self.kind]
