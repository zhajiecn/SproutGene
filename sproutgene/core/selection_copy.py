"""坐标选区、方向明确的 DNA 复制及按注释/阅读框翻译。"""
from __future__ import annotations

from dataclasses import dataclass
import warnings

from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqFeature import ExactPosition

@dataclass(frozen=True)
class SequenceSelection:
    """环形质粒上的连续选区。

    ``end`` 使用可大于 ``sequence_length`` 的展开坐标表达跨原点选区。
    这样渲染、复制和下游工具能共享同一份 5'→3' 语义，而不必由各界面
    自行拼接第二段。
    """

    start: int
    end: int
    sequence_length: int
    sequence: str

    def __post_init__(self):
        if self.sequence_length <= 0:
            raise ValueError("序列长度必须大于 0")
        if len(self.sequence) < self.sequence_length:
            raise ValueError("选区序列长度不足")
        if not 0 <= self.start < self.sequence_length:
            raise ValueError("选区起点超出序列范围")

        end = self.end
        if end <= self.start:
            end += self.sequence_length
        if end > self.start + self.sequence_length:
            raise ValueError("选区长度不能超过完整环形序列")
        if end == self.start:
            raise ValueError("选区不能为空")
        object.__setattr__(self, "end", end)

    @property
    def length(self) -> int:
        return self.end - self.start

    @property
    def crosses_origin(self) -> bool:
        return self.end > self.sequence_length

    @property
    def ranges(self) -> tuple[tuple[int, int], ...]:
        """选区的物理 0-based 半开区间，按 5'→3' 顺序返回。"""
        if not self.crosses_origin:
            return ((self.start, self.end),)
        return (
            (self.start, self.sequence_length),
            (0, self.end - self.sequence_length),
        )

    @property
    def sequence_5_to_3(self) -> str:
        """从选区起点到终点的环形 5'→3' DNA 序列。"""
        return "".join(self.sequence[start:end] for start, end in self.ranges)

    @property
    def coordinate_preview(self) -> str:
        """面向用户的 1-based 坐标说明。"""
        if not self.crosses_origin:
            return f"{self.start + 1:,}–{self.end:,}"
        return (
            f"{self.start + 1:,}–{self.sequence_length:,} + "
            f"1–{self.end - self.sequence_length:,}（跨越原点）"
        )

def selection_from_coordinates(sequence: str, start1: int, end1: int,
                               *, circular: bool) -> SequenceSelection:
    """界面坐标为 1-based 闭区间；起止相同表示一个碱基。"""
    n = len(sequence)
    if any(type(value) is not int or not 1 <= value <= n for value in (start1, end1)):
        raise ValueError(f"起止坐标必须为 1–{n:,} 的整数")
    if start1 > end1 and not circular:
        raise ValueError("线性序列的起点不能大于终点")
    return SequenceSelection(start1 - 1, end1 + (n if start1 > end1 else 0), n, sequence)


def dna_copy_text(selection: SequenceSelection, *, reverse: bool = False,
                  with_coordinates: bool = False, width: int = 60) -> str:
    """带坐标文本逐物理片段分行，反向互补按递减坐标书写，均为 5′→3′。"""
    if width <= 0:
        raise ValueError("行宽必须大于零")
    sequence = selection.sequence_5_to_3
    if not with_coordinates:
        return str(Seq(sequence).reverse_complement()) if reverse else sequence
    direction = "反向互补" if reverse else "正向"
    lines = [f"{direction} 5′→3′ | {selection.coordinate_preview} | {selection.length:,} bp"]
    for start, end in (reversed(selection.ranges) if reverse else selection.ranges):
        part = selection.sequence[start:end]
        if reverse:
            part = str(Seq(part).reverse_complement())
        for i in range(0, len(part), width):
            chunk = part[i:i + width]
            first = end - i if reverse else start + i + 1
            last = first - len(chunk) + 1 if reverse else first + len(chunk) - 1
            lines.append(f"{first}  {chunk}  {last}")
    return "\n".join(lines)


@dataclass(frozen=True)
class TranslationResult:
    amino_acids: str
    description: str
    table: int
    skipped_bases: int
    trailing_bases: int
    notices: tuple[str, ...] = ()


def _translate(sequence: str, offset: int, table: int, description: str) -> TranslationResult:
    if table not in CodonTable.unambiguous_dna_by_id:
        raise ValueError(f"不支持遗传密码表 {table}")
    sequence = sequence.upper().replace("U", "T")
    if set(sequence) - set("ACGTRYSWKMBDHVN"):
        raise ValueError("翻译只支持 DNA/RNA 的 IUPAC 碱基，不支持缺口或其他字符")
    coding = sequence[offset:]
    trailing = len(coding) % 3
    coding = coding[:len(coding) - trailing] if trailing else coding
    if not coding:
        raise ValueError("当前阅读框没有完整密码子（至少需要 3 个碱基）")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        peptide = str(Seq(coding).translate(table=table, to_stop=False))
    notices = [str(w.message) for w in caught]
    if offset:
        notices.append(f"5′ 端跳过 {offset} 个碱基")
    if trailing:
        notices.append(f"3′ 端 {trailing} 个碱基不足一个密码子，未翻译")
    return TranslationResult(peptide, description, table, offset, trailing, tuple(notices))


def translate_selection(selection: SequenceSelection, frame: int = 1,
                        table: int = 1) -> TranslationResult:
    """±1/2/3 相对于所选拼接序列的各自 5′ 端，而非全分子原点。"""
    if frame not in (-3, -2, -1, 1, 2, 3):
        raise ValueError("阅读框必须为 +1/+2/+3/-1/-2/-3")
    sequence = selection.sequence_5_to_3
    if frame < 0:
        sequence = str(Seq(sequence).reverse_complement())
    return _translate(sequence, abs(frame) - 1, table,
                      f"选区 {selection.coordinate_preview}；阅读框 {frame:+d}（相对选区 5′ 端）")


def _qualifier_int(feature, key: str, default: int) -> int:
    value = feature.qualifiers.get(key, [default])
    if isinstance(value, (list, tuple)):
        if len(value) != 1:
            raise ValueError(f"{key} 必须包含一个值")
        value = value[0]
    try:
        return int(value)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"{key} 必须是整数") from exc


def translate_cds(sequence: str, feature) -> TranslationResult:
    """提取整个 CDS，保留分段顺序及负链语义；不使用包络区间。"""
    if feature.type != "CDS" or feature.location is None:
        raise ValueError("请选择带有有效位置的 CDS 特征")
    if feature.qualifiers.get("sgene_edit_status") == ["stale"]:
        raise ValueError("此 CDS 在序列插删后已失效，请复核注释和阅读框；可另用选区翻译预览")
    if feature.location.strand not in (1, -1):
        raise ValueError("CDS 链方向不明确或混合，无法可靠翻译")
    if getattr(feature.location, "operator", "join") != "join":
        raise ValueError("首版只支持 join 类型的分段 CDS")
    for part in feature.location.parts:
        if part.ref or part.ref_db:
            raise ValueError("远程 CDS 需要外部参考序列，暂不支持")
        if not isinstance(part.start, ExactPosition) or not isinstance(part.end, ExactPosition):
            raise ValueError("CDS 含不确定坐标，需核对完整阅读框后再翻译")
        if not 0 <= int(part.start) < int(part.end) <= len(sequence):
            raise ValueError("CDS 坐标超出当前序列范围")
    if any(key in feature.qualifiers for key in ("transl_except", "exception", "ribosomal_slippage")):
        raise ValueError("此 CDS 含特殊翻译/移码注释，首版不能可靠处理")
    codon_start = _qualifier_int(feature, "codon_start", 1)
    if codon_start not in (1, 2, 3):
        raise ValueError("codon_start 必须是 1、2 或 3")
    table = _qualifier_int(feature, "transl_table", 1)
    extracted = str(feature.extract(Seq(sequence)))
    result = _translate(extracted, codon_start - 1, table,
                        f"完整 CDS；链 {'+' if feature.location.strand == 1 else '−'}；"
                        f"{len(feature.location.parts)} 段；codon_start={codon_start}")
    notices = list(result.notices)
    peptide = result.amino_acids
    # 通过完整 CDS 检查时识别可替代起始密码子，仍保留末端 *。
    try:
        with warnings.catch_warnings(record=True) as caught:
            complete = str(Seq(extracted[codon_start - 1:]).translate(table=table, cds=True))
        peptide = complete + "*"
        notices.extend(str(w.message) for w in caught)
    except (ValueError, CodonTable.TranslationError):
        notices.append("未通过完整 CDS 检查；结果为注释阅读框的密码子翻译，不能确认完整蛋白")
    if "pseudo" in feature.qualifiers or "pseudogene" in feature.qualifiers:
        notices.append("该 CDS 标为假基因；计算翻译不能证明其表达")
    annotated = feature.qualifiers.get("translation")
    if annotated:
        annotated = annotated[0] if isinstance(annotated, (list, tuple)) else annotated
        if "".join(str(annotated).split()).rstrip("*") != peptide.rstrip("*"):
            notices.append("计算结果与已有 translation 注释不一致，请核对原始注释")
    return TranslationResult(peptide, result.description, table, result.skipped_bases,
                             result.trailing_bases, tuple(notices))
