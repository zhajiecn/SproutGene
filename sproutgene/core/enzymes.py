"""限制酶消化模拟引擎

Phase 2: 酶切位点分析、片段生成、末端类型判断
"""
from dataclasses import dataclass, field
from Bio.Seq import Seq


# 常用限制酶及其识别位点（供图谱/序列视图绘制识别位点范围）
COMMON_ENZYMES = [
    ("BamHI", "GGATCC"),
    ("EcoRI", "GAATTC"),
    ("HindIII", "AAGCTT"),
    ("XhoI", "CTCGAG"),
    ("NdeI", "CATATG"),
    ("NcoI", "CCATGG"),
    ("NotI", "GCGGCCGC"),
    ("XbaI", "TCTAGA"),
    ("SacI", "GAGCTC"),
    ("KpnI", "GGTACC"),
    ("PstI", "CTGCAG"),
    ("SalI", "GTCGAC"),
    ("SmaI", "CCCGGG"),
    ("BglII", "AGATCT"),
    ("NheI", "GCTAGC"),
    ("SpeI", "ACTAGT"),
    ("BstBI", "TTCGAA"),
    ("ClaI", "ATCGAT"),
    ("ApaI", "GGGCCC"),
    ("AgeI", "ACCGGT"),
    ("BsaI", "GGTCTC"),
    ("BbsI", "GAAGAC"),
    ("BsmBI", "CGTCTC"),
]


@dataclass
class Fragment:
    """酶切片段"""

    start: int           # 片段起始边界（0-based；环状质粒中可能 start > end）
    end: int             # 片段终止边界（0-based、半开区间）
    length: int          # 片段长度 (bp)
    seq: str             # 片段序列 (前 60 bp)
    gc_content: float    # GC 百分比
    full_seq: str = ""   # 片段完整序列

    left_enzyme: str = ""     # 左侧切点酶名
    right_enzyme: str = ""    # 右侧切点酶名
    left_overhang: str = ""   # 左侧黏性末端序列 (平端为空)
    right_overhang: str = ""  # 右侧黏性末端序列
    left_end_type: str = ""   # "5' overhang" / "3' overhang" / "blunt"
    right_end_type: str = ""


@dataclass
class DigestionResult:
    """酶切结果"""

    enzymes: list            # 使用的酶 [(name, positions, enzyme_obj)]
    fragments: list[Fragment] = field(default_factory=list)
    total_length: int = 0
    fragment_count: int = 0


@dataclass
class CutSiteInfo:
    """精确酶切位点信息（供图谱/序列视图绘制识别位点与切点细节）"""

    name: str                 # 酶名
    search_pos: int           # Biopython search 输出（1-based 的 3' 片段首碱基）
    site_start: int           # 识别位点起点（0-based）
    site_end: int             # 识别位点终点（0-based，开区间；可 > seq_length 表示跨零）
    fcut: int                 # 顶部链切点边界（0-based）
    rcut: int                 # 底部链切点边界（0-based）
    site_length: int          # 识别位点长度
    strand: int = 1           # 识别位点在正链上的方向（+1 / -1）


_CUT_OFFSET_CACHE: dict[str, tuple] = {}


def _cut_offsets(name: str) -> tuple[int, int, int]:
    """获取酶的 (fst5, fst3, site_length)（结果缓存）"""
    if name not in _CUT_OFFSET_CACHE:
        try:
            from Bio.Restriction import RestrictionBatch
            batch = RestrictionBatch([name])
            enz = next(iter(batch))
            fst5 = getattr(enz, "fst5", None)
            fst3 = getattr(enz, "fst3", None)
            site_len = len(str(enz.site))
            if fst5 is None or fst3 is None:
                fst5 = site_len // 2
                fst3 = -(site_len - site_len // 2)
        except Exception:
            fst5, fst3, site_len = 3, -3, 6
        _CUT_OFFSET_CACHE[name] = (fst5, fst3, site_len)
    return _CUT_OFFSET_CACHE[name]


def _circular_slice(sequence: str, start: int, length: int) -> str:
    """返回可跨越原点的固定长度片段。"""
    if not sequence or length <= 0:
        return ""
    start %= len(sequence)
    doubled = sequence.upper() * (2 + (start + length - 1) // len(sequence))
    return doubled[start:start + length]


def _site_geometry(name: str, search_pos: int, seq_length: int,
                   sequence: str | None = None) -> tuple[int, int, int, int]:
    """由 Biopython 的 search 结果得到位点边界和方向。

    ``search_pos`` 是 Biopython 的 1-based 顶链切后位置。对非回文
    Type IIS 酶，仅靠该位置无法判断识别序列方向，因此在提供序列时用
    实际识别序列消歧；未提供序列时保留正向推断以兼容旧调用。
    """
    fst5, fst3, site_len = _cut_offsets(name)
    fcut = (int(search_pos) - 1) % seq_length
    site_start = (fcut - fst5) % seq_length
    strand = 1

    if sequence:
        try:
            from Bio.Restriction import RestrictionBatch
            from Bio.Seq import Seq
            enzyme = next(iter(RestrictionBatch([name])))
            site = str(enzyme.site).upper()
            reverse_start = (fcut + fst3) % seq_length
            if _circular_slice(sequence, reverse_start, site_len) == str(Seq(site).reverse_complement()):
                site_start = reverse_start
                strand = -1
            elif _circular_slice(sequence, site_start, site_len) != site:
                # 对未知酶或不完整序列，保留可预测的正向回退值。
                site_start = (fcut - fst5) % seq_length
        except Exception:
            pass

    try:
        from Bio.Restriction import RestrictionBatch
        enzyme = next(iter(RestrictionBatch([name])))
        # Biopython ovhg 的符号定义正好表达两条链切点的边界差。
        rcut = (fcut - int(enzyme.ovhg)) % seq_length
    except Exception:
        rcut = (fcut + (site_len - abs(fst3) - fst5)) % seq_length
    return site_start, fcut, rcut, strand


def describe_cut_sites(enzyme_data: list, seq_length: int,
                       sequence: str | None = None) -> list[CutSiteInfo]:
    """把 [(酶名, [search_pos])] 展开为精确切点信息。

    Biopython search 返回"1-based 的 3' 片段首碱基"（即切点后第一个碱基），
    这里统一换算为 0-based 坐标：fcut = search_pos - 1。
    """
    infos: list[CutSiteInfo] = []
    if seq_length <= 0:
        return infos
    for name, positions in enzyme_data:
        _, _, site_len = _cut_offsets(name)
        for p in positions:
            site_start, fcut, rcut, strand = _site_geometry(
                name, p, seq_length, sequence,
            )
            site_end = site_start + site_len
            infos.append(CutSiteInfo(
                name=name,
                search_pos=int(p),
                site_start=site_start,
                site_end=site_end,
                fcut=fcut,
                rcut=rcut,
                site_length=site_len,
                strand=strand,
            ))
    return infos


def digest_sequence(
    seq: str,
    seq_length: int,
    circular: bool,
    selected_enzymes: list,  # [(name, [positions])]
) -> DigestionResult:
    """模拟限制酶消化，返回片段列表

    Parameters
    ----------
    seq : 完整序列字符串
    seq_length : 序列总长度
    circular : 是否为环状质粒
    selected_enzymes : 选中的酶列表，每项 (name, [positions])

    注意：positions 为 Biopython search 输出（1-based 的 3' 片段首碱基），
    函数内部会转换为 0-based 切点边界（pos - 1）。

    Returns
    -------
    DigestionResult 包含所有片段信息
    """
    from Bio.Restriction import RestrictionBatch

    if seq_length <= 0:
        return DigestionResult(
            enzymes=selected_enzymes, fragments=[], total_length=0, fragment_count=0,
        )
    if len(seq) < seq_length:
        raise ValueError("seq_length 不能大于实际序列长度")
    seq = seq[:seq_length]

    # 收集所有酶切位置及酶对象。输入为 Biopython search 的 1-based
    # 顶链切后位置，内部统一为 0-based 边界。
    all_cuts: list[tuple[int, object]] = []
    enzyme_objs: dict[str, object] = {}
    try:
        batch = RestrictionBatch([name for name, _ in selected_enzymes])
        for enz in batch:
            enzyme_objs[str(enz)] = enz
    except Exception:
        batch = None

    for name, positions in selected_enzymes:
        for pos in positions:
            cut = int(pos) - 1
            if circular:
                cut %= seq_length
            elif not 0 <= cut <= seq_length:
                raise ValueError(f"线性序列切点超出范围: {name} @ {pos}")
            all_cuts.append((cut, name))

    if not all_cuts:
        return DigestionResult(
            enzymes=selected_enzymes,
            fragments=[],
            total_length=seq_length,
            fragment_count=0,
        )

    # 同一物理边界只切一次；保留第一个酶名用于末端标注。
    cuts_by_position: dict[int, str] = {}
    for cut, name in all_cuts:
        cuts_by_position.setdefault(cut, name)
    all_cuts = sorted(cuts_by_position.items())

    # 计算片段
    fragments = []
    if circular:
        intervals = []
        for i, (cut_pos, right_name) in enumerate(all_cuts):
            prev_cut, left_name = all_cuts[i - 1]
            intervals.append((prev_cut, cut_pos, left_name, right_name))
    else:
        # 线性 DNA 的天然末端不是酶切点。边界 0 和 seq_length 将每个
        # 内部切点拆成相邻、无重叠的半开区间。
        internal = [(cut, name) for cut, name in all_cuts if 0 < cut < seq_length]
        boundaries = [(0, "")] + internal + [(seq_length, "")]
        intervals = [
            (left_pos, right_pos, left_name, right_name)
            for (left_pos, left_name), (right_pos, right_name)
            in zip(boundaries, boundaries[1:])
            if right_pos > left_pos
        ]

    for frag_start, frag_end, left_enzyme_name, right_enzyme_name in intervals:
        if circular and frag_end <= frag_start:
            frag_len = seq_length - frag_start + frag_end
            frag_seq = seq[frag_start:] + seq[:frag_end]
        else:
            frag_len = frag_end - frag_start
            frag_seq = seq[frag_start:frag_end]

        # 末端类型
        left_enz = enzyme_objs.get(left_enzyme_name)
        right_enz = enzyme_objs.get(right_enzyme_name)

        left_type, left_ovhg = _end_type(left_enz)
        right_type, right_ovhg = _end_type(right_enz)

        # GC 含量
        gc = _calc_gc(frag_seq)

        fragments.append(Fragment(
            start=frag_start,
            end=frag_end,
            length=frag_len,
            seq=frag_seq[:60],
            full_seq=frag_seq,
            gc_content=gc,
            left_enzyme=left_enzyme_name,
            right_enzyme=right_enzyme_name,
            left_overhang=left_ovhg,
            right_overhang=right_ovhg,
            left_end_type=left_type,
            right_end_type=right_type,
        ))

    return DigestionResult(
        enzymes=selected_enzymes,
        fragments=fragments,
        total_length=seq_length,
        fragment_count=len(fragments),
    )


def _end_type(enz) -> tuple[str, str]:
    """判断酶切产生的末端类型"""
    if enz is None:
        return "blunt", ""
    if enz.is_blunt():
        return "blunt", ""
    ovhg = enz.ovhg  # 负值 = 5' overhang, 正值 = 3' overhang
    seq = str(enz.ovhgseq) if enz.ovhgseq else ""

    if ovhg < 0:
        return "5' overhang", seq
    elif ovhg > 0:
        return "3' overhang", seq
    return "blunt", ""


def _calc_gc(seq_str: str) -> float:
    if not seq_str:
        return 0.0
    gc = seq_str.count("G") + seq_str.count("C") + \
         seq_str.count("g") + seq_str.count("c")
    return gc / len(seq_str) * 100


def compatible_ends(frag1_right: Fragment, frag2_left: Fragment):
    """判断两个片段末端是否兼容（用于连接模拟）

    返回 True / False；当末端序列含不确定碱基（如 Type IIS 酶的 NNNN）
    时返回 None，表示“无法判断”，调用方不应将其视为兼容。
    """
    r = frag1_right.right_overhang.upper()
    l = frag2_left.left_overhang.upper()
    if not r and not l:
        return True  # 两个平端兼容
    if r and l:
        if "N" in r or "N" in l:
            return None  # Type IIS 等未定义末端，无法判断
        from Bio.Seq import Seq
        r_rc = str(Seq(r).reverse_complement())
        return r_rc == l
    return False
