"""克隆模拟引擎 — 连接、Gibson Assembly、Golden Gate

Phase 2: 片段连接模拟 + Gibson/Golden Gate 组装
"""
from sproutgene.core.enzymes import Fragment, compatible_ends


def ligate_fragments(
    fragments: list[Fragment],
    circular: bool = True,
) -> dict:
    """模拟片段连接，返回产物信息和序列

    Parameters
    ----------
    fragments : 按连接顺序排列的片段列表
    circular : True = 环状连接

    Returns
    -------
    dict: {
        "success": bool,
        "sequence": str,
        "length": int,
        "junctions": [(frag_i, frag_j, compatible), ...],
        "message": str,
    }
    """
    n = len(fragments)
    if n == 0:
        return {"success": False, "sequence": "", "length": 0,
                "junctions": [], "message": "没有选择片段"}

    if n == 1 and circular:
        # 单片段自连接
        f = fragments[0]
        compatible = compatible_ends(f, f)
        if compatible is None:
            return {
                "success": False, "sequence": "", "length": 0,
                "junctions": [(0, 0, None)],
                "message": (f"片段末端含不确定序列（Type IIS 酶 NNNN），"
                            f"无法判断自连接兼容性，请改用 Golden Gate 组装验证。"),
            }
        if not compatible:
            return {
                "success": False, "sequence": "", "length": 0,
                "junctions": [(0, 0, False)],
                "message": (f"片段末端不兼容：{f.right_overhang or '平端'} "
                            f"与 {f.left_overhang or '平端'} 无法连接"),
            }
        product_seq = f.full_seq or f.seq
        return {
            "success": True,
            "sequence": product_seq,
            "length": len(product_seq),
            "junctions": [(0, 0, True)],
            "message": f"自连接成功：环状 {len(product_seq):,} bp",
        }

    # 多片段连接：检查每对相邻末端的兼容性
    junctions = []
    all_compatible = True
    for i in range(n):
        left_frag = fragments[i]
        right_frag = fragments[(i + 1) % n]
        compat = compatible_ends(left_frag, right_frag)
        junctions.append((i, (i + 1) % n, compat))
        if not compat and (circular or i < n - 1):
            all_compatible = False

    if not all_compatible:
        bad = [(a, b) for a, b, c in junctions if not c]
        unknown = [(a, b) for a, b, c in junctions if c is None]
        if unknown:
            msg = "末端信息不完整（Type IIS 酶 NNNN），无法判断兼容性:\n" + "\n".join(
                f"  片段{a+1}右端 ↔ 片段{b+1}左端" for a, b in unknown
            )
        else:
            msg = "末端不兼容:\n" + "\n".join(
                f"  片段{a+1}右端({fragments[a].right_overhang or '平端'}) "
                f"≠ 片段{b+1}左端({fragments[b].left_overhang or '平端'})"
                for a, b in bad
            )
        return {"success": False, "sequence": "", "length": 0,
                "junctions": junctions, "message": msg}

    seq_parts = [f.full_seq or f.seq for f in fragments]
    product_seq = "".join(seq_parts)
    total_length = len(product_seq)
    junctions_str = " → ".join(
        f"F{a+1}→F{b+1}" for a, b, c in junctions
    )
    topo = "环状" if circular else "线性"
    return {
        "success": True,
        "sequence": product_seq,
        "length": total_length,
        "junctions": junctions,
        "message": (f"连接成功：{n} 个片段 → {topo} {total_length:,} bp\n"
                    f"连接顺序: {junctions_str}"),
    }


def simulate_gibson(
    fragments: list[str],  # 片段序列列表
    fragment_names: list[str] = None,
    circular: bool = True,
    overlap_limit: int = 20,
) -> dict:
    """使用 pydna 模拟 Gibson Assembly

    Parameters
    ----------
    fragments : 按组装顺序排列的片段序列
    fragment_names : 片段名称列表
    circular : 目标产物是否环状
    overlap_limit : 最小同源臂长度

    Returns
    -------
    dict: {success, sequence, length, product_count, message}
    """
    if len(fragments) < 2:
        return {"success": False, "length": 0, "product_count": 0,
                "message": "至少需要 2 个片段"}

    names = fragment_names or [f"frag_{i}" for i in range(len(fragments))]

    try:
        from pydna.dseqrecord import Dseqrecord
        from pydna.assembly2 import Assembly, assemble

        dseqs = [Dseqrecord(s, name=n, circular=False)
                 for s, n in zip(fragments, names)]

        # 第一个片段如果是环状向量，重新创建
        if circular:
            dseqs[0] = Dseqrecord(fragments[0], name=names[0], circular=True)

        asm = Assembly(dseqs, limit=overlap_limit)
        products = asm.get_circular_assemblies() if circular \
            else asm.get_linear_assemblies()

        if not products:
            return {"success": False, "length": 0, "product_count": 0,
                    "message": (f"未找到同源臂重叠 (limit={overlap_limit} bp)。"
                                f"请确认片段末端有足够的重叠区域。")}

        # 组装第一个产物
        assembled = assemble(dseqs, products[0])
        return {
            "success": True,
            "sequence": str(assembled.seq),
            "length": len(assembled),
            "product_count": len(products),
            "message": (f"Gibson Assembly 成功：{len(fragments)} 个片段 → "
                        f"{len(assembled):,} bp 环状产物 "
                        f"(共 {len(products)} 个组装方案)"),
        }
    except Exception as e:
        return {"success": False, "length": 0, "product_count": 0,
                "message": f"Gibson Assembly 失败: {e}"}


def simulate_golden_gate(
    fragments: list[str],
    fragment_names: list[str] = None,
    enzyme_name: str = "BsaI",
) -> dict:
    """模拟 Golden Gate Assembly (Type IIS 酶)

    使用 pydna 的 golden_gate_assembly 进行 Type IIS 标准化组装。

    Returns
    -------
    dict: {success, sequence, sequences, length, product_count, message}
    """
    if len(fragments) < 2:
        return {"success": False, "length": 0,
                "message": "至少需要 2 个片段"}

    names = fragment_names or [f"frag_{i}" for i in range(len(fragments))]

    try:
        from pydna.dseqrecord import Dseqrecord
        from pydna.assembly2 import golden_gate_assembly
        from Bio.Restriction import BsaI, BbsI, BsmBI
        from Bio.Seq import Seq

        enzyme_map = {"BsaI": BsaI, "BbsI": BbsI, "BsmBI": BsmBI}
        enzyme = enzyme_map.get(enzyme_name)
        if enzyme is None:
            return {"success": False, "length": 0,
                    "message": f"不支持的 Type IIS 酶: {enzyme_name}（可用: {', '.join(enzyme_map)}）"}

        # 预检：每个片段必须含所选酶的识别位点
        missing = [n for s, n in zip(fragments, names)
                   if not enzyme.search(Seq(s.upper()))]
        if missing:
            return {"success": False, "length": 0,
                    "message": (f"以下片段未检测到 {enzyme_name} 识别位点: "
                                f"{', '.join(missing)}")}

        dseqs = [Dseqrecord(s, name=n, circular=False)
                 for s, n in zip(fragments, names)]

        products = golden_gate_assembly(dseqs, [enzyme])

        if not products:
            return {"success": False, "length": 0,
                    "message": (f"Golden Gate 组装未产生产物。"
                                f"请确认片段末端含 {enzyme_name} 识别位点。")}

        sequences = [str(p.seq) for p in products]
        return {
            "success": True,
            "sequence": sequences[0],
            "sequences": sequences,
            "length": len(products[0]),
            "product_count": len(products),
            "message": (f"Golden Gate Assembly 成功：{len(fragments)} 个片段 → "
                        f"{len(products)} 个产物"),
        }
    except Exception as e:
        return {"success": False, "length": 0,
                "message": f"Golden Gate Assembly 失败: {e}"}
