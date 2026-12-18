"""LLM 方案执行器 — 将克隆方案转换为 SDK 调用

Phase 4: 将 LLM 生成的 JSON 方案映射到 sproutgene SDK
"""


def execute_plan(plan: dict, record, enzyme_data: list) -> dict:
    """执行 LLM 生成的克隆方案

    Parameters
    ----------
    plan : LLM 生成的方案 dict
    record : 当前质粒 SeqRecord
    enzyme_data : [(酶名, [Biopython search 位置]), ...]

    注意：Biopython search 位置是 1-based 顶链切后位置；核心消化引擎
    会把它转换为内部 0-based 边界。
    """
    enzymes = plan.get("enzymes", [])

    if not enzyme_data:
        return {
            "success": False,
            "message": "未能获取当前质粒的酶切位点数据（可能未打开文件）",
            "product_length": 0,
        }

    enzyme_positions = {}
    for name, positions in enzyme_data:
        if name in enzymes:
            enzyme_positions[name] = positions

    missing = [e for e in enzymes if e not in enzyme_positions]
    if missing:
        return {
            "success": False,
            "message": f"以下酶在当前质粒中无切点: {', '.join(missing)}",
            "product_length": 0,
        }

    if not enzyme_positions:
        return {
            "success": False,
            "message": "所选酶在当前质粒中均无切点",
            "product_length": 0,
        }

    cut_sites = []
    for enz in enzymes:
        if enz in enzyme_positions:
            cut_sites.extend(enzyme_positions[enz])

    if not cut_sites:
        return {
            "success": False,
            "message": "未找到有效的酶切位点",
            "product_length": 0,
        }

    try:
        from sproutgene.core.enzymes import digest_sequence
        seq = str(record.seq)
        selected = [(e, enzyme_positions[e]) for e in enzymes if e in enzyme_positions]

        circular = record.annotations.get("topology", "circular") != "linear"
        result = digest_sequence(seq, len(record.seq), circular=circular,
                                 selected_enzymes=selected)

        insert_est = plan.get("insert", {}).get("estimated_length", 0)
        backbone_len = (max(f.length for f in result.fragments)
                        if result.fragments else len(record.seq))

        if len(enzymes) == 2 and len(result.fragments) >= 2:
            min_frag = min(result.fragments, key=lambda f: f.length)
            backbone_len = sum(f.length for f in result.fragments) - min_frag.length
        elif len(enzymes) == 1:
            backbone_len = len(record.seq)

        product_len = backbone_len + insert_est

        lines = [
            f"克隆方法: {plan.get('method', 'restriction_ligation')}",
            f"载体: {plan.get('vector', record.name)}",
            f"酶: {', '.join(enzymes)}",
        ]
        for enz in enzymes:
            pos = enzyme_positions.get(enz, [])
            pos_str = ', '.join(str(p) for p in pos)
            lines.append(f"  {enz}: {pos_str} (Biopython 1-based search position)")

        if len(enzymes) == 2:
            lines.append(f"骨架: ~{backbone_len:,} bp")
            insert_gene = plan.get('insert', {}).get('gene', '?')
            lines.append(f"插入: {insert_gene} (~{insert_est:,} bp, AI 预估)")
            lines.append(f"产物预估: ~{product_len:,} bp（仅估算，需用实际序列验证）")

        return {
            "success": True,
            "message": "\n".join(lines),
            "product_length": product_len,
            "enzyme_positions": enzyme_positions,
            "estimate_only": True,
        }
    except Exception as e:
        return {
            "success": False,
            "message": f"方案执行失败: {e}",
            "product_length": 0,
        }
