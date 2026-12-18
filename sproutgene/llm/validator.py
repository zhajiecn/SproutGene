"""LLM 方案验证器 — 本地验证克隆方案的可行性

Phase 4: 确保 LLM 生成的方案在生物学上合理
"""


def validate_plan(plan: dict, plasmid_context: dict) -> tuple[str, list[str]]:
    """验证 LLM 生成的克隆方案

    Parameters
    ----------
    plan : LLM 生成的方案 dict
    plasmid_context : 当前质粒上下文

    Returns
    -------
    (status, issues) :
        status 为 "valid" / "warning" / "invalid"；
        issues 为对应的提示列表。
    """
    issues = []
    severity = 0  # valid=0, warning=1, invalid=2；只能向更严重状态提升

    def add_issue(message: str, level: int):
        nonlocal severity
        issues.append(message)
        severity = max(severity, level)

    # 1. 检查必要字段
    required = ["method", "enzymes", "insert"]
    for key in required:
        if key not in plan:
            return "invalid", [f"缺少必要字段: {key}"]

    # 2. 检查方法
    valid_methods = {"restriction_ligation", "gibson_assembly", "golden_gate"}
    if plan["method"] not in valid_methods:
        add_issue(f"未知克隆方法: {plan['method']}；未执行该方案", 2)

    # 3. 检查酶
    available_enzymes = set()
    if "enzymes_summary" in plasmid_context:
        for line in plasmid_context["enzymes_summary"].split("\n"):
            parts = line.strip().split()
            if parts:
                # 主窗口格式为 "BamHI: 23"，去掉冒号
                available_enzymes.add(parts[0].rstrip(":"))

    for enz in plan.get("enzymes", []):
        if enz not in available_enzymes and available_enzymes:
            add_issue(f"酶 {enz} 不在当前质粒的可用酶列表中", 2)

    # 4. 检查酶数量
    enzymes = plan.get("enzymes", [])
    if plan["method"] == "restriction_ligation":
        if len(enzymes) == 0:
            add_issue("限制酶切连接需要至少 1 种酶", 2)
        elif len(enzymes) > 2:
            add_issue(f"限制酶切连接通常使用 1-2 种酶，指定了 {len(enzymes)} 种", 1)
    elif plan["method"] == "golden_gate" and not enzymes:
        add_issue("Golden Gate 需要至少 1 种 Type IIS 限制酶", 2)

    # 5. 检查插入片段
    insert = plan.get("insert", {})
    if "gene" not in insert:
        add_issue("插入片段缺少基因名（仅提示）", 1)
    if insert.get("estimated_length", 0) < 1:
        add_issue("插入片段长度未指定或为 0", 2)

    if not isinstance(insert.get("sequence"), str) or not insert.get("sequence"):
        add_issue("未提供插入片段实际序列；结果只能作为长度估算，未完成生物学可行性验证", 1)

    return ("valid", "warning", "invalid")[severity], issues
