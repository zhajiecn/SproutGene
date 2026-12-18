"""SproutGene SDK — 引物设计

通过标准输入／输出调用独立的本地 Primer3 程序。
"""
from dataclasses import dataclass, field


@dataclass
class PrimerPair:
    """引物对"""

    forward_seq: str
    reverse_seq: str
    forward_tm: float
    reverse_tm: float
    forward_gc: float
    reverse_gc: float
    product_size: int
    penalty: float
    provenance: dict | None = field(default=None, compare=False)

    def __repr__(self):
        return (f"PrimerPair(F={self.forward_seq} Tm={self.forward_tm:.1f}, "
                f"R={self.reverse_seq} Tm={self.reverse_tm:.1f}, "
                f"product={self.product_size}bp, penalty={self.penalty:.1f})")


def design_primers(
    template: str,
    product_min: int = 100,
    product_max: int = 500,
    num_return: int = 3,
    tm_min: float = 55.0,
    tm_opt: float = 60.0,
    tm_max: float = 65.0,
    gc_min: float = 40.0,
    gc_max: float = 65.0,
    primer_opt_size: int = 20,
    *, engine_config=None, cancellation_token=None, timeout_seconds: float = 120.0,
) -> list[PrimerPair]:
    """为目标序列设计 PCR 引物

    Parameters
    ----------
    template : str
        模板序列 (5'→3')
    product_min / product_max : int
        产物长度范围 (bp)
    num_return : int
        返回引物对数量
    tm_min / tm_opt / tm_max : float
        Tm 范围 (°C)
    gc_min / gc_max : float
        GC 含量范围 (%)
    primer_opt_size : int
        最优引物长度 (bp)

    Returns
    -------
    list[PrimerPair]

    Examples
    --------
    >>> import sproutgene as sg
    >>> primers = sg.design_primers("ATGGTG...GGATGA", product_min=200, product_max=500)
    >>> for p in primers:
    ...     print(p)
    """
    from sproutgene.core.primer3_service import build_design_request, design
    request = build_design_request(template, profile="sdk", product_min=product_min,
        product_max=product_max, num_return=num_return, tm_min=tm_min, tm_opt=tm_opt,
        tm_max=tm_max, gc_min=gc_min, gc_max=gc_max, primer_opt_size=primer_opt_size)
    result = design(request, engine_config, cancellation_token, timeout_seconds=timeout_seconds)
    results = result.raw
    num = results["PRIMER_PAIR_NUM_RETURNED"]

    pairs = []
    for i in range(min(num, num_return)):
        pairs.append(PrimerPair(
            forward_seq=results.get(f"PRIMER_LEFT_{i}_SEQUENCE", ""),
            reverse_seq=results.get(f"PRIMER_RIGHT_{i}_SEQUENCE", ""),
            forward_tm=results.get(f"PRIMER_LEFT_{i}_TM", 0),
            reverse_tm=results.get(f"PRIMER_RIGHT_{i}_TM", 0),
            forward_gc=results.get(f"PRIMER_LEFT_{i}_GC_PERCENT", 0),
            reverse_gc=results.get(f"PRIMER_RIGHT_{i}_GC_PERCENT", 0),
            product_size=results.get(f"PRIMER_PAIR_{i}_PRODUCT_SIZE", 0),
            penalty=results[f"PRIMER_PAIR_{i}_PENALTY"],
            provenance={**result.provenance, "candidate_index": i,
                        "forward_binding": results[f"PRIMER_LEFT_{i}"],
                        "reverse_binding": results[f"PRIMER_RIGHT_{i}"]},
        ))
    return pairs
