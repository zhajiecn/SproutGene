"""SproutGene — SnapGene 国产替代桌面软件 + Python SDK

Version: 0.3.0
Python API; own application code and third-party licenses apply separately.

Examples
--------
>>> import sproutgene as sg
>>> plasmid = sg.load("pET28a.gb")
>>> sites = sg.find_enzyme_sites(plasmid, ["BamHI", "XhoI"])
>>> primers = sg.design_primers(str(plasmid.seq)[:500])
>>> result = sg.align_pairwise("ATGCGT", "ATGCGGT")
"""

from __future__ import annotations

__version__ = "0.3.0"
__build__ = "2026-12-19"
__phase__ = "Phase 4 — Python SDK + LLM 辅助设计"
__license__ = "GPL-3.0-only"
__copyright_holder__ = "Jie Zha"
__author__ = "Jie Zha"
__email__ = "zhajie1@smart.org.cn"

# Resolve SDK exports on demand. Pure analysis modules should not load every
# optional scientific dependency merely to import sproutgene.core.
from importlib import import_module
from sproutgene.core.enzymes import Fragment  # lightweight return-type introspection

_SDK_EXPORTS = {'load': ('sproutgene.io', 'load'),
 'load_records': ('sproutgene.io', 'load_records'),
 'save': ('sproutgene.io', 'save'),
 'digest': ('sproutgene.core.enzymes', 'digest_sequence'),
 'Fragment': ('sproutgene.core.enzymes', 'Fragment'),
 'compatible_ends': ('sproutgene.core.enzymes', 'compatible_ends'),
 'ligate_fragments': ('sproutgene.core.cloning', 'ligate_fragments'),
 'simulate_gibson': ('sproutgene.core.cloning', 'simulate_gibson'),
 'simulate_golden_gate': ('sproutgene.core.cloning', 'simulate_golden_gate'),
 'AssemblyFragment': ('sproutgene.core.assembly_results', 'AssemblyFragment'),
 'AssemblyParameters': ('sproutgene.core.assembly_results', 'AssemblyParameters'),
 'simulate_assembly': ('sproutgene.core.assembly_results', 'simulate_assembly'),
 'design_primers': ('sproutgene.primer', 'design_primers'),
 'PrimerPair': ('sproutgene.primer', 'PrimerPair'),
 'align_pairwise': ('sproutgene.align', 'align_pairwise'),
 'Alignment': ('sproutgene.align', 'Alignment'),
 'AlignmentRequest': ('sproutgene.align', 'AlignmentRequest'),
 'AlignmentResult': ('sproutgene.align', 'AlignmentResult'),
 'AlignmentBlock': ('sproutgene.align', 'AlignmentBlock'),
 'AlignmentScoring': ('sproutgene.align', 'AlignmentScoring'),
 'AlignmentService': ('sproutgene.align', 'AlignmentService'),
 'AlignmentValidationError': ('sproutgene.align', 'AlignmentValidationError'),
 'optimize_codons': ('sproutgene.core.codon_optimization', 'optimize_codons'),
 'get_available_species': ('sproutgene.core.codon_optimization', 'get_available_species'),
 'get_codon_usage': ('sproutgene.core.codon_optimization', 'get_codon_usage'),
 'get_codon_usage_metadata': ('sproutgene.core.codon_optimization', 'get_codon_usage_metadata'),
 'export_sgene': ('sproutgene.core.sgene_format', 'export_sgene'),
 'import_sgene': ('sproutgene.core.sgene_format', 'import_sgene'),
 'import_sgene_project': ('sproutgene.core.sgene_format', 'import_sgene_project'),
 'TraceRecord': ('sproutgene.core.sanger_trace', 'TraceRecord'),
 'load_ab1_trace': ('sproutgene.core.sanger_trace', 'load_ab1_trace'),
 'reverse_complement_bases': ('sproutgene.core.sanger_trace', 'reverse_complement_bases'),
 'MafftAdapter': ('sproutgene.core.multiple_alignment', 'MafftAdapter'),
 'MafftExecutionError': ('sproutgene.core.multiple_alignment', 'MafftExecutionError'),
 'MafftOptions': ('sproutgene.core.multiple_alignment', 'MafftOptions'),
 'MafftRunMetadata': ('sproutgene.core.multiple_alignment', 'MafftRunMetadata'),
 'MafftValidationError': ('sproutgene.core.multiple_alignment', 'MafftValidationError'),
 'MSAResult': ('sproutgene.core.multiple_alignment', 'MSAResult'),
 'MSASequence': ('sproutgene.core.multiple_alignment', 'MSASequence')}


def __getattr__(name):
    target = _SDK_EXPORTS.get(name)
    if target is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    module, attribute = target
    value = getattr(import_module(module), attribute)
    globals()[name] = value
    return value


def __dir__():
    return sorted(set(globals()) | set(_SDK_EXPORTS))


# ---------------------------------------------------------------------------
# 便捷函数
# ---------------------------------------------------------------------------

def find_enzyme_sites(record, enzyme_names: list[str]) -> dict[str, list[int]]:
    """在序列中查找限制酶切位点

    Parameters
    ----------
    record : SeqRecord
        序列记录（来自 sg.load()）
    enzyme_names : list[str]
        酶名列表，如 ["EcoRI", "BamHI"]

    Returns
    -------
    dict[str, list[int]] : 酶名 → Biopython search 位置列表
        （1-based 顶链切后位置；传给 ``sg.digest`` 时无需转换）

    Examples
    --------
    >>> import sproutgene as sg
    >>> p = sg.load("plasmid.gb")
    >>> sg.find_enzyme_sites(p, ["EcoRI", "BamHI"])
    {'EcoRI': [220], 'BamHI': [22]}
    """
    from Bio.Restriction import RestrictionBatch
    batch = RestrictionBatch(enzyme_names)
    results = batch.search(record.seq)
    return {
        str(enz): [s for s in sites]
        for enz, sites in results.items() if sites
    }


def digest_plasmid(record, enzyme_names: list[str]) -> list[Fragment]:
    """对质粒进行限制酶消化

    Parameters
    ----------
    record : SeqRecord
        序列记录
    enzyme_names : list[str]
        酶名列表

    Returns
    -------
    list[Fragment]

    Examples
    --------
    >>> import sproutgene as sg
    >>> p = sg.load("plasmid.gb")
    >>> fragments = sg.digest_plasmid(p, ["EcoRI", "BamHI"])
    >>> for f in fragments:
    ...     print(f"{f.length} bp")
    """
    sites = find_enzyme_sites(record, enzyme_names)
    selected = [(name, positions) for name, positions in sites.items()]
    from sproutgene.core.enzymes import digest_sequence
    return digest_sequence(str(record.seq), len(record.seq),
                  circular=record.annotations.get("topology", "circular") != "linear",
                  selected_enzymes=selected).fragments


__all__ = [
    "load", "load_records", "save",
    "digest", "Fragment", "compatible_ends",
    "ligate_fragments", "simulate_gibson", "simulate_golden_gate",
    "AssemblyFragment", "AssemblyParameters", "simulate_assembly",
    "design_primers", "PrimerPair",
    "align_pairwise", "Alignment", "AlignmentRequest", "AlignmentResult",
    "AlignmentBlock",
    "AlignmentScoring", "AlignmentService", "AlignmentValidationError",
    "optimize_codons", "get_available_species", "get_codon_usage",
    "get_codon_usage_metadata",
    "export_sgene", "import_sgene", "import_sgene_project",
    "TraceRecord", "load_ab1_trace", "reverse_complement_bases",
    "MafftAdapter", "MafftExecutionError", "MafftOptions", "MafftRunMetadata",
    "MafftValidationError", "MSAResult", "MSASequence",
    "find_enzyme_sites", "digest_plasmid",
    "__version__", "__build__", "__phase__",
]
