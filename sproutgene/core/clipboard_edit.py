"""Strict DNA clipboard input; clipboard text never implies annotation provenance."""
from Bio.Seq import Seq
from sproutgene.core.sequence_editing import normalize_dna


def parse_clipboard_dna(text, *, reverse=False):
    if not isinstance(text, str):
        raise ValueError('剪贴板没有 DNA 文本')
    lines = text.strip().splitlines()
    if lines and lines[0].startswith('>'):
        if any(line.lstrip().startswith('>') for line in lines[1:]):
            raise ValueError('剪贴板含多条 FASTA，请只提供一条 DNA 序列')
        text = '\n'.join(lines[1:])
    try:
        sequence = normalize_dna(text)
    except ValueError as exc:
        raise ValueError(f'剪贴板只接受 A/C/G/T 或单条 FASTA：{exc}') from exc
    return str(Seq(sequence).reverse_complement()) if reverse else sequence
