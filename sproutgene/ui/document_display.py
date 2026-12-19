"""Display-only metadata. Never replace a SeqRecord field on load or export."""
from pathlib import Path


def clean_field(value):
    text = str(value or "").strip()
    return "" if text.lower() in {"<unknown name>", "<unknown id>", "<unknown description>"} else text


def display_name(record, path=None, number=1):
    return (clean_field(record.name) or (Path(path).stem if path else "")
            or clean_field(record.id) or f"未命名序列 {number}")
