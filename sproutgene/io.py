"""SproutGene SDK — 文件 I/O

统一的序列文件加载和保存接口，支持 GenBank/FASTA/SnapGene/.sgene 格式。
"""
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

from Bio import SeqIO


_EXTENSION_TO_FORMAT = {
    ".gb": "genbank",
    ".gbk": "genbank",
    ".fasta": "fasta",
    ".fa": "fasta",
    ".sgene": "sgene",
}
_FORMAT_ALIASES = {
    "gb": "genbank",
    "gbk": "genbank",
    "genbank": "genbank",
    "fa": "fasta",
    "fasta": "fasta",
    "sgene": "sgene",
}


def load(filepath: str):
    """加载序列文件，自动识别格式

    Parameters
    ----------
    filepath : str
        文件路径，支持 .gb/.gbk/.fasta/.fa/.dna/.sgene

    Returns
    -------
    Bio.SeqRecord.SeqRecord

    Examples
    --------
    >>> import sproutgene as sg
    >>> plasmid = sg.load("pET28a.gb")
    >>> print(plasmid.name, len(plasmid.seq))
    """
    path = Path(filepath)
    ext = path.suffix.lower()

    if not path.exists():
        raise FileNotFoundError(f"文件不存在: {filepath}")

    if ext in (".gb", ".gbk"):
        try:
            return SeqIO.read(filepath, "genbank")
        except Exception as e:
            raise ValueError(f"GenBank 文件解析失败: {e}") from e
    elif ext in (".fasta", ".fa"):
        try:
            return SeqIO.read(filepath, "fasta")
        except Exception as e:
            raise ValueError(f"FASTA 文件解析失败: {e}") from e
    elif ext == ".dna":
        from sproutgene._vendor.snapgene_reader import snapgene_file_to_seqrecord
        try:
            return snapgene_file_to_seqrecord(filepath)
        except Exception as e:
            raise ValueError(f".dna 文件解析失败: {e}") from e
    elif ext == ".sgene":
        from sproutgene.core.sgene_format import import_sgene
        return import_sgene(filepath)
    else:
        # 尝试 genbank → fasta
        for fmt in ("genbank", "fasta"):
            try:
                return SeqIO.read(filepath, fmt)
            except Exception as e:
                last_error = e
                continue
        raise ValueError(
            f"无法解析文件格式 {ext or '(无扩展名)'}（最后一个错误: {last_error}）"
        )


def load_records(filepath: str) -> list:
    """加载多条 FASTA 或 GenBank 记录，供多序列比对等批量流程使用。"""
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"文件不存在: {filepath}")
    ext = path.suffix.lower()
    formats = (
        ("fasta",) if ext in {".fasta", ".fa"} else
        ("genbank",) if ext in {".gb", ".gbk"} else
        ("fasta", "genbank")
    )
    errors = []
    for fmt in formats:
        try:
            with path.open("rt") as stream:
                records = list(SeqIO.parse(stream, fmt))
            if records:
                return records
        except Exception as exc:
            errors.append(f"{fmt}: {exc}")
    raise ValueError(f"无法读取多记录序列文件 {filepath}（{'；'.join(errors) or '文件为空'}）")


def _resolve_save_format(filepath: str, fmt: str | None) -> str:
    """根据显式格式或扩展名取得唯一的、受支持的输出格式。"""
    suffix = Path(filepath).suffix.lower()
    extension_format = _EXTENSION_TO_FORMAT.get(suffix)
    if fmt is None:
        if extension_format:
            return extension_format
        if suffix == ".dna":
            raise ValueError("SproutGene 目前只支持读取 .dna，不能导出 SnapGene .dna 文件")
        raise ValueError(
            "无法从扩展名推断导出格式；请使用 .gb/.gbk、.fasta/.fa、.sgene，"
            "或显式指定 fmt"
        )

    resolved = _FORMAT_ALIASES.get(fmt.lower())
    if resolved is None:
        raise ValueError(f"不支持的导出格式: {fmt!r}")
    if suffix == ".dna":
        raise ValueError("SproutGene 目前只支持读取 .dna，不能导出 SnapGene .dna 文件")
    if extension_format and extension_format != resolved:
        raise ValueError(
            f"文件扩展名 {suffix} 对应 {extension_format}，与 fmt={resolved!r} 不一致"
        )
    return resolved


def _atomic_write_seqrecord(record, filepath: str, fmt: str) -> None:
    """写入临时文件后替换目标，避免中断时损坏已有序列文件。"""
    from sproutgene.core.save_control import save_stage, save_complete, save_cleanup
    save_stage("prepare")
    path = Path(filepath)
    if not path.parent.is_dir():
        raise FileNotFoundError(f"保存目录不存在: {path.parent}")
    temp_path: Path | None = None
    try:
        with NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=path.parent, prefix=f".{path.name}.",
            suffix=".tmp", delete=False,
        ) as handle:
            temp_path = Path(handle.name)
            save_stage("write")
            SeqIO.write(record, handle, fmt)
            handle.flush()
            save_stage("sync")
            os.fsync(handle.fileno())
        save_stage("commit")
        os.replace(temp_path, path)
        temp_path = None
        save_complete()
    finally:
        if temp_path is not None:
            save_cleanup()
            try:
                temp_path.unlink()
            except FileNotFoundError:
                pass


def save(record, filepath: str, fmt: str = None, project=None, design_workspace=None) -> None:
    """保存序列到文件

    Parameters
    ----------
    record : SeqRecord
        序列记录
    filepath : str
        目标文件路径
    fmt : str, optional
        格式 ("genbank" / "fasta" / "sgene")，默认从扩展名推断
    project : SequenceProject, optional
        仅用于 ``.sgene``。提供时保存当前分子版本状态，并校验其序列与
        ``record`` 一致；其他格式不会写入该项目状态。
    """
    fmt = _resolve_save_format(filepath, fmt)
    if fmt == "sgene":
        from sproutgene.core.sgene_format import export_sgene
        export_sgene(record, filepath, project=project, design_workspace=design_workspace)
    else:
        _atomic_write_seqrecord(record, filepath, fmt)
