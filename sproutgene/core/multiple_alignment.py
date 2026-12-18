"""MAFFT 多序列比对的可复现适配层。"""
from __future__ import annotations

from dataclasses import dataclass, field
from hashlib import sha256
from io import StringIO
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import monotonic
from typing import Iterable, Literal, Sequence

from Bio import AlignIO, SeqIO
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from sproutgene.core.external_tools import ExternalToolError, ExternalToolRunner
from sproutgene.core.tasks import CancellationToken


AlignmentExportFormat = Literal["fasta", "clustal"]


class MafftValidationError(ValueError):
    """输入记录或 MAFFT 参数不满足稳定结果契约。"""


class MafftExecutionError(ExternalToolError):
    """带输入摘要的 MAFFT 运行错误，便于定位而不保存原始序列。"""

    def __init__(self, message: str, *, input_sha256: str):
        self.input_sha256 = input_sha256
        super().__init__(f"{message}（输入摘要: {input_sha256[:16]}）")


@dataclass(frozen=True)
class MafftOptions:
    strategy: Literal["auto", "globalpair", "localpair", "genafpair"] = "auto"
    thread_count: int | None = None
    timeout_seconds: float | None = None
    extra_arguments: tuple[str, ...] = ()

    def arguments(self) -> tuple[str, ...]:
        strategy_arguments = {
            "auto": ("--auto",),
            "globalpair": ("--globalpair", "--maxiterate", "1000"),
            "localpair": ("--localpair", "--maxiterate", "1000"),
            "genafpair": ("--genafpair", "--maxiterate", "1000"),
        }
        if self.strategy not in strategy_arguments:
            raise MafftValidationError("strategy 必须为 auto、globalpair、localpair 或 genafpair")
        if self.thread_count is not None and (
            not isinstance(self.thread_count, int) or isinstance(self.thread_count, bool) or self.thread_count <= 0
        ):
            raise MafftValidationError("thread_count 必须为正整数或 None")
        if self.timeout_seconds is not None and self.timeout_seconds <= 0:
            raise MafftValidationError("timeout_seconds 必须为正数或 None")
        if any(not isinstance(argument, str) or not argument for argument in self.extra_arguments):
            raise MafftValidationError("extra_arguments 必须是非空字符串元组")
        threads = () if self.thread_count is None else ("--thread", str(self.thread_count))
        return (*strategy_arguments[self.strategy], *threads, *self.extra_arguments)


@dataclass(frozen=True)
class MSASequence:
    id: str
    aligned_sequence: str
    description: str = ""

    @property
    def ungapped_sequence(self) -> str:
        return self.aligned_sequence.replace("-", "")


@dataclass(frozen=True)
class MafftRunMetadata:
    executable: str
    version: str
    arguments: tuple[str, ...]
    input_sha256: str
    output_sha256: str
    elapsed_seconds: float


@dataclass(frozen=True)
class MSAResult:
    records: tuple[MSASequence, ...]
    metadata: MafftRunMetadata
    source_lengths: dict[str, int] = field(default_factory=dict)

    @property
    def alignment_length(self) -> int:
        return len(self.records[0].aligned_sequence) if self.records else 0

    def to_seqrecords(self) -> list[SeqRecord]:
        return [
            SeqRecord(Seq(record.aligned_sequence), id=record.id, description=record.description)
            for record in self.records
        ]

    def export(self, filepath: str | Path, fmt: AlignmentExportFormat = "fasta") -> None:
        if fmt not in {"fasta", "clustal"}:
            raise ValueError("fmt 必须为 fasta 或 clustal")
        target = Path(filepath)
        if not target.parent.is_dir():
            raise FileNotFoundError(f"导出目录不存在: {target.parent}")
        temporary: Path | None = None
        try:
            with NamedTemporaryFile(
                mode="w", encoding="utf-8", dir=target.parent,
                prefix=f".{target.name}.", suffix=".tmp", delete=False,
            ) as handle:
                temporary = Path(handle.name)
                if fmt == "fasta":
                    SeqIO.write(self.to_seqrecords(), handle, "fasta")
                else:
                    alignment = MultipleSeqAlignment(self.to_seqrecords())
                    AlignIO.write([alignment], handle, "clustal")
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(temporary, target)
            temporary = None
        finally:
            if temporary is not None:
                try:
                    temporary.unlink()
                except FileNotFoundError:
                    pass

    def provenance(self) -> dict:
        """返回不含原始序列的可复现运行信息。"""
        return {
            "schema_version": 1,
            "engine": "mafft",
            "executable": self.metadata.executable,
            "version": self.metadata.version,
            "arguments": list(self.metadata.arguments),
            "input_sha256": self.metadata.input_sha256,
            "output_sha256": self.metadata.output_sha256,
            "elapsed_seconds": self.metadata.elapsed_seconds,
            "records": [
                {"id": record.id, "source_length": self.source_lengths.get(record.id)}
                for record in self.records
            ],
        }

    def export_provenance(self, filepath: str | Path) -> None:
        """原子写入比对参数、工具版本和输入/输出摘要。"""
        target = Path(filepath)
        if not target.parent.is_dir():
            raise FileNotFoundError(f"导出目录不存在: {target.parent}")
        temporary: Path | None = None
        try:
            with NamedTemporaryFile(
                mode="w", encoding="utf-8", dir=target.parent,
                prefix=f".{target.name}.", suffix=".tmp", delete=False,
            ) as handle:
                temporary = Path(handle.name)
                json.dump(self.provenance(), handle, ensure_ascii=False, indent=2, sort_keys=True)
                handle.write("\n")
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(temporary, target)
            temporary = None
        finally:
            if temporary is not None:
                try:
                    temporary.unlink()
                except FileNotFoundError:
                    pass


class MafftAdapter:
    """用稳定 FASTA 输入调用系统 MAFFT，并验证返回的每一行。"""

    def __init__(
        self,
        executable: str | Path = "mafft",
        *,
        executable_arguments: Sequence[str] = (),
        options: MafftOptions | None = None,
    ):
        self.executable = str(executable)
        self.executable_arguments = tuple(str(argument) for argument in executable_arguments)
        self.options = options or MafftOptions()
        self._runner = ExternalToolRunner(self.executable)

    def version(self, cancellation_token: CancellationToken | None = None) -> str:
        result = self._runner.run(
            (*self.executable_arguments, "--version"),
            timeout_seconds=self.options.timeout_seconds,
            cancellation_token=cancellation_token,
        )
        output = (result.stdout.strip() or result.stderr.strip()).splitlines()
        return output[0] if output else "MAFFT（版本信息为空）"

    def align(
        self,
        records: Iterable[SeqRecord],
        cancellation_token: CancellationToken | None = None,
    ) -> MSAResult:
        source = _normalise_records(records)
        input_fasta = _records_as_fasta(source)
        input_sha256 = sha256(input_fasta.encode("ascii")).hexdigest()
        started = monotonic()
        try:
            version = self.version(cancellation_token)
            with TemporaryDirectory(prefix="sproutgene-mafft-") as temporary_directory:
                input_path = Path(temporary_directory) / "input.fasta"
                input_path.write_text(input_fasta, encoding="ascii")
                arguments = (
                    *self.executable_arguments,
                    *self.options.arguments(),
                    "--inputorder",
                    str(input_path),
                )
                run = self._runner.run(
                    arguments,
                    cwd=temporary_directory,
                    timeout_seconds=self.options.timeout_seconds,
                    cancellation_token=cancellation_token,
                )
        except ExternalToolError as exc:
            raise MafftExecutionError(str(exc), input_sha256=input_sha256) from exc

        aligned = list(SeqIO.parse(StringIO(run.stdout), "fasta"))
        _validate_output(source, aligned)
        output_sha256 = sha256(run.stdout.encode("utf-8")).hexdigest()
        original = {record.id: record for record in source}
        return MSAResult(
            records=tuple(
                MSASequence(
                    id=record.id,
                    aligned_sequence=str(record.seq).upper(),
                    description=original[record.id].description,
                )
                for record in aligned
            ),
            metadata=MafftRunMetadata(
                executable=self._runner.resolve_executable(),
                version=version,
                arguments=(
                    *self.executable_arguments,
                    *self.options.arguments(),
                    "--inputorder",
                    "<input.fasta>",
                ),
                input_sha256=input_sha256,
                output_sha256=output_sha256,
                elapsed_seconds=monotonic() - started,
            ),
            source_lengths={record.id: len(record.seq) for record in source},
        )


def _normalise_records(records: Iterable[SeqRecord]) -> tuple[SeqRecord, ...]:
    normalised = tuple(records)
    if len(normalised) < 2:
        raise MafftValidationError("多序列比对至少需要两条序列")
    seen: set[str] = set()
    for record in normalised:
        identifier = record.id.strip()
        sequence = "".join(str(record.seq).split()).upper()
        if not identifier or any(character.isspace() for character in identifier):
            raise MafftValidationError("每条序列需要唯一且不含空白字符的 ID")
        if identifier in seen:
            raise MafftValidationError(f"序列 ID 重复: {identifier}")
        if not sequence:
            raise MafftValidationError(f"序列 {identifier} 为空")
        seen.add(identifier)
    return tuple(
        SeqRecord(
            Seq("".join(str(record.seq).split()).upper()),
            id=record.id.strip(),
            description=record.description,
        )
        for record in normalised
    )


def _records_as_fasta(records: Sequence[SeqRecord]) -> str:
    return "".join(f">{record.id}\n{record.seq}\n" for record in records)


def _validate_output(source: Sequence[SeqRecord], aligned: Sequence[SeqRecord]) -> None:
    source_ids = [record.id for record in source]
    output_ids = [record.id for record in aligned]
    if output_ids != source_ids:
        raise MafftValidationError("MAFFT 输出的序列 ID 或顺序与输入不一致")
    lengths = {len(record.seq) for record in aligned}
    if len(lengths) != 1:
        raise MafftValidationError("MAFFT 输出行长度不一致")
    for original, result in zip(source, aligned):
        if str(result.seq).upper().replace("-", "") != str(original.seq).upper():
            raise MafftValidationError(f"MAFFT 输出无法还原输入序列: {original.id}")
