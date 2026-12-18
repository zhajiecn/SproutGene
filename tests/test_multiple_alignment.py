"""MAFFT 适配器、外部命令失败路径和多记录导入测试。"""
from __future__ import annotations

from pathlib import Path
import sys

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from PySide6.QtWidgets import QApplication

from sproutgene.core.external_tools import (
    ExternalToolRunner,
    ToolCancelledError,
    ToolTimeoutError,
)
from sproutgene.core.multiple_alignment import (
    MafftAdapter,
    MafftExecutionError,
    MafftOptions,
    MafftValidationError,
)
from sproutgene.core.tasks import CancellationToken
from sproutgene.io import load_records


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    yield app


@pytest.fixture
def fake_mafft(tmp_path: Path) -> Path:
    script = tmp_path / "fake_mafft.py"
    script.write_text(
        """import sys
import time
if '--version' in sys.argv:
    print('MAFFT v7.fake', file=sys.stderr)
elif '--sleep' in sys.argv:
    time.sleep(2)
elif '--bad-order' in sys.argv:
    print('>beta\\nATAGC\\n>alpha\\nAT-GC')
else:
    print('>alpha\\nAT-GC\\n>beta\\nATAGC')
""",
        encoding="utf-8",
    )
    return script


def _records() -> list[SeqRecord]:
    return [
        SeqRecord(Seq("ATGC"), id="alpha", description="first"),
        SeqRecord(Seq("ATAGC"), id="beta", description="second"),
    ]


def test_mafft_adapter_preserves_ids_ungapped_sequences_and_metadata(fake_mafft, tmp_path):
    adapter = MafftAdapter(sys.executable, executable_arguments=(str(fake_mafft),))
    result = adapter.align(_records())

    assert [record.id for record in result.records] == ["alpha", "beta"]
    assert result.alignment_length == 5
    assert [record.ungapped_sequence for record in result.records] == ["ATGC", "ATAGC"]
    assert result.metadata.version == "MAFFT v7.fake"
    assert "--inputorder" in result.metadata.arguments
    assert len(result.metadata.input_sha256) == 64
    assert len(result.metadata.output_sha256) == 64

    fasta = tmp_path / "aligned.fasta"
    clustal = tmp_path / "aligned.aln"
    result.export(fasta)
    result.export(clustal, "clustal")
    provenance = tmp_path / "aligned.fasta.metadata.json"
    result.export_provenance(provenance)
    assert "AT-GC" in fasta.read_text(encoding="utf-8")
    assert clustal.read_text(encoding="utf-8").startswith("CLUSTAL")
    assert '"engine": "mafft"' in provenance.read_text(encoding="utf-8")
    assert "<input.fasta>" in provenance.read_text(encoding="utf-8")


def test_mafft_adapter_rejects_missing_executable_and_unstable_output(fake_mafft):
    with pytest.raises(MafftExecutionError, match="找不到外部工具"):
        MafftAdapter("definitely-not-a-mafft-executable").align(_records())

    adapter = MafftAdapter(
        sys.executable,
        executable_arguments=(str(fake_mafft),),
        options=MafftOptions(extra_arguments=("--bad-order",)),
    )
    with pytest.raises(MafftValidationError, match="ID 或顺序"):
        adapter.align(_records())


@pytest.mark.parametrize(
    "records, match",
    [
        ([SeqRecord(Seq("ATGC"), id="one")], "至少需要两条"),
        (_records() + [SeqRecord(Seq("AAA"), id="alpha")], "ID 重复"),
        ([SeqRecord(Seq("AAA"), id="has space"), SeqRecord(Seq("AAA"), id="two")], "不含空白"),
    ],
)
def test_mafft_adapter_validates_input_contract(records, match, fake_mafft):
    adapter = MafftAdapter(sys.executable, executable_arguments=(str(fake_mafft),))
    with pytest.raises(MafftValidationError, match=match):
        adapter.align(records)


def test_external_runner_supports_timeout_and_cancellation(fake_mafft):
    runner = ExternalToolRunner(sys.executable)
    with pytest.raises(ToolTimeoutError, match="超过"):
        runner.run((str(fake_mafft), "--sleep"), timeout_seconds=0.1)

    token = CancellationToken()
    token.cancel()
    with pytest.raises(ToolCancelledError, match="取消"):
        runner.run((str(fake_mafft), "--sleep"), cancellation_token=token)


def test_load_records_reads_all_fasta_records(tmp_path):
    fasta = tmp_path / "many.fa"
    fasta.write_text(">one\nATGC\n>two\nATGGC\n", encoding="utf-8")

    records = load_records(str(fasta))

    assert [record.id for record in records] == ["one", "two"]


def test_mafft_dialog_renders_windowed_alignment_and_source_coordinates(qapp, fake_mafft):
    from sproutgene.ui.mafft_dialog import MafftDialog

    result = MafftAdapter(sys.executable, executable_arguments=(str(fake_mafft),)).align(_records())
    dialog = MafftDialog(current_record=_records()[0])
    dialog._append_records([_records()[1]], "test")
    dialog._on_succeeded(result)
    dialog._column.setValue(2)

    assert "MAFFT v7.fake" in dialog._metadata.text()
    assert "alpha" in dialog._result_view.toPlainText()
    assert "alpha: 2" in dialog._coordinates.text()
    assert dialog._export_button.isEnabled()
    dialog.close()
