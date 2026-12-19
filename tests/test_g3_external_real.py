"""G3 fifth-batch acceptance with installed MAFFT and BLAST+ executables."""
from __future__ import annotations

import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from random import Random
import shutil
import sys
import time

from Bio import AlignIO, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import pytest
from PySide6.QtWidgets import QMessageBox

from scripts.build_fish_reference import build_reference
from sproutgene.core.fish_specificity import ProbeQuery, screen_probes
from sproutgene.core.multiple_alignment import MafftAdapter, MafftExecutionError, MafftOptions
from sproutgene.core.tasks import CancellationToken, TaskCancelled
from sproutgene.ui.mafft_dialog import MafftDialog


ROOT = Path(__file__).resolve().parents[1]
MAFFT_INPUT = ROOT / "tests/fixtures/g3_real_tools/mafft_indel.fasta"
FISH_FIXTURES = ROOT / "docs/fish_design/fixtures"
MAFFT = shutil.which("mafft") or str(Path(sys.prefix) / "bin/mafft")
BLASTN = shutil.which("blastn")
MAKEBLASTDB = shutil.which("makeblastdb")
QUERY = ProbeQuery("g3-q20", "AUGCCAUUGAAGCUACGUAA", 3, "tx_target.1")


def _read_fasta(path):
    with path.open(encoding="utf-8") as stream:
        return list(SeqIO.parse(stream, "fasta"))


@pytest.mark.skipif(not Path(MAFFT).is_file(), reason="real MAFFT unavailable")
def test_real_mafft_alignment_coordinates_and_exports(tmp_path):
    source = _read_fasta(MAFFT_INPUT)
    result = MafftAdapter(MAFFT, options=MafftOptions(
        strategy="globalpair", thread_count=1, timeout_seconds=30)).align(source)
    assert [r.id for r in result.records] == [r.id for r in source]
    assert [r.ungapped_sequence for r in result.records] == [str(r.seq) for r in source]
    assert result.alignment_length == 8
    assert result.records[1].aligned_sequence[3] == "-"
    assert "--globalpair" in result.metadata.arguments
    assert result.metadata.version.startswith("v7.")
    assert len(result.metadata.input_sha256) == len(result.metadata.output_sha256) == 64

    fasta, clustal, provenance = (tmp_path / name for name in
                                  ("result.fasta", "result.aln", "result.metadata.json"))
    result.export(fasta)
    result.export(clustal, "clustal")
    result.export_provenance(provenance)
    assert [str(r.seq) for r in _read_fasta(fasta)] == [r.aligned_sequence for r in result.records]
    assert [str(r.seq) for r in AlignIO.read(clustal, "clustal")] == [r.aligned_sequence for r in result.records]
    data = json.loads(provenance.read_text())
    assert data["version"] == result.metadata.version
    assert data["input_sha256"] == result.metadata.input_sha256
    assert data["output_sha256"] == result.metadata.output_sha256

    dialog = MafftDialog()
    dialog._append_records(source, "fixture")
    dialog._on_succeeded(result)
    dialog._column.setValue(4)
    assert "deletion: gap" in dialog._coordinates.text()
    dialog._column.setValue(5)
    assert "deletion: 4" in dialog._coordinates.text()
    dialog.close()


@pytest.mark.skipif(not Path(MAFFT).is_file(), reason="real MAFFT unavailable")
def test_real_mafft_timeout_and_inflight_cancellation():
    rows = _read_fasta(MAFFT_INPUT)
    with pytest.raises(MafftExecutionError, match="超过"):
        MafftAdapter(MAFFT, options=MafftOptions(timeout_seconds=0.000001)).align(rows)
    rng = Random(43)
    base = "".join(rng.choices("ACGT", k=1500))
    long_rows = [SeqRecord(Seq(base[:i * 5] + base[i * 5 + 4:]), id=f"q{i}")
                 for i in range(8)]
    token = CancellationToken()
    adapter = MafftAdapter(MAFFT, options=MafftOptions(
        strategy="globalpair", thread_count=1, timeout_seconds=20))
    with ThreadPoolExecutor(max_workers=1) as pool:
        future = pool.submit(adapter.align, long_rows, token)
        time.sleep(0.15)
        token.cancel()
        with pytest.raises(TaskCancelled):
            future.result(timeout=15)


@pytest.mark.skipif(not BLASTN or not MAKEBLASTDB, reason="real BLAST+ unavailable")
def test_real_short_search_matches_independent_exact_oracle_and_failures(tmp_path):
    manifest = build_reference(
        FISH_FIXTURES / "f2_background.fasta", tmp_path / "index",
        background_id="g3_real_fixture_v1", source_url="local://g3_fixture", release="synthetic",
        expected_transcript_id="tx_target.1", target_fasta=FISH_FIXTURES / "f2_target.fasta",
        makeblastdb=MAKEBLASTDB,
        coverage={"transcriptome": "complete", "rrna": "fixture_only", "trna": "fixture_only",
                  "sample_variants": "not_covered", "all_required_complete": True})
    kwargs = {"allowed_target_ids": ["tx_target.1"], "blast_executable": BLASTN}
    report = screen_probes([QUERY], manifest, **kwargs)
    assert report.status == "screened" and report.complete and not report.truncated
    assert report.candidate_status[QUERY.candidate_id] == "hard_reject"
    assert any(h.expected_target_site for h in report.hits)
    assert any(h.transcript_id == "tx_isoform.1" and h.kind == "near_20nt" for h in report.hits)
    assert any(h.transcript_id == "tx_reverse.1" and h.strand == "-" for h in report.hits)
    assert len([h for h in report.hits if h.transcript_id == "tx_repeat.1" and h.strand == "+"]) == 2
    independent = set()
    for rec in _read_fasta(FISH_FIXTURES / "f2_background.fasta"):
        seq = str(rec.seq)
        for start in range(len(seq) - len(QUERY.dna) + 1):
            if seq[start:start + len(QUERY.dna)] == QUERY.dna:
                independent.add((rec.id, start, start + len(QUERY.dna)))
    actual = {(h.transcript_id, h.start0, h.end0) for h in report.hits
              if h.strand == "+" and h.kind == "full_exact"}
    assert actual == independent

    missing_index = json.loads(Path(manifest).read_text())
    missing_index["blast_index_prefix"] = "absent"
    missing_path = Path(manifest).parent / "missing_index.json"
    missing_path.write_text(json.dumps(missing_index))
    missing = screen_probes([QUERY], missing_path, **kwargs)
    assert missing.status == "incomplete" and not missing.complete
    assert missing.candidate_status[QUERY.candidate_id] != "no_rule_hit"

    truncated = screen_probes([QUERY], manifest, max_hits=1, **kwargs)
    assert truncated.status == "incomplete" and truncated.truncated and not truncated.complete
    assert truncated.candidate_status[QUERY.candidate_id] != "no_rule_hit"

    broken = tmp_path / "bad-blast"
    broken.write_text("#!/bin/sh\nexit 9\n")
    broken.chmod(0o755)
    failed = screen_probes([QUERY], manifest, allowed_target_ids=["tx_target.1"],
                           blast_executable=str(broken))
    assert failed.status == "incomplete" and not failed.complete
    assert failed.candidate_status[QUERY.candidate_id] != "no_rule_hit"
    token = CancellationToken()
    token.cancel()
    cancelled = screen_probes([QUERY], manifest, cancellation_token=token, **kwargs)
    assert cancelled.status == "cancelled" and not cancelled.complete
    timed_out = screen_probes([QUERY], manifest, timeout_seconds=0.000001, **kwargs)
    assert timed_out.status == "incomplete" and not timed_out.complete


def test_mafft_dialog_invalidates_stale_result_on_input_or_failed_retry(
        stable_qapplication, tmp_path, monkeypatch):
    source = [SeqRecord(Seq("ACGT"), id="a"), SeqRecord(Seq("ACG"), id="b")]
    dialog = MafftDialog()
    dialog._append_records(source, "fixture")
    from sproutgene.core.multiple_alignment import MSAResult, MSASequence, MafftRunMetadata
    old = MSAResult((MSASequence("a", "ACGT"), MSASequence("b", "ACG-")),
                    MafftRunMetadata("mafft", "test", (), "0" * 64, "1" * 64, 0.1),
                    {"a": 4, "b": 3})
    dialog._on_succeeded(old)
    assert dialog._export_button.isEnabled()
    dialog._append_records([SeqRecord(Seq("TTTT"), id="c")], "fixture")
    assert dialog._result is None and not dialog._export_button.isEnabled()
    dialog._on_succeeded(old)
    monkeypatch.setattr(QMessageBox, "warning", lambda *args, **kwargs: None)
    dialog._executable.setText(str(tmp_path / "missing-mafft"))
    dialog._start()
    deadline = time.monotonic() + 5
    while dialog._thread is not None and time.monotonic() < deadline:
        stable_qapplication.processEvents()
        time.sleep(.01)
    stable_qapplication.processEvents()
    assert dialog._thread is None
    assert dialog._result is None and not dialog._export_button.isEnabled()
    assert "失败" in dialog._status.text()
    dialog.close()
