"""Version-locked high-abundance references and composite-index screening."""
from __future__ import annotations

import json
from pathlib import Path
import shutil

import pytest

from scripts.build_fish_high_abundance import build_panel
from scripts.build_fish_reference import build_reference
from sproutgene.core.fish_specificity import ProbeQuery, _read_fasta, screen_probes

ROOT = Path(__file__).resolve().parents[1]
PANEL = ROOT / "docs/fish_design/references"
pytestmark = pytest.mark.skipif(
    not (PANEL / "raw").is_dir(),
    reason="Optional external RNA reference panel is not distributed with the source tree",
)


def test_panel_rebuild_is_deterministic_and_locked(tmp_path):
    (tmp_path / "raw").mkdir()
    for path in (PANEL / "raw").iterdir():
        shutil.copy2(path, tmp_path / "raw" / path.name)
    lock = tmp_path / "human_high_abundance_sources.lock.json"
    shutil.copy2(PANEL / lock.name, lock)
    built = build_panel(lock)
    assert built.read_bytes() == (PANEL / built.name).read_bytes()
    for suffix in ("fasta", "tsv"):
        name = f"human_high_abundance_v1.{suffix}"
        assert (tmp_path / name).read_bytes() == (PANEL / name).read_bytes()
    data = json.loads(built.read_text())
    assert data["category_counts"] == {"mt_rrna": 2, "mt_trna": 43, "rrna": 25, "trna": 790}
    assert data["record_count"] == 860 and data["cca_completed_record_count"] == 379
    metadata = (tmp_path / "human_high_abundance_v1.tsv").read_text().splitlines()
    records = {h.split()[0]: s for h, s in _read_fasta(tmp_path / "human_high_abundance_v1.fasta")}
    for line in metadata[1:]:
        parts = dict(zip(metadata[0].split("\t"), line.split("\t")))
        if parts["derivation"] == "cca_completed":
            assert parts["parent_record_id"] in records
            assert records[parts["record_id"]].endswith("CCA")
    altered = json.loads(lock.read_text())
    altered["sources"]["gtrnadb_hg38_mature"]["sha256"] = "0" * 64
    lock.write_text(json.dumps(altered))
    with pytest.raises(ValueError, match="SHA-256"):
        build_panel(lock)


def test_composite_index_contains_real_rrna_trna_and_can_screen(tmp_path):
    if not shutil.which("makeblastdb") or not shutil.which("blastn"):
        pytest.skip("real BLAST+ is unavailable")
    records = list(_read_fasta(PANEL / "human_high_abundance_v1.fasta"))
    trna = next(s[:20] for h, s in records if h.startswith("GTRNADB_HG38_") and "_CCA.1" not in h)
    rrna = next(s[:20] for h, s in records if h.startswith("NR_023363.1"))
    target = "AA" + trna + "GGG" + rrna + "TTT"
    source = tmp_path / "target.fa"
    source.write_text(">tx_target.1 gene=TARGET\n" + target + "\n")
    manifest = build_reference(
        source, tmp_path / "index", background_id="fish_fixture_plus_human_panel_v1",
        source_url="local://fixture", release="synthetic",
        expected_transcript_id="tx_target.1", target_fasta=source,
        supplement_fasta=PANEL / "human_high_abundance_v1.fasta",
        supplement_manifest=PANEL / "human_high_abundance_v1.json",
    )
    data = json.loads(manifest.read_text())
    assert data["sequence_count"] == 861
    assert data["supplement_reference"]["category_counts"]["rrna"] == 25
    assert data["coverage"]["all_required_complete"]
    report = screen_probes([
        ProbeQuery("trna-hit", trna.replace("T", "U"), 2, "tx_target.1"),
        ProbeQuery("rrna-hit", rrna.replace("T", "U"), 25, "tx_target.1"),
    ], manifest, allowed_target_ids=["tx_target.1"], timeout_seconds=60)
    assert report.status == "screened" and report.complete
    assert report.candidate_status == {"trna-hit": "hard_reject", "rrna-hit": "hard_reject"}
    assert any(h.transcript_id.startswith("GTRNADB_HG38_") and h.strand == "+" for h in report.hits)
    assert any(h.transcript_id == "NR_023363.1" and h.strand == "+" for h in report.hits)
