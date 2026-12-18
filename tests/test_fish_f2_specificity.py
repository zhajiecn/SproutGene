"""F2: exhaustive short-probe recall and honest failure propagation."""
from __future__ import annotations

import json
from pathlib import Path
import random
import shutil

import pytest
from Bio.Seq import Seq

from scripts.build_fish_reference import build_reference
from sproutgene.core.design_workspace import (
    DesignWorkspace, FishTarget, ProbeCandidate, ProbeDesignRun,
    deserialize_workspace, serialize_workspace,
)
from sproutgene.core.fish_specificity import ProbeQuery, _exhaustive_hits, _read_fasta, screen_probes
from sproutgene.core.tasks import CancellationToken

FIXTURES = Path(__file__).resolve().parents[1] / "docs/fish_design/fixtures"
QUERY = ProbeQuery("fish-f2-q1", "AUGCCAUUGAAGCUACGUAA", 3, "tx_target.1")


@pytest.fixture(scope="module")
def reference(tmp_path_factory):
    if not shutil.which("makeblastdb") or not shutil.which("blastn"):
        pytest.skip("real BLAST+ is unavailable")
    directory = tmp_path_factory.mktemp("fish-f2")
    return build_reference(FIXTURES / "f2_background.fasta", directory,
                           background_id="fish_f2_fixture_v1", source_url="local://fixture",
                           release="synthetic", expected_transcript_id="tx_target.1",
                           target_fasta=FIXTURES / "f2_target.fasta",
                           coverage={"transcriptome": "complete", "rrna": "fixture_only",
                                     "trna": "fixture_only", "sample_variants": "not_covered",
                                     "all_required_complete": True})


def _screen(reference, **kwargs):
    return screen_probes([QUERY], reference, allowed_target_ids=["tx_target.1"], **kwargs)


def test_real_blast_and_exhaustive_known_cases(reference):
    report = _screen(reference)
    assert report.status == "screened" and report.complete and not report.truncated
    assert report.candidate_status[QUERY.candidate_id] == "hard_reject"
    assert any(h.expected_target_site for h in report.hits)
    assert any(h.transcript_id == "tx_paralog.1" and h.kind == "full_exact" for h in report.hits)
    assert any(h.transcript_id == "tx_isoform.1" and h.kind == "near_20nt" for h in report.hits)
    assert any(h.transcript_id == "tx_isoform.1" and h.relation == "same_gene_other_isoform" for h in report.hits)
    assert {h.gene_id for h in report.hits if h.transcript_id in {"tx_target.1", "tx_isoform.1"}} == {"GENE_A"}
    assert len([h for h in report.hits if h.transcript_id == "tx_repeat.1" and h.strand == "+"]) == 2
    assert any(h.transcript_id == "tx_sixteen.1" and h.longest_exact_nt >= 16 for h in report.hits)
    assert any(h.transcript_id == "tx_two_mismatch.1" and h.mismatches == 2
               and h.longest_exact_nt < 16 for h in report.hits)
    assert any(h.transcript_id == "tx_reverse.1" and h.strand == "-" for h in report.hits)
    assert not any(h.transcript_id == "tx_reverse.1" and h.strand == "+" for h in report.hits)
    assert report.blast_hits
    assert report.background_sha256 and report.index_version
    rows, snapshot = report.workspace_payload()
    assert len(rows) == 1 and rows[0].status == "screened"
    assert json.loads(rows[0].hits_json)
    assert snapshot["candidate_status"][QUERY.candidate_id] == "hard_reject"
    assert snapshot["background_sha256"] == report.background_sha256


def test_exhaustive_full_exact_matches_independent_brute_force(reference):
    report = _screen(reference)
    expected = set()
    for header, sequence in _read_fasta(FIXTURES / "f2_background.fasta"):
        tid = header.split()[0]
        for position in range(len(sequence) - len(QUERY.dna) + 1):
            if sequence[position:position + len(QUERY.dna)] == QUERY.dna:
                expected.add((tid, position))
    observed = {(h.transcript_id, h.start0) for h in report.hits
                if h.strand == "+" and h.kind == "full_exact"}
    assert observed == expected


def test_incomplete_coverage_missing_and_corrupt_reference(reference):
    manifest = json.loads(Path(reference).read_text())
    manifest["coverage"]["all_required_complete"] = False
    # Keep paths resolvable by writing a modified manifest beside the actual index.
    limited = Path(reference).parent / "limited.json"
    limited.write_text(json.dumps(manifest))
    report = _screen(limited)
    assert report.status == "incomplete" and report.reason == "required_background_coverage_missing"
    assert report.hits and not report.complete
    assert report.candidate_status[QUERY.candidate_id] == "hard_reject"
    missing = _screen(Path(reference).parent / "missing.json")
    assert missing.status == "incomplete"
    modified = dict(manifest, fasta_sha256="0" * 64)
    bad = Path(reference).parent / "bad.json"
    bad.write_text(json.dumps(modified))
    assert _screen(bad).reason == "reference_checksum_mismatch"
    absent = dict(manifest, blast_index_prefix="absent")
    absent_path = Path(reference).parent / "absent.json"
    absent_path.write_text(json.dumps(absent))
    assert _screen(absent_path).reason == "reference_or_blast_index_missing"
    tampered = dict(manifest)
    index_name = next(iter(manifest["index_files_sha256"]))
    tampered["index_files_sha256"] = {**manifest["index_files_sha256"], index_name: "0" * 64}
    tampered_path = Path(reference).parent / "tampered.json"
    tampered_path.write_text(json.dumps(tampered))
    assert _screen(tampered_path).reason == "index_checksum_mismatch"


def test_target_site_version_and_output_limit(reference):
    wrong = ProbeQuery("wrong", QUERY.target_window_rna, 4, "tx_target.1")
    result = screen_probes([wrong], reference, allowed_target_ids=["tx_target.1"])
    assert result.status == "incomplete" and result.reason == "expected_target_site_missing"
    limited = _screen(reference, max_hits=1)
    assert limited.status == "incomplete" and limited.truncated
    with pytest.raises(ValueError, match="版本"):
        screen_probes([QUERY], reference, allowed_target_ids=["tx_target"])


def test_blast_failure_timeout_and_cancel(reference, tmp_path):
    broken = tmp_path / "broken"
    broken.write_text("#!/bin/sh\necho failed >&2\nexit 9\n")
    broken.chmod(0o755)
    result = _screen(reference, blast_executable=str(broken))
    assert result.status == "incomplete" and "failed" in result.reason
    malformed = tmp_path / "malformed"
    malformed.write_text("#!/bin/sh\nprintf 'bad\\trow\\n'\n")
    malformed.chmod(0o755)
    assert _screen(reference, blast_executable=str(malformed)).status == "incomplete"
    slow = tmp_path / "slow"
    slow.write_text("#!/bin/sh\nsleep 5\n")
    slow.chmod(0o755)
    result = _screen(reference, blast_executable=str(slow), timeout_seconds=0.1)
    assert result.status == "incomplete" and "timeout" in result.reason
    token = CancellationToken()
    token.cancel()
    result = _screen(reference, cancellation_token=token)
    assert result.status == "cancelled" and not result.complete


def test_reference_builder_rejects_wrong_publisher_checksum(tmp_path):
    with pytest.raises(ValueError, match="MD5SUMS"):
        build_reference(FIXTURES / "f2_background.fasta", tmp_path / "bad-build",
                        background_id="bad", source_url="local://fixture", release="synthetic",
                        expected_transcript_id="tx_target.1",
                        target_fasta=FIXTURES / "f2_target.fasta",
                        expected_source_md5="0" * 32)


def test_20nt_seed_pass_matches_independent_exhaustive_rule(tmp_path):
    rng = random.Random(70924)
    transcript = QUERY.dna
    rows = [("tx_target.1", "AAA" + transcript + "TTT")]
    for index in range(100):
        sequence = "".join(rng.choice("ACGT") for _ in range(rng.randint(18, 42)))
        rows.append((f"random_{index}.1", sequence))
    # The two mismatches are separated so that no 16-base exact seed survives.
    changed = list(transcript)
    for position in (6, 13):
        changed[position] = next(base for base in "ACGT" if base != changed[position])
    rows.extend((("two_mismatch.1", "".join(changed)),
                 ("partial_18.1", "".join(changed)[1:19])))
    path = tmp_path / "exhaustive.fa"
    path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in rows))
    actual, count, _ = _exhaustive_hits(path, (QUERY,), {"tx_target.1"}, None, 10000)
    assert count == len(rows)
    actual_positions = {(hit.transcript_id, hit.start0, hit.end0, hit.strand) for hit in actual}
    expected_positions = set()
    complement = str.maketrans("ACGT", "TGCA")
    for name, sequence in rows:
        for strand, oriented in (("+", sequence), ("-", sequence.translate(complement)[::-1])):
            for offset in range(-19, len(oriented)):
                left, right = max(0, -offset), min(20, len(oriented) - offset)
                if right - left < 16:
                    continue
                target_part = transcript[left:right]
                subject_part = oriented[offset + left:offset + right]
                mismatches = sum(a != b for a, b in zip(target_part, subject_part))
                run = longest = 0
                for a, b in zip(target_part, subject_part):
                    run = run + 1 if a == b else 0
                    longest = max(longest, run)
                if (longest >= 16 or right - left >= 18 and mismatches <= 2):
                    coords = (offset + left, offset + right) if strand == "+" else (
                        len(sequence) - (offset + right), len(sequence) - (offset + left))
                    expected_positions.add((name, *coords, strand))
    assert actual_positions == expected_positions


def test_two_candidates_share_nontarget_transcript_risk(reference):
    second = ProbeQuery("fish-f2-q2", "UGCCAUUGAAGCUACGUAAC", 4, "tx_target.1")
    report = screen_probes([QUERY, second], reference, allowed_target_ids=["tx_target.1"])
    assert report.status == "screened"
    assert set(report.set_level_risks["tx_repeat.1"]) == {QUERY.candidate_id, second.candidate_id}


def test_g1_roundtrip_preserves_f2_evidence_without_clearing_f1_gate(reference):
    report = _screen(reference)
    rows, snapshot = report.workspace_payload()
    _, source = next(_read_fasta(FIXTURES / "f2_target.fasta"))
    target = FishTarget.from_input(source, name="fixture", source_kind="pasted_rna",
                                   representation="cdna_t", accession_version="tx_target.1",
                                   transcript_id="tx_target.1")
    probe = str(Seq(QUERY.dna).reverse_complement())
    candidate = ProbeCandidate(QUERY.candidate_id, target.target_id, target.sequence_sha256,
                               QUERY.expected_start0, QUERY.expected_start0 + 20,
                               probe, "fish_candidate_rules_v1", "draft_unchecked",
                               ("model_validation_failed",))
    run = ProbeDesignRun("f2-run", target.target_id, target.sequence_sha256,
                         "incomplete", "{}", "unvalidated_low_salt",
                         "fish_candidate_rules_v1", json.dumps(snapshot),
                         (candidate,), rows, (), ("F1 thermodynamics still gated",))
    loaded = deserialize_workspace(json.loads(json.dumps(serialize_workspace(
        DesignWorkspace(fish_targets=(target,), probe_runs=(run,))))))
    assert loaded.probe_runs[0].status == "incomplete"
    assert loaded.probe_runs[0].specificity_results[0].status == "screened"
    assert json.loads(loaded.probe_runs[0].background_manifest_json)["candidate_status"][QUERY.candidate_id] == "hard_reject"
