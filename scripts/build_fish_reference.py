#!/usr/bin/env python3
"""Build a local, versioned FISH FASTA/BLAST index from a supplied FASTA(.gz)."""
from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sproutgene.core.external_tools import ExternalToolRunner
from sproutgene.core.fish_specificity import _read_fasta, _reference_identity


def _hash(path):
    digest = sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _md5(path):
    from hashlib import md5
    digest = md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def build_reference(source, output_dir, *, background_id, source_url, release,
                    expected_transcript_id, target_fasta, makeblastdb="makeblastdb",
                    coverage=None, expected_source_md5=None,
                    supplement_fasta=None, supplement_manifest=None):
    source, output_dir, target_fasta = Path(source), Path(output_dir), Path(target_fasta)
    if not source.is_file() or not target_fasta.is_file():
        raise FileNotFoundError("背景 FASTA 和独立靶标 FASTA 必须已存在")
    if expected_source_md5 and _md5(source).lower() != expected_source_md5.lower():
        raise ValueError("来源文件与发布方 MD5SUMS 不一致")
    if bool(supplement_fasta) != bool(supplement_manifest):
        raise ValueError("补充 FASTA 与版本化清单必须同时提供")
    if supplement_fasta and coverage is not None:
        raise ValueError("有补充背景时覆盖状态由内容核验生成，不接受手工覆盖")
    panel = None
    supplement_records = ()
    if supplement_fasta:
        supplement_fasta, supplement_manifest = Path(supplement_fasta), Path(supplement_manifest)
        panel = json.loads(supplement_manifest.read_text())
        if panel.get("schema_version") != "fish_high_abundance_panel_v1":
            raise ValueError("补充背景清单版本不符")
        if _hash(supplement_fasta) != panel.get("fasta_sha256"):
            raise ValueError("补充背景 FASTA 校验值不符")
        panel_root = supplement_manifest.parent
        source_lock = panel_root / panel.get("source_lock_path", "")
        if not source_lock.is_file() or _hash(source_lock) != panel.get("source_lock_sha256"):
            raise ValueError("补充背景来源锁校验值不符")
        for entry in panel.get("sources", {}).values():
            raw = panel_root / entry.get("path", "")
            if not raw.is_file() or _hash(raw) != entry.get("sha256"):
                raise ValueError("补充背景原始来源快照校验值不符")
        supplement_records = tuple(_read_fasta(supplement_fasta))
        if len(supplement_records) != panel.get("record_count"):
            raise ValueError("补充背景序列条数不符")
    if output_dir.exists() and any(output_dir.iterdir()):
        raise ValueError("输出目录必须为空，避免覆盖旧参考索引")
    output_dir.mkdir(parents=True, exist_ok=True)
    targets = list(_read_fasta(target_fasta))
    if len(targets) != 1:
        raise ValueError("独立靶标 FASTA 必须只有一条记录")
    expected_sequence = targets[0][1]
    fasta = output_dir / "transcripts.fa"
    metadata = output_dir / "transcripts.tsv"
    seen = set()
    biotypes = Counter()
    count = 0
    matched = False
    expected_gene_id = None
    supplement_categories = Counter()
    with fasta.open("w") as out, metadata.open("w") as meta:
        meta.write("transcript_id\tgene_id\tlength_nt\n")
        for header, sequence in _read_fasta(source):
            transcript, gene = _reference_identity(header)
            header_fields = header.split()[0].split("|")
            biotypes[header_fields[7] if len(header_fields) > 7 else "unknown"] += 1
            if not transcript or transcript in seen:
                raise ValueError(f"空 ID 或重复转录本 ID: {transcript}")
            if not sequence or set(sequence) - set("ACGTNRYKMSWBDHV"):
                raise ValueError(f"非法转录本序列: {transcript}")
            seen.add(transcript)
            count += 1
            out.write(f">{transcript}" + (f" gene={gene}" if gene else "") + "\n")
            for offset in range(0, len(sequence), 80):
                out.write(sequence[offset:offset + 80] + "\n")
            meta.write(f"{transcript}\t{gene or ''}\t{len(sequence)}\n")
            if transcript == expected_transcript_id:
                if sequence != expected_sequence:
                    raise ValueError("版本化靶标与独立来源序列不一致")
                matched = True
                expected_gene_id = gene
        for header, sequence in supplement_records:
            transcript, gene = _reference_identity(header)
            category_match = re.search(r"(?:^|\s)category=([^\s]+)", header)
            if not category_match:
                raise ValueError("补充背景缺少 category")
            category = category_match.group(1)
            if transcript in seen or not sequence or set(sequence) - set("ACGTNRYKMSWBDHV"):
                raise ValueError(f"补充背景 ID 重复或序列无效: {transcript}")
            seen.add(transcript)
            count += 1
            supplement_categories[category] += 1
            out.write(f">{transcript} category={category}" + (f" gene={gene}" if gene else "") + "\n")
            for offset in range(0, len(sequence), 80):
                out.write(sequence[offset:offset + 80] + "\n")
            meta.write(f"{transcript}\t{gene or ''}\t{len(sequence)}\n")
    if not matched:
        raise ValueError("背景中找不到预期的版本化靶标")
    if panel and dict(sorted(supplement_categories.items())) != panel.get("category_counts"):
        raise ValueError("补充背景类别计数与来源清单不符")
    index = output_dir / "transcripts"
    # macOS security inspection can delay the first BLAST+ launch beyond 30 s.
    # This probes a local executable; allow startup without weakening the
    # separately bounded database-build and screening timeouts.
    version_result = ExternalToolRunner(makeblastdb).run(["-version"], timeout_seconds=120)
    ExternalToolRunner(makeblastdb).run(["-in", str(fasta), "-dbtype", "nucl",
                                       "-parse_seqids", "-out", str(index)], timeout_seconds=3600)
    if not index.with_suffix(".ndb").is_file() and not index.with_suffix(".nhr").is_file():
        raise ValueError("BLAST 索引构建没有生成预期文件")
    index_files = sorted(path for path in output_dir.glob(index.name + ".n*") if path.is_file())
    if not index_files:
        raise ValueError("BLAST 索引文件清单为空")
    if panel:
        required = ("rrna", "trna", "mt_rrna", "mt_trna")
        covered = all(supplement_categories[name] > 0 for name in required)
        coverage = {
            "transcriptome": "complete",
            "rrna": "selected_RefSeq_panel_complete" if covered else "not_covered",
            "trna": "selected_GtRNAdb_panel_complete" if covered else "not_covered",
            "mt_rrna": "GENCODE_v47_panel_complete" if covered else "not_covered",
            "mt_trna": "GENCODE_v47_CCA_panel_complete" if covered else "not_covered",
            "sample_variants": "not_covered",
            "scope": "human_GRCh38_selected_sequence_references_only",
            "all_required_complete": covered,
        }
    else:
        coverage = coverage or {"transcriptome": "complete", "rrna": "not_covered",
                                "trna": "not_covered", "sample_variants": "not_covered",
                                "all_required_complete": False}
    manifest = {
        "schema_version": "fish_f2_reference_v1", "status": "complete",
        "background_id": background_id, "release": release,
        "source_url": source_url, "source_file_sha256": _hash(source),
        "source_md5": _md5(source),
        "publisher_md5_verified": bool(expected_source_md5),
        "fasta_path": fasta.name, "fasta_sha256": _hash(fasta),
        "metadata_path": metadata.name, "metadata_sha256": _hash(metadata),
        "blast_index_prefix": index.name,
        "index_files_sha256": {path.name: _hash(path) for path in index_files},
        "index_version": version_result.stdout.strip() or version_result.stderr.strip(),
        "sequence_count": count, "expected_transcript_id": expected_transcript_id,
        "expected_gene_id": expected_gene_id,
        "source_biotype_counts": dict(sorted(biotypes.items())),
        "supplement_reference": ({"manifest_sha256": _hash(supplement_manifest),
                                  "fasta_sha256": panel["fasta_sha256"],
                                  "record_count": panel["record_count"],
                                  "category_counts": dict(sorted(supplement_categories.items())),
                                  "source_lock_sha256": panel["source_lock_sha256"]}
                                 if panel else None),
        "independent_target_fasta_sha256": _hash(target_fasta),
        "identity_check_passed": True, "coverage": coverage,
    }
    path = output_dir / "manifest.json"
    path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2, sort_keys=True) + "\n")
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source")
    parser.add_argument("output_dir")
    parser.add_argument("--background-id", required=True)
    parser.add_argument("--source-url", required=True)
    parser.add_argument("--release", required=True)
    parser.add_argument("--expected-transcript-id", required=True)
    parser.add_argument("--target-fasta", required=True)
    parser.add_argument("--makeblastdb", default="makeblastdb")
    parser.add_argument("--expected-source-md5", help="Official publisher MD5SUMS entry")
    parser.add_argument("--coverage-json", help="Explicit JSON coverage; omit for transcriptome-only")
    parser.add_argument("--supplement-fasta", help="Versioned rRNA/tRNA panel FASTA")
    parser.add_argument("--supplement-manifest", help="Panel provenance JSON")
    args = parser.parse_args()
    coverage = json.loads(Path(args.coverage_json).read_text()) if args.coverage_json else None
    print(build_reference(args.source, args.output_dir,
                          background_id=args.background_id, source_url=args.source_url,
                          release=args.release, expected_transcript_id=args.expected_transcript_id,
                          target_fasta=args.target_fasta, makeblastdb=args.makeblastdb,
                          coverage=coverage, expected_source_md5=args.expected_source_md5,
                          supplement_fasta=args.supplement_fasta,
                          supplement_manifest=args.supplement_manifest))


if __name__ == "__main__":
    main()
