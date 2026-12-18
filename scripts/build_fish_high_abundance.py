#!/usr/bin/env python3
"""Freeze a human rRNA/tRNA sequence panel from locked public-source snapshots.

This is a sequence-level background, not evidence that every RNA is expressed
in the user's sample or that modified tRNA bases have been modeled.
"""
from __future__ import annotations

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sproutgene.core.fish_specificity import _read_fasta


def _digest(path):
    h = sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _cca_completed(seq):
    if seq.endswith("CCA"):
        return seq
    if seq.endswith("CC"):
        return seq + "A"
    if seq.endswith("C"):
        return seq + "CA"
    return seq + "CCA"


def build_panel(lock_path):
    lock_path = Path(lock_path)
    directory = lock_path.parent
    lock = json.loads(lock_path.read_text())
    if lock.get("schema_version") != "fish_high_abundance_sources_lock_v1" or lock.get("taxon_id") != 9606:
        raise ValueError("高丰度来源锁版本或物种不符")
    inputs = {}
    for name, source in lock["sources"].items():
        path = directory / source["path"]
        if _digest(path) != source["sha256"]:
            raise ValueError(f"来源文件 SHA-256 不符: {name}")
        records = list(_read_fasta(path))
        if len(records) != source["expected_records"]:
            raise ValueError(f"来源条数不符: {name}")
        inputs[name] = records
    expected_rrna = {item for group in lock["sources"]["ncbi_refseq_rrna"]["accession_groups"].values()
                     for item in group}
    observed_rrna = {header.split()[0] for header, _ in inputs["ncbi_refseq_rrna"]}
    if expected_rrna != observed_rrna:
        raise ValueError("RefSeq rRNA accession/version 集合不符")
    mito_counts = Counter(header.split()[0].split("|")[7] for header, _ in inputs["gencode_v47_mito_rna"])
    if (mito_counts["Mt_rRNA"] != lock["sources"]["gencode_v47_mito_rna"]["expected_mt_rrna"] or
            mito_counts["Mt_tRNA"] != lock["sources"]["gencode_v47_mito_rna"]["expected_mt_trna"]):
        raise ValueError("GENCODE 线粒体 rRNA/tRNA 类别条数不符")

    output = []
    metadata = []
    seen_ids = set()
    def add(record_id, category, gene, sequence, source_key, source_id, derivation, parent_id=""):
        if (record_id in seen_ids or not re.fullmatch(r"[^\s]+\.\d+", record_id)
                or not sequence or set(sequence) - set("ACGTNRYKMSWBDHV")):
            raise ValueError(f"补充序列 ID 或内容无效: {record_id}")
        seen_ids.add(record_id)
        output.append((record_id, category, gene, sequence))
        metadata.append({"record_id": record_id, "category": category, "gene": gene,
                         "source_key": source_key, "source_id": source_id,
                         "derivation": derivation, "parent_record_id": parent_id,
                         "length_nt": len(sequence),
                         "sequence_sha256": sha256(sequence.encode()).hexdigest()})

    for header, sequence in inputs["ncbi_refseq_rrna"]:
        accession = header.split()[0]
        add(accession, "rrna", accession.split(".")[0], sequence,
            "ncbi_refseq_rrna", accession, "source_exact")
    for header, sequence in inputs["gtrnadb_hg38_mature"]:
        source_id = header.split()[0]
        if not source_id.startswith("Homo_sapiens_tRNA-"):
            raise ValueError("GtRNAdb 出现非人类 tRNA 标头")
        gene = source_id.removeprefix("Homo_sapiens_")
        record_id = f"GTRNADB_HG38_{gene}.1"
        add(record_id, "trna", gene, sequence, "gtrnadb_hg38_mature",
            source_id, "source_exact")
        completed = _cca_completed(sequence)
        if completed != sequence:
            add(f"GTRNADB_HG38_{gene}_CCA.1", "trna", gene, completed,
                "gtrnadb_hg38_mature", source_id, "cca_completed", record_id)
    for header, sequence in inputs["gencode_v47_mito_rna"]:
        fields = header.split()[0].split("|")
        accession, gene, biotype = fields[0], fields[1], fields[7]
        category = "mt_rrna" if biotype == "Mt_rRNA" else "mt_trna"
        record_id = f"GCODE_MT_{accession}.1"
        add(record_id, category, gene, sequence, "gencode_v47_mito_rna",
            accession, "source_exact")
        if category == "mt_trna":
            completed = _cca_completed(sequence)
            if completed != sequence:
                add(f"GCODE_MT_{accession}_CCA.1", category, gene, completed,
                    "gencode_v47_mito_rna", accession, "cca_completed", record_id)

    fasta = directory / "human_high_abundance_v1.fasta"
    tsv = directory / "human_high_abundance_v1.tsv"
    manifest_path = directory / "human_high_abundance_v1.json"
    with fasta.open("w") as handle:
        for record_id, category, gene, sequence in output:
            handle.write(f">{record_id} category={category} gene={gene}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")
    columns = ("record_id", "category", "gene", "source_key", "source_id",
               "derivation", "parent_record_id", "length_nt", "sequence_sha256")
    with tsv.open("w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in metadata:
            handle.write("\t".join(str(row[key]) for key in columns) + "\n")
    category_counts = dict(sorted(Counter(row["category"] for row in metadata).items()))
    if any(category_counts.get(name, 0) < 1 for name in ("rrna", "trna", "mt_rrna", "mt_trna")):
        raise ValueError("必需的高丰度 RNA 类别缺失")
    manifest = {
        "schema_version": "fish_high_abundance_panel_v1",
        "taxon_id": 9606, "assembly_context": lock["assembly_context"],
        "source_lock_path": lock_path.name, "source_lock_sha256": _digest(lock_path),
        "sources": {name: {"path": source["path"], "sha256": source["sha256"],
                           "url": source.get("url", source.get("parent_url")),
                           "record_count": len(inputs[name])}
                    for name, source in lock["sources"].items()},
        "fasta_path": fasta.name, "fasta_sha256": _digest(fasta),
        "metadata_path": tsv.name, "metadata_sha256": _digest(tsv),
        "record_count": len(output), "category_counts": category_counts,
        "unique_sequence_count": len({sequence for _, _, _, sequence in output}),
        "cca_completed_record_count": sum(row["derivation"] == "cca_completed" for row in metadata),
        "coverage_statement": "Human GRCh38 sequence-level panel: GtRNAdb predicted high-confidence mature nuclear tRNAs, RefSeq rRNAs, GENCODE mitochondrial rRNAs/tRNAs. Tissue expression, modified bases, individual variants and all rDNA repeat haplotypes are not established.",
    }
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2, sort_keys=True) + "\n")
    return manifest_path


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) == 2 else Path("docs/fish_design/references/human_high_abundance_sources.lock.json")
    print(build_panel(path))
