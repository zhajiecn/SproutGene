"""F2 local RNA-FISH specificity screening. No network access or UI dependency.

Query is the target RNA window in T alphabet, not the order-direction DNA probe.
The exhaustive seed pass is independent of BLAST's heuristic seed filtering.
"""
from __future__ import annotations

from collections import deque, defaultdict
from dataclasses import asdict, dataclass, field
from hashlib import sha256
from pathlib import Path
import gzip
import json
import re
import time

from sproutgene.core.external_tools import (ExternalToolRunner, ExternalToolError,
                                            ToolCancelledError, ToolTimeoutError)
from sproutgene.core.tasks import CancellationToken, TaskCancelled

RULE_VERSION = "offtarget_rules_v0"
DNA = frozenset("ACGT")
RC = str.maketrans("ACGT", "TGCA")


@dataclass(frozen=True)
class ProbeQuery:
    candidate_id: str
    target_window_rna: str
    expected_start0: int
    expected_transcript_id: str

    def __post_init__(self):
        if not self.candidate_id or not self.expected_transcript_id or not re.fullmatch(r"[^\s]+\.\d+", self.expected_transcript_id):
            raise ValueError("候选和预期转录本必须有非空 ID 及版本")
        if not 18 <= len(self.target_window_rna) <= 22 or set(self.target_window_rna) - set("ACGU"):
            raise ValueError("F2 只接受无歧义的 18–22 nt 靶窗口")
        if self.expected_start0 < 0:
            raise ValueError("预期位点必须为非负坐标")

    @property
    def dna(self):
        return self.target_window_rna.replace("U", "T")


@dataclass(frozen=True)
class ScreeningHit:
    candidate_id: str
    transcript_id: str
    gene_id: str | None
    start0: int
    end0: int
    strand: str
    kind: str
    aligned_nt: int
    mismatches: int
    longest_exact_nt: int
    allowed_target: bool
    expected_target_site: bool
    relation: str
    blast_confirmed: bool = False


@dataclass(frozen=True)
class ScreeningReport:
    status: str
    reason: str | None
    background_id: str
    background_sha256: str
    index_version: str
    rules_version: str
    coverage: dict
    candidate_status: dict[str, str]
    hits: tuple[ScreeningHit, ...]
    set_level_risks: dict[str, tuple[str, ...]]
    blast_hits: tuple[dict, ...]
    complete: bool
    truncated: bool
    input_context: dict = field(default_factory=dict)

    def to_dict(self):
        return asdict(self)

    def workspace_payload(self):
        """Return G1-compatible per-candidate rows and a run-level audit snapshot."""
        from sproutgene.core.design_workspace import SpecificityResult

        rows = tuple(SpecificityResult(
            candidate_id=cid, background_id=self.background_id,
            background_sha256=self.background_sha256, index_version=self.index_version,
            status=self.status, hits_json=json.dumps(
                [asdict(hit) for hit in self.hits if hit.candidate_id == cid],
                ensure_ascii=False, sort_keys=True),
            truncated=self.truncated, complete=self.complete)
            for cid in sorted(self.candidate_status))
        snapshot = {"background_id": self.background_id,
                    "background_sha256": self.background_sha256,
                    "index_version": self.index_version,
                    "rules_version": self.rules_version,
                    "status": self.status, "reason": self.reason,
                    "coverage": self.coverage,
                    "candidate_status": self.candidate_status,
                    "set_level_risks": self.set_level_risks,
                    "input_context": self.input_context,
                    "truncated": self.truncated, "complete": self.complete}
        return rows, snapshot


class _Aho:
    def __init__(self):
        self.next = [{}]
        self.fail = [0]
        self.output = [[]]

    def add(self, word, payload):
        node = 0
        for ch in word:
            child = self.next[node].get(ch)
            if child is None:
                child = len(self.next)
                self.next[node][ch] = child
                self.next.append({})
                self.fail.append(0)
                self.output.append([])
            node = child
        self.output[node].append((len(word), payload))

    def finish(self):
        queue = deque(self.next[0].values())
        while queue:
            node = queue.popleft()
            for ch, child in self.next[node].items():
                parent = self.fail[node]
                while parent and ch not in self.next[parent]:
                    parent = self.fail[parent]
                self.fail[child] = self.next[parent].get(ch, 0)
                self.output[child].extend(self.output[self.fail[child]])
                queue.append(child)

    def scan(self, sequence):
        node = 0
        for index, ch in enumerate(sequence):
            while node and ch not in self.next[node]:
                node = self.fail[node]
            node = self.next[node].get(ch, 0)
            for length, payload in self.output[node]:
                yield index - length + 1, payload


def _read_fasta(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as stream:
        header = None
        chunks = []
        for line in stream:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks).upper().replace("U", "T")
                header, chunks = line[1:], []
            elif line:
                if header is None:
                    raise ValueError("FASTA 序列前缺少标头")
                chunks.append(line)
        if header is not None:
            yield header, "".join(chunks).upper().replace("U", "T")


def _reference_identity(header):
    token = header.split()[0]
    fields = token.split("|")
    transcript = fields[0]
    gene = fields[1] if len(fields) > 1 and fields[1].startswith("ENSG") else None
    if gene is None:
        match = re.search(r"(?:^|\s)gene=([^\s]+)", header)
        gene = match.group(1) if match else None
    return transcript, gene


def _longest_match(a, b):
    current = longest = 0
    for x, y in zip(a, b):
        current = current + 1 if x == y else 0
        longest = max(longest, current)
    return longest


def _build_automaton(queries):
    automaton = _Aho()
    # 6 nt seeds make the 20 nt / 18 nt aligned / <=2 mismatch test exhaustive:
    # every 18-base aligned segment with at most two mismatches contains a
    # perfect run of at least six bases (three mismatch-free partitions).
    for query in queries:
        dna = query.dna
        for offset in range(len(dna) - 15):
            automaton.add(dna[offset:offset + 16], (query.candidate_id, offset, "sixteen"))
        if len(dna) == 20:
            for offset in range(15):
                automaton.add(dna[offset:offset + 6], (query.candidate_id, offset, "six"))
    automaton.finish()
    return automaton


def _exhaustive_hits(path, queries, allowed_ids, token, max_hits, deadline=None,
                     expected_gene_id=None):
    by_id = {query.candidate_id: query for query in queries}
    automaton = _build_automaton(queries)
    hits = {}
    transcript_count = 0
    target_ids_seen = set()
    for header, sequence in _read_fasta(path):
        if token:
            token.raise_if_cancelled()
        if deadline is not None and time.monotonic() >= deadline:
            raise TimeoutError("穷举背景扫描超时")
        transcript, gene = _reference_identity(header)
        transcript_count += 1
        if transcript in allowed_ids:
            target_ids_seen.add(transcript)
        if not re.fullmatch(r"[^\s]+\.\d+", transcript):
            raise ValueError(f"背景转录本缺少版本 ID: {transcript}")
        if not sequence or set(sequence) - set("ACGTNRYKMSWBDHV"):
            raise ValueError(f"背景序列无效: {transcript}")
        for strand, oriented in (("+", sequence), ("-", sequence.translate(RC)[::-1])):
            for seed_start, (cid, offset, seed_kind) in automaton.scan(oriented):
                query = by_id[cid]
                query_start = seed_start - offset
                overlap_left = max(0, -query_start)
                overlap_right = min(len(query.dna), len(oriented) - query_start)
                if overlap_right <= overlap_left:
                    continue
                aligned = overlap_right - overlap_left
                target_part = query.dna[overlap_left:overlap_right]
                ref_part = oriented[query_start + overlap_left:query_start + overlap_right]
                mismatches = sum(a != b for a, b in zip(target_part, ref_part))
                longest = _longest_match(target_part, ref_part)
                full_exact = aligned == len(query.dna) and mismatches == 0
                near20 = len(query.dna) == 20 and aligned >= 18 and mismatches <= 2
                if not (full_exact or longest >= 16 or near20):
                    continue
                if strand == "+":
                    start0 = query_start + overlap_left
                    end0 = query_start + overlap_right
                else:
                    start0 = len(sequence) - (query_start + overlap_right)
                    end0 = len(sequence) - (query_start + overlap_left)
                kind = "full_exact" if full_exact else "near_20nt" if near20 else "contiguous_16nt"
                key = (cid, transcript, start0, end0, strand)
                expected_site = (strand == "+" and transcript == query.expected_transcript_id
                                 and full_exact and start0 == query.expected_start0)
                if strand == "-":
                    relation = "reverse_orientation"
                elif expected_site:
                    relation = "expected_target"
                elif transcript == query.expected_transcript_id:
                    relation = "same_transcript_other_site"
                elif transcript in allowed_ids:
                    relation = "allowed_other_transcript"
                elif gene and expected_gene_id and gene == expected_gene_id:
                    relation = "same_gene_other_isoform"
                else:
                    relation = "non_target_transcript"
                hit = ScreeningHit(cid, transcript, gene, start0, end0, strand, kind,
                                   aligned, mismatches, longest, transcript in allowed_ids,
                                   expected_site, relation)
                previous = hits.get(key)
                if previous is None or (kind == "full_exact" and previous.kind != "full_exact"):
                    hits[key] = hit
                if len(hits) > max_hits:
                    raise OverflowError("命中超过输出上限，结果已截断")
    return tuple(sorted(hits.values(), key=lambda h: (h.candidate_id, h.transcript_id, h.start0, h.strand, h.end0))), transcript_count, target_ids_seen


def _file_sha256(path, token=None, deadline=None):
    digest = sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            if token:
                token.raise_if_cancelled()
            if deadline is not None and time.monotonic() >= deadline:
                raise TimeoutError("参考库校验超时")
            digest.update(block)
    return digest.hexdigest()


def _blast_hits(index_path, queries, executable, timeout_seconds, token, max_blast_rows):
    request = "".join(f">{q.candidate_id}\n{q.dna}\n" for q in queries)
    columns = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send sstrand qseq sseq bitscore evalue"
    result = ExternalToolRunner(executable).run(
        ["-task", "blastn-short", "-word_size", "7", "-dust", "no",
         "-soft_masking", "false", "-strand", "both", "-db", str(index_path),
         "-outfmt", f"6 {columns}", "-max_target_seqs", "1000000"],
        stdin=request, timeout_seconds=timeout_seconds, cancellation_token=token)
    rows = []
    known_queries = {q.candidate_id for q in queries}
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) != 15:
            raise ValueError("BLAST 输出列数不完整")
        if len(rows) >= max_blast_rows:
            raise OverflowError("BLAST 输出超过上限")
        data = dict(zip(columns.split(), fields))
        if data["qseqid"] not in known_queries:
            raise ValueError("BLAST 返回未知候选 ID")
        try:
            qstart, qend = int(data["qstart"]), int(data["qend"])
            sstart, send = int(data["sstart"]), int(data["send"])
            length, mismatch, gapopen = int(data["length"]), int(data["mismatch"]), int(data["gapopen"])
            pident, bitscore, evalue = float(data["pident"]), float(data["bitscore"]), float(data["evalue"])
        except ValueError as exc:
            raise ValueError("BLAST 数值列损坏") from exc
        if (qstart < 1 or qend < qstart or min(sstart, send) < 1 or length < 1
                or mismatch < 0 or gapopen < 0 or data["sstrand"] not in ("plus", "minus")):
            raise ValueError("BLAST 坐标或方向无效")
        rows.append({"candidate_id": data["qseqid"], "transcript_id": data["sseqid"],
                     "query_start0": qstart - 1, "query_end0": qend,
                     "subject_start0": min(sstart, send) - 1,
                     "subject_end0": max(sstart, send),
                     "subject_strand": "+" if data["sstrand"] == "plus" else "-",
                     "aligned_nt": length, "identity_percent": pident,
                     "mismatches": mismatch, "gap_openings": gapopen,
                     "query_aligned": data["qseq"], "subject_aligned": data["sseq"],
                     "bit_score": bitscore, "evalue": evalue})
    return tuple(rows)


def screen_probes(queries, manifest_path, *, allowed_target_ids,
                  blast_executable="blastn", timeout_seconds=300,
                  cancellation_token=None, max_hits=100000, max_blast_rows=100000):
    """Screen a small selected batch; only a verified complete reference can screen.

    Errors return an explicit incomplete/cancelled report. Candidate verdicts
    are independent from F1 thermodynamic eligibility and F3 set selection.
    """
    queries = tuple(queries)
    if timeout_seconds <= 0 or max_hits < 1 or max_blast_rows < 1:
        raise ValueError("超时和命中上限必须为正数")
    deadline = time.monotonic() + timeout_seconds
    if not queries or len(queries) > 100 or len({q.candidate_id for q in queries}) != len(queries):
        raise ValueError("一次筛查需 1–100 条、候选 ID 唯一")
    allowed = frozenset(allowed_target_ids)
    if not allowed or any(not re.fullmatch(r"[^\s]+\.\d+", i) for i in allowed):
        raise ValueError("需明确指定带版本号的允许转录本 ID")
    for q in queries:
        if q.expected_transcript_id not in allowed:
            raise ValueError("预期转录本必须在明确的允许集合中")
    input_context = {"schema_version": "fish_f2_inputs_v1",
                     "queries": [asdict(q) for q in sorted(queries, key=lambda q: q.candidate_id)],
                     "allowed_target_ids": sorted(allowed)}
    manifest_path = Path(manifest_path)
    manifest = {}
    if manifest_path.is_file():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            pass
    if not isinstance(manifest, dict):
        manifest = {}
    background_id = manifest.get("background_id", "")
    digest = manifest.get("fasta_sha256", "")
    version = manifest.get("index_version", "")
    coverage = manifest.get("coverage", {})

    def incomplete(reason, status="incomplete", truncated=False, hits=(), blast=()):
        return ScreeningReport(status, reason, background_id, digest, version, RULE_VERSION,
                               coverage, {q.candidate_id: status for q in queries},
                               tuple(hits), {}, tuple(blast), False, truncated, input_context)

    if not manifest or manifest.get("status") != "complete":
        return incomplete("reference_manifest_missing_or_incomplete")
    fasta_name = manifest.get("fasta_path", "")
    index_name = manifest.get("blast_index_prefix", "")
    if (not isinstance(fasta_name, str) or not isinstance(index_name, str)
            or not fasta_name or not index_name or Path(fasta_name).name != fasta_name
            or Path(index_name).name != index_name):
        return incomplete("reference_manifest_invalid")
    fasta = manifest_path.parent / fasta_name
    index = manifest_path.parent / index_name
    if (not fasta.is_file() or not index.with_suffix(".ndb").is_file() and
            not index.with_suffix(".nhr").is_file()):
        return incomplete("reference_or_blast_index_missing")
    if (manifest.get("sequence_count", 0) <= 0 or not digest or
            not manifest.get("identity_check_passed")):
        return incomplete("reference_manifest_invalid")
    try:
        index_files = manifest.get("index_files_sha256")
        if not isinstance(index_files, dict) or not index_files:
            return incomplete("index_manifest_missing")
        for name, expected in index_files.items():
            if Path(name).name != name or not (manifest_path.parent / name).is_file():
                return incomplete("reference_or_blast_index_missing")
            if _file_sha256(manifest_path.parent / name, cancellation_token, deadline) != expected:
                return incomplete("index_checksum_mismatch")
        actual_digest = _file_sha256(fasta, cancellation_token, deadline)
        if actual_digest != digest:
            return incomplete("reference_checksum_mismatch")
        hits, count, seen = _exhaustive_hits(fasta, queries, allowed, cancellation_token,
                                             max_hits, deadline,
                                             manifest.get("expected_gene_id"))
        if count != manifest["sequence_count"]:
            return incomplete("reference_record_count_mismatch", hits=hits)
        if not all(q.expected_transcript_id in seen for q in queries):
            return incomplete("expected_transcript_missing", hits=hits)
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise TimeoutError("穷举背景扫描超时")
        blast = _blast_hits(index, queries, blast_executable, remaining,
                            cancellation_token, max_blast_rows)
        if not all(any(h.expected_target_site for h in hits if h.candidate_id == q.candidate_id)
                   for q in queries):
            return incomplete("expected_target_site_missing", hits=hits, blast=blast)
        if not all(any(r["candidate_id"] == q.candidate_id and
                           r["transcript_id"] == q.expected_transcript_id and
                           r["subject_strand"] == "+" and
                           r["subject_start0"] == q.expected_start0 and
                           r["aligned_nt"] == len(q.dna) and
                           r["mismatches"] == 0 and r["gap_openings"] == 0 for r in blast)
                   for q in queries):
            return incomplete("blast_target_hit_missing", hits=hits, blast=blast)
        blast_sites = {(r["candidate_id"], r["transcript_id"], r["subject_start0"],
                        r["subject_end0"], r["subject_strand"]) for r in blast}
        hits = tuple(ScreeningHit(**{**asdict(h), "blast_confirmed":
                                   (h.candidate_id, h.transcript_id, h.start0, h.end0, h.strand)
                                   in blast_sites}) for h in hits)
        statuses = {}
        subject_candidates = defaultdict(set)
        for q in queries:
            binding_hits = [h for h in hits if h.candidate_id == q.candidate_id and h.strand == "+"]
            if any(not h.allowed_target and h.kind == "full_exact" for h in binding_hits):
                statuses[q.candidate_id] = "hard_reject"
            elif (any(not h.allowed_target for h in binding_hits) or
                  any(h.allowed_target and not h.expected_target_site for h in binding_hits)):
                statuses[q.candidate_id] = "needs_review"
            else:
                statuses[q.candidate_id] = "no_rule_hit"
            for h in binding_hits:
                if not h.allowed_target:
                    subject_candidates[h.transcript_id].add(q.candidate_id)
        risks = {subject: tuple(sorted(ids)) for subject, ids in subject_candidates.items() if len(ids) >= 2}
        if not coverage.get("all_required_complete", False):
            provisional = {cid: ("hard_reject" if verdict == "hard_reject" else
                                 "provisional_needs_review" if verdict == "needs_review" else
                                 "unresolved_due_to_coverage")
                           for cid, verdict in statuses.items()}
            return ScreeningReport("incomplete", "required_background_coverage_missing",
                                   background_id, digest, version, RULE_VERSION, coverage,
                                   provisional,
                                   hits, risks, blast, False, False, input_context)
        return ScreeningReport("screened", None, background_id, digest, version, RULE_VERSION,
                               coverage, statuses, hits, risks, blast, True, False, input_context)
    except (TaskCancelled, ToolCancelledError):
        return incomplete("cancelled", status="cancelled")
    except (OverflowError,) as exc:
        return incomplete(str(exc), truncated=True)
    except (ToolTimeoutError, TimeoutError) as exc:
        return incomplete(f"screening_timeout: {exc}")
    except (ExternalToolError, OSError, ValueError, KeyError) as exc:
        return incomplete(f"screening_failed: {exc}")
