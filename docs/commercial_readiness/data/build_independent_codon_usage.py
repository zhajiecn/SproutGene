#!/usr/bin/env python3
"""CM3 independent reference-CDS codon statistics (version 1).

No Kazusa values, webpage text, expression weights, or gene annotation prose
are incorporated. Inputs are the checksum-pinned public NCBI files in the
manifest. Frequencies include terminal stops in their denominator, explicitly.
"""
from __future__ import annotations

import argparse
from collections import Counter
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path
import re

from Bio import SeqIO
from Bio.Data import CodonTable

ROOT = Path(__file__).resolve().parents[3]
DATA = Path(__file__).resolve().parent
CODONS = tuple(''.join(x) for x in product('ACGT', repeat=3))
STOP = frozenset(('TAA', 'TAG', 'TGA'))
NAMES = {'e_coli':'E. coli', 'human':'Human', 's_cerevisiae':'S. cerevisiae',
         'p_pastoris':'P. pastoris'}
SELECTION = {
    'population':'all eligible annotated CDS features on assembled nuclear chromosomes in the primary assembly',
    'isoforms':'each eligible annotated CDS counted once; transcript isoforms are not collapsed or expression weighted',
    'excluded':'other assembly roles/units, organelles, pseudo, partial/fuzzy, any annotated exception or transl_except, non-ACGT, invalid frame/start/terminal stop, internal stop',
    'start':'actual first codon counted as DNA triplet; allowed initiation codons from specified genetic code',
    'stop':'one terminal stop included in total_codon_count; three stop keys omitted from frequencies, retained in counts',
    'deduplication':'no sequence deduplication: separate annotated CDS features are separate samples',
}


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def attributes(description: str) -> dict[str, str]:
    return dict(re.findall(r'\[([a-zA-Z_][a-zA-Z_0-9]*)=([^\]]*)\]', description))


def primary_chromosomes(report: Path) -> set[str]:
    selected = set()
    for line in report.read_text().splitlines():
        if line.startswith('#') or not line.strip():
            continue
        fields = line.split('\t')
        if (fields[1] == 'assembled-molecule' and fields[3] == 'Chromosome'
                and fields[7] == 'Primary Assembly'):
            selected.update(x for x in (fields[4], fields[6]) if x != 'na')
    if not selected:
        raise ValueError('No primary assembled nuclear chromosomes in report')
    return selected


def rejection(sequence: str, description: str, table_id: int,
              selected: set[str] | None = None) -> str | None:
    attr = attributes(description)
    if selected is not None:
        match = re.match(r'lcl\|(.+?)_cds_', description)
        if not match or match.group(1) not in selected:
            return 'not_primary_nuclear_chromosome'
    if attr.get('pseudo', 'false').lower() == 'true':
        return 'pseudo'
    if 'partial' in attr or '<' in attr.get('location', '') or '>' in attr.get('location', ''):
        return 'partial_or_fuzzy'
    if 'exception' in attr or 'transl_except' in attr:
        return 'annotated_exception'
    if attr.get('codon_start', '1') != '1':
        return 'codon_start_not_1'
    if int(attr.get('transl_table', str(table_id))) != table_id:
        return 'different_genetic_code'
    if set(sequence) - set('ACGT'):
        return 'ambiguous_bases'
    if len(sequence) < 6 or len(sequence) % 3:
        return 'invalid_length_or_frame'
    table = CodonTable.unambiguous_dna_by_id[table_id]
    if sequence[:3] not in table.start_codons:
        return 'invalid_start'
    if sequence[-3:] not in table.stop_codons:
        return 'missing_terminal_stop'
    if any(sequence[i:i+3] in table.stop_codons for i in range(0, len(sequence)-3, 3)):
        return 'internal_stop'
    return None


def count_sequences(records, table_id: int, selected: set[str] | None = None):
    counts = Counter({c:0 for c in CODONS})
    qc = Counter()
    ledger = hashlib.sha256()
    for record in records:
        sequence = str(record.seq).upper()
        reason = rejection(sequence, record.description, table_id, selected)
        qc['input_cds_count'] += 1
        if reason:
            qc['excluded_'+reason] += 1
            continue
        qc['accepted_cds_count'] += 1
        counts.update(sequence[i:i+3] for i in range(0, len(sequence), 3))
        ledger.update((record.id+'\t'+hashlib.sha256(sequence.encode()).hexdigest()+'\n').encode())
    return dict(counts), dict(qc), ledger.hexdigest()


def build(manifest_path: Path) -> dict:
    manifest = json.loads(manifest_path.read_text())
    species = {}
    for source in manifest['hosts']:
        for row in source['files']:
            if sha(ROOT/row['path']) != row['sha256']:
                raise ValueError('Pinned input hash mismatch: '+row['path'])
        report = next(ROOT/x['path'] for x in source['files'] if x['path'].endswith('_assembly_report.txt'))
        fasta = next(ROOT/x['path'] for x in source['files'] if x['path'].endswith('_cds_from_genomic.fna.gz'))
        chromosomes = primary_chromosomes(report)
        with gzip.open(fasta, 'rt') as handle:
            counts, qc, ledger = count_sequences(SeqIO.parse(handle, 'fasta'),
                                                 source['translation_table'], chromosomes)
        total = sum(counts.values())
        stops = sum(counts[x] for x in STOP)
        if not total or qc.get('accepted_cds_count', 0) != stops:
            raise ValueError('Each accepted CDS must contribute exactly one stop')
        sense = total-stops
        frequencies = {c:round(1000*counts[c]/total, 8) for c in CODONS if c not in STOP}
        if any(x <= 0 for x in frequencies.values()):
            raise ValueError('61 positive sense frequencies required')
        name = NAMES[source['host_id']]
        species[name] = {
            'host_id':source['host_id'], 'scientific_name':source['organism'],
            'taxonomy_id':str(source['organism_taxid']),
            'species_taxonomy_id':str(source['species_taxid']),
            'legacy_host_taxonomy_id':str(source['legacy_host_taxid']),
            'strain':source['strain'], 'assembly_accession':source['assembly'],
            'assembly_name':source['assembly_name'], 'annotation_pin':source['annotation_pin'],
            'translation_table':source['translation_table'],
            'source_url':source['directory']+source['prefix']+source['sequence_suffix'],
            'source_files':[{'url':x['url'],'sha256':x['sha256'],'official_md5':x['official_md5']} for x in source['files']],
            'selected_chromosome_accessions':sorted(chromosomes),
            'cds_count':qc['accepted_cds_count'], 'codon_count':total,
            'sense_codon_count':sense, 'terminal_stop_count':stops,
            'qc':qc, 'accepted_id_sequence_digest_sha256':ledger,
            'counts':counts, 'frequencies':frequencies,
        }
    return {
        'schema_version':1, 'dataset_id':'sproutgene-independent-reference-cds-v1',
        'unit':'per_thousand_total_cds_triplets_including_terminal_stops',
        'source':{
            'name':'SproutGene independent counts from public NCBI reference CDS',
            'source_type':'independent_cds_statistics',
            'source_release':'sproutgene-independent-reference-cds-v1; fixed input hashes, 2026-10-08',
            'retrieved_on':'2026-10-08',
            'data_policy_urls':manifest['data_policy_urls'],
            'additional_source_policy_urls':[
                'https://wiki.yeastgenome.org/images/f/ff/Wong_2023_PMID_36607068.pdf',
                'https://link.springer.com/article/10.1186/s12864-016-2876-y',
                'https://link.springer.com/article/10.1186/s12864-016-3109-0',
                'https://creativecommons.org/licenses/by/4.0/',
            ],
            'attribution':['NCBI RefSeq and original sequence submitters',
                           'Saccharomyces Genome Database (SGD), CC BY 4.0',
                           'Massachusetts Institute of Technology, PRJNA304627'],
            'note':'Independent whole-reference CDS statistics, not Kazusa or an expression model; scientific population and results differ from the 2007 tables.',
        },
        'selection':SELECTION,
        'build':{'script_sha256':sha(Path(__file__)), 'input_manifest_sha256':sha(manifest_path)},
        'species':species,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument('--manifest',type=Path,default=DATA/'independent_cds_sources_v1.json')
    parser.add_argument('--output',type=Path,default=ROOT/'sproutgene/core/data/independent_codon_usage_v1.json')
    args = parser.parse_args()
    result = build(args.manifest)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({name:{'cds':row['cds_count'],'codons':row['codon_count'],'qc':row['qc']}
                      for name,row in result['species'].items()},indent=2))


if __name__ == '__main__':
    main()
