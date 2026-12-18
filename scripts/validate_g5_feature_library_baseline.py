#!/usr/bin/env python3
"""Validate frozen G5 specification fixtures against existing infrastructure.

This is an acceptance oracle, not a production template store, matcher or UI.
Expected annotation snapshots are constructed directly from frozen coordinates.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import replace
import hashlib
import json
import platform
import unicodedata
from pathlib import Path
from uuid import UUID, uuid5, NAMESPACE_URL

import Bio
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation
from Bio.SeqRecord import SeqRecord

from sproutgene.core.design_workspace import DesignWorkspace, PrimerEntity
from sproutgene.core.fish_sources import target_from_feature
from sproutgene.core.project_model import SequenceProject
from sproutgene.core.sequence_search import search_dna_sequence
from sproutgene.core.sgene_format import export_sgene, import_sgene_document

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / 'tests/fixtures/g5_feature_library'
OUT = ROOT / 'docs/g5_feature_library_validation_2026-10-02'


def independent_hits(case):
    """Base-by-base, modular-circle oracle, independent of production substring scan."""
    query_lines = case['query'].strip().splitlines()
    if query_lines[0].startswith('>'):
        query_lines = query_lines[1:]
    query = ''.join(''.join(query_lines).split()).upper()
    target = ''.join(case['target'].split()).upper()
    n, length = len(target), len(query)
    reverse = str(Seq(query).reverse_complement())
    palindrome = query == reverse
    if length > n:
        return []
    circular = case['topology'] == 'circular'
    hits = []
    for start in range(n if circular else n - length + 1):
        for strand, pattern in ((1, query), (-1, reverse)):
            if strand == -1 and (palindrome or not case.get('include_reverse', True)):
                continue
            if all(target[(start + i) % n] == base for i, base in enumerate(pattern)):
                wraps = circular and start + length > n
                hits.append(dict(start0=start, end0=(start + length) % n if wraps else start + length,
                                 length=length, match_strand=strand,
                                 wraps_origin=wraps, is_palindromic=palindrome))
    return hits


def check_example_model(value):
    """Fixture checks for the frozen fields; not a reusable production decoder."""
    assert set(value) == {'format', 'schema_version', 'library_revision', 'templates'}
    assert value['format'] == 'sproutgene.feature_templates' and type(value['schema_version']) is int
    assert value['schema_version'] == 1 and type(value['library_revision']) is int and value['library_revision'] >= 1
    ids, names, contents = set(), set(), set()
    fields = {'template_id', 'template_version', 'name', 'sequence', 'sequence_sha256', 'feature_type',
              'strand_policy', 'sequence_orientation', 'qualifiers', 'source', 'created_at', 'updated_at'}
    for template in value['templates']:
        assert set(template) == fields
        UUID(template['template_id'])
        assert template['template_id'] not in ids
        ids.add(template['template_id'])
        assert type(template['template_version']) is int and template['template_version'] >= 1
        name = unicodedata.normalize('NFC', template['name'].strip()).casefold()
        assert name and name not in names and len(template['name']) <= 80
        names.add(name)
        sequence = template['sequence']
        assert 2 <= len(sequence) <= 10000 and set(sequence) <= set('ACGT')
        assert hashlib.sha256(sequence.encode()).hexdigest() == template['sequence_sha256']
        policy = template['strand_policy']
        assert policy in ('oriented', 'unstranded')
        assert template['sequence_orientation'] == ('feature_5to3' if policy == 'oriented' else 'reference_5to3')
        fingerprint = (sequence, template['feature_type'], policy)
        assert fingerprint not in contents
        contents.add(fingerprint)
        assert set(template['qualifiers']) <= {'note', 'gene', 'product', 'function', 'db_xref'}
        assert all(isinstance(v, list) and all(isinstance(x, str) for x in v) for v in template['qualifiers'].values())
        source = template['source']
        assert set(source) == {'kind', 'project_id', 'sequence_version', 'sequence_sha256', 'sequence_length',
                               'parts', 'strand', 'excluded_qualifiers'}
        assert source['kind'] in ('manual', 'selection', 'feature')
        assert source['strand'] in (1, -1, None)
        if source['kind'] != 'manual':
            assert source['project_id'] and source['sequence_version'] and len(source['sequence_sha256']) == 64
            assert type(source['sequence_length']) is int and source['sequence_length'] >= len(sequence)
            assert source['parts']
            assert all(type(p['start0']) is int and type(p['end0']) is int and
                       0 <= p['start0'] < p['end0'] <= source['sequence_length'] for p in source['parts'])
        assert template['created_at'].endswith('Z') and template['updated_at'].endswith('Z')


def freeze_snapshot(name, record, project, workspace):
    path = OUT / f'{name}.sgene'
    if not path.exists():
        export_sgene(record, path, project=project, design_workspace=workspace)
    loaded, loaded_project, loaded_workspace = import_sgene_document(path)
    assert str(loaded.seq) == str(record.seq)
    assert loaded.features == record.features and loaded.annotations == record.annotations
    assert loaded.letter_annotations == record.letter_annotations
    assert loaded_project == project and loaded_workspace == workspace
    return str(path.relative_to(ROOT))


def invalid_model(model, mutation):
    value = deepcopy(model)
    template = value['templates'][0]
    if mutation.startswith('duplicate_'):
        other = deepcopy(template)
        if mutation != 'duplicate_id':
            other['template_id'] = '5ca20b5e-79b3-4a8c-bcb3-7f8590370099'
        if mutation != 'duplicate_name':
            other['name'] = '另一个名字'
        if mutation != 'duplicate_content':
            other['sequence'] = 'TTGGCC'
            other['sequence_sha256'] = hashlib.sha256(b'TTGGCC').hexdigest()
        value['templates'].append(other)
    elif mutation == 'boolean_version':
        template['template_version'] = True
    elif mutation == 'bad_hash':
        template['sequence_sha256'] = '0' * 64
    elif mutation == 'rna_sequence':
        template['sequence'] = 'AACCGU'
        template['sequence_sha256'] = hashlib.sha256(b'AACCGU').hexdigest()
    elif mutation == 'single_base':
        template['sequence'] = 'A'
        template['sequence_sha256'] = hashlib.sha256(b'A').hexdigest()
    elif mutation == 'translation_copy':
        template['qualifiers']['translation'] = ['OLD']
    elif mutation == 'unknown_field':
        template['unknown_field'] = 'must not be ignored'
    elif mutation == 'orientation_mismatch':
        template['sequence_orientation'] = 'reference_5to3'
    elif mutation == 'missing_source':
        template['source']['kind'] = 'feature'
    elif mutation == 'bad_library_version':
        value['schema_version'] = 2
    else:
        raise ValueError(mutation)
    return value


def frozen_annotation_snapshots(model):
    """Build expected payloads, without invoking an unimplemented annotation command."""
    template = model['templates'][0]
    files = []
    for name, sequence, topology, additions in (
        ('G5-linear-A', 'TTAACCGTCCACGGTTGAACCGT', 'linear', [(10, 16, -1), (17, 23, 1)]),
        ('G5-circular-B', 'CCGTAATT', 'circular', [(6, 2, -1)]),
    ):
        project = SequenceProject.create(name, sequence, topology)
        old = SeqFeature(FeatureLocation(2, 8, strand=1) if topology == 'linear'
                         else FeatureLocation(2, 4, strand=1), type='promoter' if topology == 'linear' else 'misc_feature',
                         qualifiers={'label': ['原注释保留'], 'note': ['既有来源不能被模板替换']})
        record = SeqRecord(Seq(sequence), id=name, name=name, features=[old],
                           annotations={'molecule_type': 'DNA', 'topology': topology})
        record.letter_annotations['quality'] = list(range(len(sequence)))
        target = target_from_feature(sequence, old, source_id=name, source_version=project.current.version_id,
                                     name='已有 RNA 来源', circular=topology == 'circular')
        target = replace(target, target_id=uuid5(NAMESPACE_URL, 'g5-fixture-target:' + name).hex)
        workspace = DesignWorkspace((PrimerEntity('primer-' + name, '已有引物', sequence[2:4],
                                                   2, 4, 1, project.current.version_id),), (target,), ())
        files.append(freeze_snapshot('source_' + name, record, project, workspace))
        after = deepcopy(record)
        for start, end, strand in additions:
            entry = deepcopy(template)
            if topology == 'circular':
                entry.update(template_id='5ca20b5e-79b3-4a8c-bcb3-7f8590370003', name='合成跨原点 CDS',
                             sequence='GGAA', sequence_sha256=hashlib.sha256(b'GGAA').hexdigest(), feature_type='CDS')
                location = CompoundLocation([FeatureLocation(0, end, strand=strand),
                                              FeatureLocation(start, len(sequence), strand=strand)])
            else:
                location = FeatureLocation(start, end, strand=strand)
            assert str(location.extract(record.seq)) == entry['sequence']
            provenance = dict(template=entry, library_schema=1, library_revision=1,
                              match_algorithm='exact_dna_v1', source_project_id=name,
                              source_sequence_version=project.current.version_id,
                              target_sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                              match_strand=strand, annotation_strand=strand)
            qualifiers = {**deepcopy(entry['qualifiers']), 'label': [entry['name']],
                          'sgene_annotation_review': ['template_match_requires_review'],
                          'sgene_template_source': [json.dumps(provenance, ensure_ascii=False, sort_keys=True)]}
            if entry['feature_type'] == 'CDS':
                qualifiers.update(pseudo=[''], sgene_frame_review=['template_match_requires_review'])
            feature = SeqFeature(location, id=str(uuid5(NAMESPACE_URL, f'g5-fixture:{name}:{start}:{end}:{strand}')),
                                 type=entry['feature_type'], qualifiers=qualifiers)
            after.features.append(feature)
        assert after.features[0] == old and after.letter_annotations == record.letter_annotations
        files.append(freeze_snapshot('expected_' + name, after, project, workspace))
    return files


def main():
    OUT.mkdir(exist_ok=True)
    fixtures = json.loads((FIXTURES / 'acceptance_cases.json').read_text())
    results = []
    for case in fixtures['search_cases']:
        all_hits = independent_hits(case)
        cap = case.get('max_matches', 1000)
        assert all_hits[:cap] == case['expected'], case['id']
        assert (len(all_hits) <= cap) == case['complete'], case['id']
        if 'expected_total_without_limit' in case:
            assert len(all_hits) == case['expected_total_without_limit']
        actual = search_dna_sequence(case['target'], case['query'], topology=case['topology'],
                                     include_reverse_complement=case.get('include_reverse', True), max_matches=cap)
        matches = [dict(start0=m.start, end0=m.end, length=m.length, match_strand=m.strand,
                        wraps_origin=m.wraps_origin, is_palindromic=m.is_palindromic) for m in actual.matches]
        assert matches == case['expected'] and actual.is_truncated == (not case['complete']), case['id']
        if case.get('strand_policy') == 'unstranded':
            match = case['expected'][0]
            location = FeatureLocation(match['start0'], match['end0'], strand=None)
            extracted = str(location.extract(Seq(case['target'])))
            assert extracted == case['annotation_reference_sequence'] == str(Seq(actual.query).reverse_complement())
        results.append({'id': case['id'], 'passed': True, 'oracle_hits': len(all_hits)})
    for case in fixtures['invalid_search_cases']:
        try:
            search_dna_sequence(case.get('target', 'ACGTACGT'), case['query'],
                                topology=case.get('topology', 'linear'), max_matches=case.get('max_matches', 1000))
        except (ValueError, TypeError):
            results.append({'id': case['id'], 'passed': True})
        else:
            raise AssertionError(case['id'])
    for filename in ('library_valid.json', 'library_negative_source.json'):
        check_example_model(json.loads((FIXTURES / filename).read_text()))
    negative = json.loads((FIXTURES / 'library_negative_source.json').read_text())['templates'][0]
    assert str(Seq('TTACGGTTGG')[2:8].reverse_complement()) == negative['sequence']
    assert negative['source']['strand'] == -1
    model = json.loads((FIXTURES / 'library_valid.json').read_text())
    model_cases = []
    for case in fixtures['invalid_library_cases']:
        try:
            check_example_model(invalid_model(model, case['mutation']))
        except (AssertionError, ValueError):
            model_cases.append(dict(id=case['id'], rejected_by_fixture_oracle=True))
        else:
            raise AssertionError(case['id'])
    snapshots = frozen_annotation_snapshots(model)
    assert len({c['id'] for c in fixtures['future_acceptance_scenarios']}) == 22
    report = dict(passed=True, python=platform.python_version(), biopython=Bio.__version__,
                  existing_exact_search_cases=results, example_models_checked=2,
                  invalid_model_examples_checked=model_cases,
                  expected_sgene_snapshots_roundtrip=snapshots,
                  future_scenarios_pending=len(fixtures['future_acceptance_scenarios']),
                  production_feature_library_implemented=False,
                  scope='Existing search and .sgene infrastructure plus frozen specification oracles only; new store/UI/apply not tested.')
    (OUT / 'fixture_validation.json').write_text(json.dumps(report, ensure_ascii=False, indent=2) + '\n')
    manifest = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                for p in sorted(FIXTURES.glob('*.json'))}
    (OUT / 'fixture_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
