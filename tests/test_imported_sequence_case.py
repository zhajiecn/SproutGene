"""Imported letter case remains exact through editing, saving and recovery."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import struct

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from PySide6.QtCore import QCoreApplication, QEvent
from PySide6.QtWidgets import QMessageBox

from sproutgene.core import session_recovery
from sproutgene.core.design_workspace import DesignWorkspace, PrimerEntity
from sproutgene.core.feature_templates import template_from_feature, template_from_selection
from sproutgene.core.fish_sources import target_from_selection, source_mapping_matches_sequence
from sproutgene.core.molecule_edit import edit_molecule
from sproutgene.core.molecule_transform import transform_molecule
from sproutgene.core.project_model import EditOperation, SequenceProject
from sproutgene.core.selection_document import document_from_selection
from sproutgene.core.sgene_format import export_sgene, import_sgene_document
from sproutgene.ui.main_window import MainWindow


BASES = 'ATGACCTTAGGTCGAATTCGCTAACCGGTA'
CASED = ''.join(base.lower() if index % 3 != 1 else base for index, base in enumerate(BASES))


def _record():
    n = len(CASED)
    record = SeqRecord(Seq(CASED), id='synthetic-case', name='synthetic-case',
                      annotations={'molecule_type': 'DNA', 'topology': 'circular'},
                      features=[
                          SeqFeature(FeatureLocation(2, 15, strand=1), type='promoter',
                                     qualifiers={'label': ['正向']}),
                          SeqFeature(FeatureLocation(3, 12, strand=-1), type='misc_feature',
                                     qualifiers={'label': ['反向']}),
                          SeqFeature(CompoundLocation([FeatureLocation(0, 3, strand=-1),
                                                       FeatureLocation(n-6, n, strand=-1)]),
                                     type='mRNA', qualifiers={'label': ['跨原点反向分段']}),
                      ])
    record.letter_annotations['quality'] = list(range(n))
    return record


def _project(record):
    return MainWindow._new_project_for_record(record, 'synthetic-case.dna')


def _workspace(project):
    target = target_from_selection(CASED, start0=3, end0=12, strand=-1,
                                  source_id=project.project_id, source_version=project.current.version_id,
                                  name='case target')
    primer = PrimerEntity('reverse', 'reverse', str(Seq(BASES[3:12]).reverse_complement()),
                         3, 12, -1, project.current.version_id)
    return DesignWorkspace((primer,), (target,), ())


@pytest.mark.parametrize('preserve_case', [False, True])
def test_project_creation_validates_dna_and_preserves_case_only_when_requested(preserve_case):
    original = 'aCgTrYn'
    project = SequenceProject.create('case', original, preserve_case=preserve_case)
    assert project.current.sequence == (original if preserve_case else original.upper())
    assert project.current.version_id == 'case:0' and project.revision == 0


@pytest.mark.parametrize('invalid', ['', 'AUG', 'ACG!'])
def test_preserved_case_does_not_admit_invalid_dna(invalid):
    with pytest.raises(ValueError):
        SequenceProject.create('bad', invalid, preserve_case=True)


def _synthetic_dna(path):
    def packet(kind, content):
        return bytes([kind]) + struct.pack('>I', len(content)) + content
    content = packet(9, b'SnapGene' + struct.pack('>HHH', 1, 1, 1))
    content += packet(0, b'\x03' + CASED.encode('ascii'))
    content += packet(6, b'<Notes><Description>synthetic case fixture</Description></Notes>')
    content += packet(10, b'<Features><Feature name="synthetic forward" type="promoter" directionality="1">'
                          b'<Segment range="3-15" color="#00aa00"/></Feature>'
                          b'<Feature name="synthetic reverse" type="misc_feature" directionality="2">'
                          b'<Segment range="4-12" color="#aa0000"/></Feature></Features>')
    path.write_bytes(content)


@pytest.fixture
def window(tmp_path, monkeypatch, stable_qapplication):
    from sproutgene.core.feature_template_store import FeatureTemplateStore
    owner = MainWindow(recovery_root=str(tmp_path / 'recovery'),
                       feature_template_store=FeatureTemplateStore(tmp_path / 'templates.json'))
    def unexpected_warning(parent, title, text, *args, **kwargs):
        raise AssertionError(f'Unexpected modal failure: {title}: {text}')
    monkeypatch.setattr(QMessageBox, 'warning', unexpected_warning)
    yield owner
    owner._recovery_enabled = False
    owner.close()
    owner.deleteLater()
    stable_qapplication.processEvents()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.mark.parametrize('suffix', ['.dna', '.fasta', '.gb', '.sgene'])
def test_real_input_adapters_switch_save_reopen_and_recover_exact_case(window, tmp_path, suffix):
    source = tmp_path / ('synthetic' + suffix)
    if suffix == '.dna':
        _synthetic_dna(source)
    elif suffix == '.sgene':
        export_sgene(_record(), source)  # Existing file without project_state.
    else:
        SeqIO.write(_record(), source, 'genbank' if suffix == '.gb' else 'fasta')
    source_bytes = source.read_bytes()
    loaded, _, _ = window._load_document(str(source))
    expected = str(loaded.seq)
    assert expected == (BASES if suffix == '.gb' else CASED)
    features, annotations = deepcopy(loaded.features), deepcopy(loaded.annotations)
    # FASTA lacks topology; the chosen UI default must be explicit in both
    # record and project before saving, without changing the input file.
    annotations.setdefault('topology', 'circular')
    annotations.setdefault('molecule_type', 'DNA')  # Existing .sgene DNA default.
    assert window._open_file(str(source))
    first = window._active_session
    assert not first.dirty
    assert first.project.current.sequence == str(first.record.seq) == window._seq_view._seq == expected
    assert window._plasmid_view._last[-1] == window._enzyme_panel._seq == expected
    other = tmp_path / 'other.fasta'
    other.write_text('>other\nATGCGGTTAA\n')
    assert window._open_file(str(other))
    assert window._checkpoint_session()
    recovered, _, errors = session_recovery.restore(window._recovery_root, load_document=window._load_document)
    assert not errors and len(recovered) == 2
    back = recovered[0]
    assert back.project.current.sequence == str(back.record.seq) == expected
    assert back.record.features == features and back.record.annotations == annotations
    assert not back.dirty
    window._activate_document(first)
    target = tmp_path / 'saved-case.sgene'
    assert window._save_to_path(str(target))
    rec, project, _ = import_sgene_document(target)
    assert str(rec.seq) == project.current.sequence == expected
    assert rec.features == features and rec.annotations == annotations
    assert source.read_bytes() == source_bytes
    assert window._close_document(0)
    assert window._open_file(str(target))
    assert window._seq_view._seq == expected and not window._is_modified()


@pytest.mark.parametrize('operation', [EditOperation.rotate(7), EditOperation.reverse_complement()])
def test_transform_preserves_case_annotations_quality_primers_and_fish(operation, tmp_path):
    record = _record()
    project = _project(record)
    workspace = _workspace(project)
    result = transform_molecule(record, project, workspace, operation)
    expected = CASED[7:]+CASED[:7] if operation.kind == 'rotate' else str(Seq(CASED).reverse_complement())
    assert str(result.record.seq) == result.project.current.sequence == expected
    for before, after in zip(record.features, result.record.features):
        assert before.extract(record.seq) == after.extract(result.record.seq)
        assert before.qualifiers == after.qualifiers
    expected_quality = list(range(len(CASED)))[7:]+list(range(len(CASED)))[:7] if operation.kind == 'rotate' else list(reversed(range(len(CASED))))
    assert result.record.letter_annotations['quality'] == expected_quality
    assert result.workspace.primers[0].status == 'current'
    target = result.workspace.fish_targets[0]
    assert target.target_sequence == workspace.fish_targets[0].target_sequence
    assert source_mapping_matches_sequence(target, expected, result.project.current.version_id)
    output = tmp_path / 'transformed.sgene'
    export_sgene(result.record, output, project=result.project, design_workspace=result.workspace)
    reopened = import_sgene_document(output)
    assert str(reopened[0].seq) == expected and reopened[1:] == (result.project, result.workspace)
    assert str(record.seq) == CASED


@pytest.mark.parametrize('operation, expected', [
    (EditOperation.insert(15, 'ac'), CASED[:15]+'AC'+CASED[15:]),
    (EditOperation.delete(15, 18), CASED[:15]+CASED[18:]),
    (EditOperation.replace(15, 18, 'gta'), CASED[:15]+'GTA'+CASED[18:]),
    (EditOperation.delete(len(CASED)-2, len(CASED)+1), CASED[1:-2]),
])
def test_length_edit_preserves_untouched_case_and_still_normalizes_new_input(operation, expected, tmp_path):
    record = _record()
    result = edit_molecule(record, _project(record), _workspace(_project(record)), operation)
    assert str(result.record.seq) == result.project.current.sequence == expected
    output = tmp_path / 'edited.sgene'
    export_sgene(result.record, output, project=result.project, design_workspace=result.workspace)
    assert str(import_sgene_document(output)[0].seq) == expected
    assert str(record.seq) == CASED


@pytest.mark.parametrize('reverse', [False, True])
@pytest.mark.parametrize('start,end', [(0, len(CASED)), (len(CASED)-6, len(CASED)+3)])
def test_independent_selection_preserves_case_and_reliable_feature_evidence(reverse, start, end, tmp_path):
    record = _record()
    project = _project(record)
    result = document_from_selection(record, project, _workspace(project), start, end,
                                     name='selected', reverse=reverse)
    expected = (CASED*2)[start:end]
    if reverse:
        expected = str(Seq(expected).reverse_complement())
    assert str(result.record.seq) == result.project.current.sequence == expected
    for feature in result.record.features:
        if feature.qualifiers.get('sgene_selection_status') != ['clipped']:
            original = next(f for f in record.features if f.qualifiers['label'] == feature.qualifiers['label'])
            assert original.extract(record.seq) == feature.extract(result.record.seq)
    output = tmp_path / 'selected.sgene'
    export_sgene(result.record, output, project=result.project, design_workspace=result.workspace)
    assert str(import_sgene_document(output)[0].seq) == expected


@pytest.mark.parametrize('index', [0, 1, 2])
def test_feature_template_normalizes_biology_without_changing_source_case(index):
    record = _record()
    project = _project(record)
    template = template_from_feature(record, project, record.features[index])
    assert template.sequence == str(record.features[index].extract(record.seq)).upper()
    assert template.source.sequence_sha256 == hashlib.sha256(BASES.encode('ascii')).hexdigest()
    assert str(record.seq) == project.current.sequence == CASED


def test_selection_template_preserves_source_but_uses_normalized_dna():
    record = _record()
    project = _project(record)
    template = template_from_selection(record, project, 3, 12, name='reverse case', direction=-1)
    assert template.sequence == str(Seq(CASED[3:12]).reverse_complement()).upper()
    assert str(record.seq) == project.current.sequence == CASED


def test_mixed_case_ui_replace_undo_redo_and_checkpoint(window, tmp_path):
    path = tmp_path / 'editable.sgene'
    export_sgene(_record(), path)
    assert window._open_file(str(path))
    original_project = window._project_state
    assert window._replace_sequence_range(15, 18, 'gta')
    expected = CASED[:15]+'GTA'+CASED[18:]
    assert str(window._record.seq) == window._project_state.current.sequence == window._seq_view._seq == expected
    window._on_undo()
    assert window._project_state == original_project
    assert str(window._record.seq) == window._seq_view._seq == CASED
    assert not window._is_modified()
    window._on_redo()
    assert str(window._record.seq) == expected and window._is_modified()
    assert window._checkpoint_session()
    assert window._save_to_path(str(path))
    assert str(import_sgene_document(path)[0].seq) == expected


@pytest.mark.parametrize('replacement', [CASED.upper(), 'T'+CASED[1:]])
def test_export_still_rejects_literal_mismatch_without_replacing_target(replacement, tmp_path):
    record = _record()
    project = _project(record)
    record.seq = Seq(replacement)
    target = tmp_path / 'protected.sgene'
    target.write_text('KEEP')
    with pytest.raises(ValueError, match='不一致'):
        export_sgene(record, target, project=project)
    assert target.read_text() == 'KEEP'


def test_import_still_rejects_case_only_project_state_tampering(tmp_path):
    record = _record()
    target = tmp_path / 'tampered.sgene'
    export_sgene(record, target, project=_project(record))
    document = json.loads(target.read_text())
    document['project_state']['current']['sequence'] = CASED.upper()
    target.write_text(json.dumps(document))
    with pytest.raises(ValueError, match='不一致'):
        import_sgene_document(target)
