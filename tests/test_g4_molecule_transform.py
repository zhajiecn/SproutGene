"""G4 batch 2: biological invariants, reversible UI and .sgene closure."""
from copy import deepcopy
from dataclasses import replace

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import CompoundLocation, ExactPosition, FeatureLocation, SeqFeature, BeforePosition
from PySide6.QtWidgets import QFileDialog, QInputDialog, QMessageBox

import sproutgene
from sproutgene.core.commands import CallableCommand, UndoStack
from sproutgene.core.design_workspace import DesignWorkspace, FishTarget, PrimerEntity, ProbeDesignRun, SourceSegment
from sproutgene.core.fish_sources import source_mapping_matches_sequence, target_from_selection
from sproutgene.core.molecule_transform import map_selection, transform_molecule
from sproutgene.core.project_model import EditOperation, SequenceProject
from sproutgene.core.sgene_format import export_sgene, import_sgene_document
from sproutgene.ui.main_window import MainWindow

SEQ = 'ATGACCTTAGGTCGAATTCGCTAACCGGTA'


def molecule(topology='circular'):
    n = len(SEQ)
    features = [
        SeqFeature(FeatureLocation(2, 13, strand=1), type='promoter', qualifiers={'label':['中文 正向']}),
        SeqFeature(FeatureLocation(3, 12, strand=-1), type='CDS', qualifiers={'label':['负链'], 'codon_start':['1']}),
        SeqFeature(CompoundLocation([FeatureLocation(n-5, n, strand=1), FeatureLocation(0, 4, strand=1)]),
                   type='misc_feature', qualifiers={'label':['跨原点']}),
        SeqFeature(CompoundLocation([FeatureLocation(1, 4, strand=-1), FeatureLocation(n-6, n-2, strand=-1)]),
                   type='mRNA', qualifiers={'label':['负链 跨原点']}),
        SeqFeature(FeatureLocation(4, 10), type='misc_feature', qualifiers={'label':['无链']}),
    ]
    rec = SeqRecord(Seq(SEQ), id='g4', name='g4', annotations={'molecule_type':'DNA', 'topology':topology}, features=features)
    rec.letter_annotations['quality'] = list(range(n))
    project = SequenceProject.create('g4', SEQ, topology)
    return rec, project


def workspace(project):
    target = target_from_selection(SEQ, start0=2, end0=15, strand=-1,
                                   source_id='g4', source_version=project.current.version_id, name='转录本')
    independent = FishTarget.from_input('AUGCUAGCUACG', name='独立 RNA', source_kind='pasted_rna', representation='rna_u')
    primers = (
        PrimerEntity('f','forward tail','GG'+SEQ[2:15],2,15,1,project.current.version_id),
        PrimerEntity('r','reverse',str(Seq(SEQ[3:12]).reverse_complement()),3,12,-1,project.current.version_id),
    )
    runs = (ProbeDesignRun('run', target.target_id, target.sequence_sha256, 'draft_unchecked', '{}','m','r','{}',(),(),(),()),)
    return DesignWorkspace(primers, (target, independent), runs)


@pytest.mark.parametrize('operation',[EditOperation.rotate(0), EditOperation.rotate(1), EditOperation.rotate(7),
                                      EditOperation.rotate(len(SEQ)-1), EditOperation.reverse_complement()])
def test_feature_extraction_letter_annotations_and_workspace_are_preserved(operation):
    rec, project = molecule()
    ws = workspace(project)
    original = deepcopy(rec)
    result = transform_molecule(rec, project, ws, operation)
    expected = SEQ[operation.start:]+SEQ[:operation.start] if operation.kind=='rotate' else str(Seq(SEQ).reverse_complement())
    assert str(result.record.seq) == result.project.current.sequence == expected
    assert result.record.annotations == rec.annotations
    assert result.record.letter_annotations['quality'] == (list(range(len(SEQ)))[operation.start:]+list(range(len(SEQ)))[:operation.start]
                if operation.kind=='rotate' else list(reversed(range(len(SEQ)))))
    for old, new in zip(rec.features, result.record.features):
        assert old.qualifiers == new.qualifiers
        if old.location.strand in (-1,1):
            assert old.extract(rec.seq) == new.extract(result.record.seq)
            assert new.location.strand == (old.location.strand if operation.kind=='rotate' else -old.location.strand)
    assert str(rec.seq) == str(original.seq) and rec.features == original.features
    target = result.workspace.fish_targets[0]
    assert target.target_sequence == ws.fish_targets[0].target_sequence
    assert source_mapping_matches_sequence(target, expected, result.project.current.version_id)
    assert result.workspace.fish_targets[1] == ws.fish_targets[1]
    assert result.workspace.probe_runs == ws.probe_runs
    for old, new in zip(ws.primers,result.workspace.primers):
        assert new.sequence_5to3 == old.sequence_5to3 and new.status == 'current'
        assert new.source_version == result.project.current.version_id
    assert not result.warnings


def test_exhaustive_interval_and_selection_oracles():
    # Independent direct extraction oracle: every small interval, orientation
    # and new origin, including selections that already cross the old origin.
    sequence = 'ATGCCGTA'
    n = len(sequence)
    for strand in (-1,1):
        for start in range(n):
            for end in range(start+1,n+1):
                rec=SeqRecord(Seq(sequence),id='p',annotations={'topology':'circular'},
                    features=[SeqFeature(FeatureLocation(start,end,strand=strand))])
                p=SequenceProject.create('p',sequence)
                for operation in [*(EditOperation.rotate(i) for i in range(n)), EditOperation.reverse_complement()]:
                    result=transform_molecule(rec,p,DesignWorkspace(),operation)
                    assert result.record.features[0].extract(result.record.seq)==rec.features[0].extract(rec.seq)
        for start in range(n):
            for span in range(1,n+1):
                for operation in [*(EditOperation.rotate(i) for i in range(n)), EditOperation.reverse_complement()]:
                    s,e=map_selection((start,start+span),n,operation)
                    new=sequence[operation.start:]+sequence[:operation.start] if operation.kind=='rotate' else str(Seq(sequence).reverse_complement())
                    old=(sequence*2)[start:start+span]
                    expected=old if operation.kind=='rotate' else str(Seq(old).reverse_complement())
                    assert (new*2)[s:e]==expected


def test_compound_fish_source_order_over_multiple_transforms():
    rec,project=molecule()
    target=target_from_selection(SEQ,start0=2,end0=15,strand=-1,source_id='g4',source_version='g4:0',name='t')
    ws=DesignWorkspace(fish_targets=(target,))
    for operation in (EditOperation.rotate(7),EditOperation.reverse_complement(),EditOperation.rotate(4),EditOperation.reverse_complement()):
        result=transform_molecule(rec,project,ws,operation)
        rec,project,ws=result.record,result.project,result.workspace
        assert ws.fish_targets[0].target_sequence==target.target_sequence
        assert source_mapping_matches_sequence(ws.fish_targets[0],str(rec.seq),project.current.version_id)


def test_stale_source_and_bad_primer_are_never_promoted():
    rec,p=molecule()
    ws=workspace(p)
    target=replace(ws.fish_targets[0],source_mapping=tuple(replace(s,source_version='g4:old') for s in ws.fish_targets[0].source_mapping))
    ws=replace(ws,primers=(replace(ws.primers[0],sequence_5to3='AAAA'),),fish_targets=(target,))
    result=transform_molecule(rec,p,ws,EditOperation.rotate(7))
    assert result.workspace.primers[0].status=='stale'
    assert result.workspace.primers[0].source_version=='g4:0'
    assert result.workspace.fish_targets==(target,)
    assert result.workspace.probe_runs[0].status=='stale' and result.warnings


@pytest.mark.parametrize('offset',[-1,len(SEQ)])
def test_invalid_origin_rejected(offset):
    rec,p=molecule()
    with pytest.raises(ValueError):
        transform_molecule(rec,p,DesignWorkspace(),EditOperation.rotate(offset))


def test_linear_rotation_rejected_but_reverse_complement_supported():
    rec,p=molecule('linear')
    with pytest.raises(ValueError,match='仅环状'):
        transform_molecule(rec,p,DesignWorkspace(),EditOperation.rotate(3))
    assert transform_molecule(rec,p,DesignWorkspace(),EditOperation.reverse_complement()).record.annotations['topology']=='linear'


def test_fuzzy_feature_is_atomic_rejection():
    rec,p=molecule()
    rec.features[0].location=FeatureLocation(BeforePosition(2),13,strand=1)
    before=deepcopy(rec)
    with pytest.raises(ValueError,match='模糊'):
        transform_molecule(rec,p,DesignWorkspace(),EditOperation.rotate(3))
    assert rec.features==before.features and rec.seq==before.seq


def test_fish_mapping_overlap_and_multiple_wraps_are_rejected():
    def make(parts):
        return FishTarget.from_input('A'*sum(e-s for s,e in parts),name='t',source_kind='selection_extract',representation='cdna_t',
               source_mapping=tuple(SourceSegment(s,e,1,'p','p:0') for s,e in parts))
    with pytest.raises(ValueError,match='重叠'):make([(1,4),(2,5)])
    with pytest.raises(ValueError,match='顺序'):make([(8,9),(4,5),(1,2)])
    assert make([(8,9),(1,2)]).source_mapping


@pytest.fixture
def window(monkeypatch):
    monkeypatch.setattr(QMessageBox,'warning',lambda *a,**k:QMessageBox.StandardButton.Ok)
    w=MainWindow()
    yield w
    w._recovery_timer.stop(); w.close(); w.deleteLater()


def open_fixture(w,tmp_path,topology='circular',name='a'):
    rec,p=molecule(topology)
    path=tmp_path/f'{name}.sgene'
    export_sgene(rec,path,project=p,design_workspace=workspace(p))
    assert w._open_file(str(path))
    return path


def test_ui_two_documents_selection_features_search_and_undo_isolation(window,tmp_path):
    w=window
    path=open_fixture(w,tmp_path)
    a=w._active_session
    w._sequence_search_bar.set_query_text('GAATTC')
    w._sequence_search_bar._emit_search_requested()
    w._seq_view.set_selection(2,13)
    w._set_selected_feature(w._record.features[1])
    before=(a.record,a.project,a.workspace)
    w._active_session.analysis_results['pcr']='historical'
    assert w._transform_current_molecule(EditOperation.rotate(7,'设置原点'))
    after=(a.record,a.project,a.workspace)
    assert w._seq_view._selection==(len(SEQ)-5,len(SEQ)+6)
    assert w._selected_feature is a.record.features[1]
    assert a.analysis_results['invalidated']['status']=='stale'
    assert 'pcr' not in a.analysis_results
    assert w._sequence_search_bar.query_text=='GAATTC'
    assert w._sequence_search_result.matches
    assert w._seq_view._seq==w._plasmid_view._last[-1]==w._enzyme_panel._seq==str(a.record.seq)
    assert w._is_modified()
    open_fixture(w,tmp_path,topology='linear',name='b')
    b=w._active_session
    before_b=(b.record,b.project,b.workspace,b.selection)
    assert not w._set_origin_action.isEnabled() and w._reverse_molecule_action.isEnabled()
    w._activate_document(a);w._on_undo()
    assert (a.record,a.project,a.workspace)==before and w._seq_view._selection==(2,13)
    assert not a.dirty and a.analysis_results['pcr']=='historical'
    w._on_redo()
    assert (a.record,a.project,a.workspace)==after and a.dirty
    assert (b.record,b.project,b.workspace,b.selection)==before_b and not b.dirty and not b.undo_stack.can_undo
    assert w._on_save() and not a.dirty
    rec,p,ws=import_sgene_document(path)
    assert rec.seq==a.record.seq and rec.features==a.record.features and p==a.project and ws==a.workspace


@pytest.mark.parametrize('topology',['linear','circular'])
def test_reverse_save_as_reopen_and_edit(window,tmp_path,monkeypatch,topology):
    w=window;open_fixture(w,tmp_path,topology)
    original=w._active_session
    original_sequence=str(w._record.seq)
    assert w._transform_current_molecule(EditOperation.reverse_complement('全分子反向互补'))
    version=w._project_state
    output=tmp_path/'saved.sgene'
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a,**k:(str(output),'SproutGene项目 (*.sgene)'))
    assert w._on_save_as() and not original.dirty
    # New window really reads disk rather than canonical-path deduplication.
    other=MainWindow()
    try:
        assert other._open_file(str(output))
        assert other._project_state==version and other._design_workspace==w._design_workspace
        assert other._record.features==w._record.features
        assert str(other._record.seq)==str(Seq(original_sequence).reverse_complement())
        assert other._replace_sequence_range(0,3,'CCC')
        assert str(w._record.seq)==version.current.sequence
    finally:other.close();other.deleteLater()


def test_ui_cancel_noop_and_switch_during_dialog_are_safe(window,tmp_path,monkeypatch):
    w=window;open_fixture(w,tmp_path);a=w._active_session
    before=(a.record,a.project,a.workspace)
    monkeypatch.setattr(QInputDialog,'getInt',lambda *a,**k:(7,False))
    w._on_set_origin()
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Cancel)
    w._on_reverse_molecule()
    assert not w._transform_current_molecule(EditOperation.rotate(0))
    assert (a.record,a.project,a.workspace)==before and not a.dirty and not a.undo_stack.can_undo
    open_fixture(w,tmp_path,name='b');b=w._active_session;w._activate_document(a)
    def changed(*args,**kwargs):
        w._activate_document(b)
        return 7,True
    monkeypatch.setattr(QInputDialog,'getInt',changed)
    w._on_set_origin()
    assert (a.record,a.project,a.workspace)==before and not b.dirty


def test_ui_entry_accepts_one_based_origin_and_reverse(window,tmp_path,monkeypatch):
    w=window;open_fixture(w,tmp_path)
    monkeypatch.setattr(QInputDialog,'getInt',lambda *a,**k:(8,True))
    w._set_origin_action.trigger()
    assert str(w._record.seq)==SEQ[7:]+SEQ[:7]
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Yes)
    w._reverse_molecule_action.trigger()
    assert str(w._record.seq)==str(Seq(SEQ[7:]+SEQ[:7]).reverse_complement())
    assert w._project_state.revision==2


def test_view_failure_rolls_back_without_undo_entry(window,tmp_path,monkeypatch):
    w=window;open_fixture(w,tmp_path)
    a=w._active_session;before=(a.record,a.project,a.workspace)
    render=w._render_document
    count=0
    def fail_once():
        nonlocal count
        count+=1
        if count==1:raise RuntimeError('render failed')
        render()
    monkeypatch.setattr(w,'_render_document',fail_once)
    assert not w._run_molecule_transform(EditOperation.rotate(7))
    assert (a.record,a.project,a.workspace)==before and not a.dirty and not a.undo_stack.can_undo
    assert not w._switching_session


def test_failed_save_retains_transformed_state_and_undo(window,tmp_path,monkeypatch):
    w=window;path=open_fixture(w,tmp_path)
    baseline=path.read_bytes()
    assert w._transform_current_molecule(EditOperation.rotate(7))
    monkeypatch.setattr(sproutgene,'save',lambda *a,**k:(_ for _ in ()).throw(OSError('disk full')))
    assert not w._on_save() and w._is_modified() and w._undo_stack.can_undo
    assert path.read_bytes()==baseline
    w._on_undo();assert not w._is_modified()


def test_palindrome_coordinate_version_change_is_dirty_and_persisted(window,tmp_path):
    rec=SeqRecord(Seq('ATAT'),id='pal',annotations={'topology':'circular','molecule_type':'DNA'})
    path=tmp_path/'pal.sgene';sproutgene.save(rec,str(path))
    window._open_file(str(path))
    assert window._transform_current_molecule(EditOperation.reverse_complement())
    assert str(window._record.seq)=='ATAT' and window._is_modified()
    window._on_undo();assert not window._is_modified()
    window._on_redo();assert window._on_save()
    assert import_sgene_document(path)[1].revision==1


def test_no_dna_actions_disabled(window):
    assert not window._set_origin_action.isEnabled() and not window._reverse_molecule_action.isEnabled()
    window._on_new_fish_workspace()
    assert not window._set_origin_action.isEnabled() and not window._reverse_molecule_action.isEnabled()


def test_undo_failure_does_not_drop_command():
    stack=UndoStack()
    stack.execute(CallableCommand('fail',lambda:None,lambda:(_ for _ in ()).throw(ValueError('failure'))))
    with pytest.raises(ValueError):stack.undo()
    assert stack.can_undo and not stack.can_redo


def test_transformed_feature_can_create_same_rna_target():
    from sproutgene.core.fish_sources import target_from_feature
    rec,p=molecule()
    for index in (0,1,2,3):
        before=target_from_feature(SEQ,rec.features[index],source_id='g4',source_version='g4:0',name='t',circular=True)
        for operation in (EditOperation.rotate(7),EditOperation.reverse_complement()):
            transformed=transform_molecule(rec,p,DesignWorkspace(),operation)
            after=target_from_feature(str(transformed.record.seq),transformed.record.features[index],
                  source_id='g4',source_version=transformed.project.current.version_id,name='t',circular=True)
            assert after.target_sequence==before.target_sequence


def test_recovery_keeps_coordinate_transform_and_workspace(window,tmp_path):
    from sproutgene.core import session_recovery
    open_fixture(window,tmp_path)
    assert window._transform_current_molecule(EditOperation.rotate(7))
    window._recovery_root=str(tmp_path/'recovery')
    assert window._checkpoint_session()
    sessions,_,errors=session_recovery.restore(window._recovery_root,load_document=window._load_document)
    assert not errors and len(sessions)==1 and sessions[0].dirty
    assert sessions[0].project==window._project_state and sessions[0].workspace==window._design_workspace
    assert sessions[0].record.features==window._record.features


def test_circular_primer_bounds_and_both_track_segments(window,tmp_path):
    open_fixture(window,tmp_path)
    window._transform_current_molecule(EditOperation.rotate(7))
    p=window._design_workspace.primers[0]
    assert p.end0>len(SEQ)
    entries=[(primer,s,e) for row in window._seq_view._primer_rows for primer,s,e in row if primer['name']==p.name]
    assert len(entries)==2 and sorted((s,e) for _,s,e in entries)==[(0,p.end0-len(SEQ)),(p.start0,len(SEQ))]
    assert window._on_save()
    rec,project,ws=import_sgene_document(window._current_file)
    # Linear topology or more than one complete circuit cannot be saved.
    rec.annotations['topology']='linear'
    with pytest.raises(ValueError,match='超出'):
        export_sgene(rec,tmp_path/'invalid.sgene',design_workspace=ws)
    rec.annotations['topology']='circular'
    ws=replace(ws,primers=(replace(p,end0=p.start0+len(SEQ)+1),))
    with pytest.raises(ValueError,match='超出'):
        export_sgene(rec,tmp_path/'invalid.sgene',design_workspace=ws)


def test_rc_twice_restores_all_biological_objects():
    rec,p=molecule()
    ws=workspace(p)
    result=transform_molecule(rec,p,ws,EditOperation.reverse_complement())
    again=transform_molecule(result.record,result.project,result.workspace,EditOperation.reverse_complement())
    assert again.record.seq==rec.seq and again.record.features==rec.features
    assert again.record.letter_annotations==rec.letter_annotations
    assert [replace(primer,source_version='g4:0') for primer in again.workspace.primers]==list(ws.primers)
    assert [replace(segment,source_version='g4:0') for segment in again.workspace.fish_targets[0].source_mapping]==list(ws.fish_targets[0].source_mapping)
