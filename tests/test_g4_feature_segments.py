"""Biological-order oracles, immutable source history and document transactions."""
from copy import deepcopy
import json
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation,CompoundLocation,BeforePosition
from PySide6.QtWidgets import QDialog,QMessageBox,QFileDialog,QApplication
from sproutgene.core.feature_segments import SegmentRow as Row,make_location,merge_rows,edit_feature_segments
from sproutgene.core.project_model import SequenceProject,EditOperation
from sproutgene.core.design_workspace import DesignWorkspace,PrimerEntity,ProbeDesignRun,serialize_workspace,deserialize_workspace
from sproutgene.core.fish_sources import target_from_feature,target_from_selection,source_mapping_matches_sequence
from sproutgene.core.molecule_edit import edit_molecule
from sproutgene.core.molecule_transform import transform_molecule
from sproutgene.core.selection_document import document_from_selection
from sproutgene.core.sgene_format import export_sgene,import_sgene_document
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.feature_segments_dialog import FeatureSegmentsDialog

SEQ='ATGACCTTAGGTCGAATTCGCTAACCGGTA'*3

def source(topology='circular',name='segments'):
    p=SequenceProject.create(name,SEQ,topology)
    features=[SeqFeature(FeatureLocation(2,12,strand=1),type='promoter',qualifiers={'label':['中文']}),
        SeqFeature(CompoundLocation([FeatureLocation(3,12,strand=1),FeatureLocation(18,27,strand=1)]),type='CDS',qualifiers={'label':['分段 CDS'],'translation':['OLD'],'codon_start':['2'],'transl_table':['1'],'note':['keep']}),
        SeqFeature(FeatureLocation(30,35,strand=1),type='misc_feature',qualifiers={'label':['未编辑引物']}),
        SeqFeature(CompoundLocation([FeatureLocation(0,6,strand=-1),FeatureLocation(82,90,strand=-1)]),type='mRNA',qualifiers={'label':['负链 跨原点']})]
    r=SeqRecord(Seq(SEQ),id=name,name=name,features=features,annotations={'molecule_type':'DNA','topology':topology})
    r.letter_annotations['quality']=list(range(90))
    if topology=='linear':r.features[3].location=CompoundLocation([FeatureLocation(60,68,strand=-1),FeatureLocation(40,46,strand=-1)])
    t=target_from_feature(SEQ,r.features[1],source_id=name,source_version=p.current.version_id,name='来自分段 CDS',circular=topology=='circular')
    independent=target_from_selection(SEQ,start0=3,end0=12,strand=1,source_id=name,source_version=p.current.version_id,name='独立选区')
    outside=target_from_feature(SEQ,r.features[2],source_id=name,source_version=p.current.version_id,name='其他特征')
    runs=tuple(ProbeDesignRun('run-'+x.target_id,x.target_id,x.sequence_sha256,'draft_unchecked','{}','m','r','{}',(),(),(),()) for x in (t,independent,outside))
    return r,p,DesignWorkspace((PrimerEntity('p','primer','GG'+SEQ[30:35],30,35,1,p.current.version_id),),(t,independent,outside),runs)

@pytest.mark.parametrize('strand',[1,-1,None])
@pytest.mark.parametrize('circular',[False,True])
def test_explicit_order_and_sequence_oracle(strand,circular):
    rows=[Row(4,12),Row(19,27),Row(28,30)]
    if strand==-1:rows.reverse()
    if circular:rows=rows[1:]+rows[:1]
    loc=make_location(rows,strand,90,circular)
    expected=''.join(str(Seq(SEQ[r.start1-1:r.end1]).reverse_complement()) if strand==-1 else SEQ[r.start1-1:r.end1] for r in rows)
    assert str(loc.extract(Seq(SEQ)))==expected and len(loc)==21

@pytest.mark.parametrize('strand',[1,-1,None])
def test_cross_origin_single_row_and_full_circle_oracle(strand):
    for row in (Row(84,6),Row(2,1),Row(1,90),Row(4,4)):
        loc=make_location([row],strand,90,True)
        text=SEQ[row.start1-1:row.end1] if row.start1<=row.end1 else SEQ[row.start1-1:]+SEQ[:row.end1]
        if strand==-1:text=str(Seq(text).reverse_complement())
        assert str(loc.extract(Seq(SEQ)))==text

@pytest.mark.parametrize('rows,strand,circular',[
    ([],1,False),([Row(0,4)],1,False),([Row(1,91)],1,False),([Row(True,4)],1,False),
    ([Row(2,1)],1,False),([Row(1,8),Row(8,10)],1,True),([Row(1,8),Row(1,8)],1,True),
    ([Row(20,25),Row(1,5)],1,False),([Row(1,5),Row(20,25)],-1,False),
    ([Row(1,5),Row(20,25),Row(10,15)],1,True),([Row(1,5)],0,False),([Row(1,5)],True,True)])
def test_invalid_segments_rejected_without_guessing(rows,strand,circular):
    with pytest.raises(ValueError):make_location(rows,strand,90,circular)

@pytest.mark.parametrize('strand,circular,first,second',[(1,False,Row(4,12),Row(13,18)),(-1,False,Row(13,18),Row(4,12)),
    (1,True,Row(84,90),Row(1,6)),(-1,True,Row(1,6),Row(84,90)),(1,True,Row(2,90),Row(1,1)),(-1,True,Row(1,1),Row(2,90))])
def test_adjacent_merge_preserves_extraction(strand,circular,first,second):
    old=make_location([first,second],strand,90,circular)
    row=merge_rows(first,second,strand,90,circular)
    new=make_location([row],strand,90,circular)
    assert old.extract(Seq(SEQ))==new.extract(Seq(SEQ)) and len(old)==len(new)

def test_merge_does_not_fill_gap():
    with pytest.raises(ValueError,match='间隙'):merge_rows(Row(4,12),Row(19,27),1,90)

def test_cds_and_conservative_fish_impact_is_persistent(tmp_path):
    r,p,ws=source();before=deepcopy(r)
    edited=edit_feature_segments(r,p,ws,1,[Row(4,12),Row(19,30)],1)
    assert edited.changed and str(edited.record.seq)==SEQ and edited.record.letter_annotations==r.letter_annotations
    cds=edited.record.features[1]
    assert 'translation' not in cds.qualifiers and 'codon_start' not in cds.qualifiers
    assert cds.qualifiers['sgene_previous_codon_start']==['2'] and cds.qualifiers['note']==['keep']
    assert edited.workspace.primers==ws.primers
    target=edited.workspace.fish_targets[0]
    assert target.source_status=='stale' and target.source_mapping==ws.fish_targets[0].source_mapping
    assert target.target_sequence==ws.fish_targets[0].target_sequence and not source_mapping_matches_sequence(target,SEQ,p.current.version_id)
    assert edited.workspace.fish_targets[1:]==ws.fish_targets[1:]
    assert edited.workspace.probe_runs[0].status=='stale' and edited.workspace.probe_runs[1:]==ws.probe_runs[1:]
    path=tmp_path/'edited.sgene';export_sgene(edited.record,path,project=p,design_workspace=edited.workspace)
    loaded=import_sgene_document(path)
    assert loaded[0].features==edited.record.features and loaded[1]==p and loaded[2]==edited.workspace
    assert r.features==before.features and ws.fish_targets[0].source_status=='current'

def test_stale_source_never_promoted_by_transforms_or_selected_copy():
    r,p,ws=source();e=edit_feature_segments(r,p,ws,1,[Row(4,12),Row(19,30)],1)
    for op in (EditOperation.rotate(6),EditOperation.reverse_complement()):
        result=transform_molecule(e.record,p,e.workspace,op)
        assert result.workspace.fish_targets[0].source_status=='stale'
        assert not source_mapping_matches_sequence(result.workspace.fish_targets[0],str(result.record.seq),result.project.current.version_id)
    result=edit_molecule(e.record,p,e.workspace,EditOperation.insert(70,'AAA'))
    assert result.workspace.fish_targets[0].source_status=='stale'
    child=document_from_selection(e.record,p,e.workspace,0,40,name='child')
    assert child.workspace.fish_targets[0].source_status=='stale'

def test_legacy_target_schema_defaults_and_invalid_status():
    _,_,ws=source();payload=json.loads(json.dumps(serialize_workspace(ws)))
    for t in payload['fish_targets']:t.pop('source_status');t.pop('source_review_reason')
    assert deserialize_workspace(payload)==ws
    payload['fish_targets'][0]['source_status']='invalid'
    with pytest.raises(ValueError):deserialize_workspace(payload)
    payload['fish_targets'][0]['source_status']='stale'
    with pytest.raises(ValueError):deserialize_workspace(payload)

@pytest.mark.parametrize('unsupported',['fuzzy','remote','mixed','order','unlocated'])
def test_uncertain_original_annotation_not_silently_converted(unsupported):
    r,p,ws=source();f=r.features[1]
    if unsupported=='fuzzy':f.location=FeatureLocation(BeforePosition(3),12,strand=1)
    if unsupported=='remote':f.location=FeatureLocation(3,12,strand=1,ref='OTHER')
    if unsupported=='mixed':f.location.parts[1].strand=-1
    if unsupported=='order':f.location.operator='order'
    if unsupported=='unlocated':f.location=None
    with pytest.raises(ValueError):edit_feature_segments(r,p,ws,1,[Row(4,12)],1)

def test_noop_does_not_stale_source():
    r,p,ws=source();e=edit_feature_segments(r,p,ws,1,[Row(4,12),Row(19,27)],1)
    assert not e.changed and e.workspace is ws and e.record is r

@pytest.fixture
def window(tmp_path,monkeypatch):
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Discard)
    monkeypatch.setattr(QMessageBox,'warning',lambda *a,**k:QMessageBox.StandardButton.Ok)
    w=MainWindow(recovery_root=str(tmp_path/'recovery'));r,p,ws=source();path=tmp_path/'a.sgene'
    export_sgene(r,path,project=p,design_workspace=ws);assert w._open_file(str(path))
    w._set_selected_feature(w._record.features[1]);w._seq_view.set_selection(2,8)
    yield w
    for owner in list(w._window_group.windows):
        owner._recovery_timer.stop();owner.hide();owner.close();owner.deleteLater()
    QApplication.processEvents()

def result(w):return edit_feature_segments(w._record,w._project_state,w._design_workspace,1,[Row(4,12),Row(19,30)],1)

def test_dialog_add_delete_update_merge_order_and_preview():
    r,p,ws=source('linear');d=FeatureSegmentsDialog(r,p,ws,1)
    assert not d.staged_result.changed
    d.start.setValue(28);d.end.setValue(30);d.add_row()
    assert d.staged_result.changed and '旧翻译' in d.preview.toPlainText()
    d.list.setCurrentRow(1);d.merge_next();assert d.rows==[Row(4,12),Row(19,30)]
    d.move_row(-1);assert d.staged_result is None
    d.close();d.deleteLater()

def test_dialog_negative_flip_and_invalid_order_on_linear():
    r,p,ws=source('linear');d=FeatureSegmentsDialog(r,p,ws,1)
    d.strand.setCurrentIndex(1);assert d.rows==[Row(19,27),Row(4,12)]
    assert d.staged_result.changed and d.staged_result.record.features[1].location.strand==-1
    d.move_row(1);assert d.staged_result is None
    d.move_row(-1);assert d.staged_result is not None
    d.list.setCurrentRow(1);d.delete_row();assert len(d.rows)==1
    d.delete_row();assert len(d.rows)==1 and '至少保留' in d.message.text()
    d.start.setValue(13);d.end.setValue(18);d.update_row();assert d.rows==[Row(13,18)]
    d.close();d.deleteLater()

def test_document_undo_redo_save_reopen_and_design_status(window,tmp_path):
    w=window;original=w._record.features[1];p=w._project_state;ws=w._design_workspace
    w._active_session.analysis_results={'test':'old'}
    assert w._feature_segments_action.isEnabled() and w._commit_feature_edit(result(w),'编辑特征分段')
    edited=w._selected_feature
    assert w._project_state==p and w._seq_view._selection==(2,8) and w._active_session.dirty
    assert w._design_workspace.fish_targets[0].source_status=='stale'
    assert w._design_panel.tree.topLevelItem(1).child(0).text(1)=='来源失效，需重新提取'
    assert w._active_session.analysis_results['invalidated']['status']=='stale'
    w._on_undo();assert w._selected_feature is original and w._design_workspace==ws and not w._active_session.dirty
    assert w._active_session.analysis_results['test']=='old' and 'invalidated' not in w._active_session.analysis_results
    w._on_redo();assert w._selected_feature is edited and w._design_workspace.fish_targets[0].source_status=='stale'
    path=tmp_path/'saved.sgene';assert w._save_to_path(str(path))
    assert w._close_document();assert w._open_file(str(path))
    assert w._record.features[1]==edited and w._design_workspace.fish_targets[0].source_status=='stale'
    assert w._edit_feature(w._record.features[1],name='renamed',type='CDS',strand=1,start=3,end=30)
    assert w._design_workspace.fish_targets[0].source_status=='stale'

def test_render_failure_preserves_model_history_and_redo(window,monkeypatch):
    w=window;w._commit_feature_edit(result(w),'edit');w._on_undo()
    signature=w._feature_signature(w._record.features);ws=w._design_workspace;redo=w._undo_stack.redo_description
    original=w._render_document;calls=[]
    def fail_once():
        calls.append(1)
        if len(calls)==1:raise RuntimeError('render failed')
        original()
    monkeypatch.setattr(w,'_render_document',fail_once)
    with pytest.raises(RuntimeError):w._commit_feature_edit(result(w),'failed')
    assert w._feature_signature(w._record.features)==signature and w._design_workspace==ws
    assert w._undo_stack.redo_description==redo and not w._active_session.dirty

def test_cancel_context_change_busy_and_menu_handler(window,monkeypatch):
    w=window;before=w._feature_signature(w._record.features)
    monkeypatch.setattr(FeatureSegmentsDialog,'exec',lambda self:QDialog.DialogCode.Rejected)
    assert not w._edit_feature_segments() and w._feature_signature(w._record.features)==before
    def accept(self):self.start.setValue(28);self.end.setValue(30);self.add_row();return QDialog.DialogCode.Accepted
    monkeypatch.setattr(FeatureSegmentsDialog,'exec',accept)
    w._feature_segments_action.trigger();assert w._record.features[1].location.parts[2].end==30
    w._on_undo()
    def changed(self):
        w._record.features[0].qualifiers['note']=['changed elsewhere']
        return accept(self)
    monkeypatch.setattr(FeatureSegmentsDialog,'exec',changed)
    assert not w._edit_feature_segments() and len(w._record.features[1].location.parts)==2
    monkeypatch.setattr(w,'_has_running_fish_tasks',lambda cancel=False:not cancel)
    assert not w._edit_feature_segments()
    with pytest.raises(ValueError):w._commit_feature_edit(result(w),'blocked')

def test_cross_window_undo_and_save_isolation(window,tmp_path):
    w=window;a=w._active_session
    r,p,ws=source('linear','b');path=tmp_path/'b.sgene';export_sgene(r,path,project=p,design_workspace=ws)
    assert w._open_file(str(path));b=w._active_session
    w._activate_document(a);w._commit_feature_edit(result(w),'edit a');peer=w._on_move_document_window()
    assert peer._active_session is a and w._active_session is b and not b.dirty
    peer._on_undo();assert not a.dirty and a.workspace.fish_targets[0].source_status=='current'
    peer._on_redo();assert a.dirty and not b.dirty
    assert peer._on_merge_document_windows();peer._activate_document(a);peer._on_undo();assert not a.dirty
    peer._on_redo();assert peer._save_to_path(str(tmp_path/'a_saved.sgene')) and not b.dirty
    assert import_sgene_document(path)[0].features==r.features

def test_save_cancel_failure_and_close_cancel_do_not_discard(window,monkeypatch):
    w=window;w._commit_feature_edit(result(w),'edit');signature=w._feature_signature(w._record.features)
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a,**k:('',''))
    assert not w._on_save_as() and w._active_session.dirty
    monkeypatch.setattr('sproutgene.save',lambda *a,**k:(_ for _ in ()).throw(OSError('disk failure')))
    assert not w._on_save() and w._feature_signature(w._record.features)==signature
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Cancel)
    assert not w._close_document() and w._active_session.dirty
