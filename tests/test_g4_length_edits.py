"""Independent sequence/annotation oracles and current-document length edit closure."""
from copy import deepcopy
from dataclasses import replace
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation,CompoundLocation,BeforePosition
from PySide6.QtWidgets import QDialog,QDialogButtonBox,QMessageBox
from sproutgene.core.project_model import EditOperation,SequenceProject
from sproutgene.core.design_workspace import DesignWorkspace,PrimerEntity,ProbeDesignRun
from sproutgene.core.fish_sources import target_from_selection,source_mapping_matches_sequence
from sproutgene.core.molecule_edit import edit_molecule,map_edit_selection
from sproutgene.core.sgene_format import export_sgene,import_sgene_document
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.length_edit_dialog import LengthEditDialog

SEQ='ATGACCTTAGGTCGAATTCGCTAACCGGTA'


def fixture(topology='circular'):
    p=SequenceProject.create('edit',SEQ,topology)
    fs=[SeqFeature(FeatureLocation(2,12,strand=1),type='promoter',qualifiers={'label':['中文']}),
        SeqFeature(FeatureLocation(3,12,strand=-1),type='CDS',qualifiers={'translation':['OLD'],'codon_start':['1']}),
        SeqFeature(CompoundLocation([FeatureLocation(22,29,strand=-1),FeatureLocation(0,3,strand=-1)]),type='mRNA'),
        SeqFeature(FeatureLocation(20,25,strand=1),type='misc_feature')]
    rec=SeqRecord(Seq(SEQ),id='edit',name='edit',annotations={'molecule_type':'DNA','topology':topology},features=fs)
    rec.letter_annotations['quality']=list(range(len(rec)))
    t=target_from_selection(SEQ,start0=3,end0=12,strand=-1,source_id='edit',source_version='edit:0',name='t')
    primer=PrimerEntity('p','tail','GG'+SEQ[20:25],20,25,1,'edit:0')
    run=ProbeDesignRun('r',t.target_id,t.sequence_sha256,'draft_unchecked','{}','m','r','{}',(),(),(),())
    return rec,p,DesignWorkspace((primer,),(t,),(run,))


@pytest.mark.parametrize('position',[0,2,6,12,29,30])
def test_insert_boundary_and_internal_feature_sequences(position):
    rec,p,ws=fixture('linear');result=edit_molecule(rec,p,ws,EditOperation.insert(position,'a c g'))
    assert str(result.record.seq)==SEQ[:position]+'ACG'+SEQ[position:]
    assert result.project.revision==1 and result.project.current.operation.kind=='insert'
    assert result.record.features[0].location.strand==1
    expected=SEQ[2:12]
    if 2<position<12:expected=SEQ[2:position]+'ACG'+SEQ[position:12]
    assert str(result.record.features[0].extract(result.record.seq))==expected
    assert len(result.record.features[0])==len(expected)
    assert result.record.letter_annotations=={} and result.warnings
    assert rec.letter_annotations['quality']==list(range(30))


@pytest.mark.parametrize('start,end',[(0,2),(6,8),(12,15),(24,29),(25,34),(1,29)])
def test_delete_sequence_provenance_and_feature_survival(start,end):
    rec,p,ws=fixture();r=edit_molecule(rec,p,ws,EditOperation.delete(start,end))
    expected=SEQ[end%30:start] if end>30 else SEQ[:start]+SEQ[end:]
    assert str(r.record.seq)==expected
    old_indices=list(range(30));kept=old_indices[end%30:start] if end>30 else old_indices[:start]+old_indices[end:]
    assert r.record.letter_annotations['quality']==kept
    # Independent oracle: original part sequence after removing deleted base positions.
    deleted=set(range(start,min(end,30)))| (set(range(end%30)) if end>30 else set())
    for old_index,new in zip(r.feature_indices,r.record.features):
        old=rec.features[old_index];expected=''
        for part in old.location.parts:
            partseq=''.join(SEQ[i] for i in range(int(part.start),int(part.end)) if i not in deleted)
            expected+=str(Seq(partseq).reverse_complement()) if part.strand==-1 else partseq
        assert str(new.extract(r.record.seq))==expected
        assert new.location.strand==old.location.strand
    assert len(r.project.current.source_segments)>0


@pytest.mark.parametrize('op',[EditOperation.insert(6,'A'),EditOperation.insert(6,'AAA'),EditOperation.delete(5,8)])
def test_cds_invalidates_translation_and_reviews_frame(op):
    rec,p,ws=fixture();r=edit_molecule(rec,p,ws,op);cds=r.record.features[1]
    assert 'translation' not in cds.qualifiers and 'codon_start' not in cds.qualifiers
    assert cds.qualifiers['sgene_previous_codon_start']==['1'] and cds.qualifiers['pseudo']==['']
    assert cds.qualifiers['sgene_edit_status']==['stale']
    assert cds.qualifiers['sgene_frame_review']==['frameshift' if (len(cds)-9)%3 else 'in_frame_requires_review']
    assert r.workspace.fish_targets==ws.fish_targets and r.workspace.probe_runs[0].status=='stale'


@pytest.mark.parametrize('op',[EditOperation.insert(1,'CG'),EditOperation.delete(15,19),EditOperation.delete(26,32)])
def test_untouched_fish_rna_and_primer_mapping(op):
    rec,p,ws=fixture();r=edit_molecule(rec,p,ws,op)
    t=r.workspace.fish_targets[0]
    assert t.target_sequence==ws.fish_targets[0].target_sequence
    assert source_mapping_matches_sequence(t,str(r.record.seq),'edit:1')
    assert r.workspace.probe_runs==ws.probe_runs
    assert r.workspace.primers[0].status=='current'
    assert r.workspace.primers[0].source_version=='edit:1'


def test_deleted_primer_stale_historical_bounds_roundtrip(tmp_path):
    rec,p,ws=fixture();r=edit_molecule(rec,p,ws,EditOperation.delete(10,29))
    primer=r.workspace.primers[0]
    assert primer.status=='stale' and primer.end0>len(r.record) and primer.source_version=='edit:0'
    path=tmp_path/'stale.sgene';export_sgene(r.record,path,project=r.project,design_workspace=r.workspace)
    after,p2,ws2=import_sgene_document(path)
    assert after.features==r.record.features and p2==r.project and ws2==r.workspace
    with pytest.raises(ValueError,match='超出'):
        export_sgene(r.record,tmp_path/'bad.sgene',project=r.project,design_workspace=replace(r.workspace,primers=(replace(primer,source_version='edit:1'),)))


@pytest.mark.parametrize('op',[EditOperation.insert(30,'A'),EditOperation.insert(-1,'A'),EditOperation.insert(1,'N'),
                             EditOperation.delete(0,30),EditOperation.delete(2,2),EditOperation.delete(28,60)])
def test_invalid_edits_atomic(op):
    rec,p,ws=fixture();before=deepcopy(rec)
    with pytest.raises(ValueError):edit_molecule(rec,p,ws,op)
    assert rec.seq==before.seq and rec.features==before.features and p.revision==0


def test_linear_cross_origin_and_fuzzy_rejected():
    rec,p,ws=fixture('linear')
    with pytest.raises(ValueError):edit_molecule(rec,p,ws,EditOperation.delete(28,32))
    rec.features[0].location=FeatureLocation(BeforePosition(2),12,strand=1)
    with pytest.raises(ValueError,match='模糊'):edit_molecule(rec,p,ws,EditOperation.insert(1,'A'))


def test_exhaustive_small_delete_and_selection_oracle():
    seq='ATGCCGTA';n=len(seq)
    for circular in (True,False):
        rec=SeqRecord(Seq(seq),id='p',annotations={'topology':'circular' if circular else 'linear'})
        p=SequenceProject.create('p',seq,'circular' if circular else 'linear')
        for start in range(n):
            for size in range(1,n):
                end=start+size
                if not circular and end>n:continue
                result=edit_molecule(rec,p,DesignWorkspace(),EditOperation.delete(start,end))
                indices=list(range(n));kept=indices[end%n:start] if end>n else indices[:start]+indices[end:]
                assert str(result.record.seq)==''.join(seq[i] for i in kept)
                for s in range(n):
                    for span in range(1,(n if circular else n-s)+1):
                        original=[(s+i)%n for i in range(span)]
                        surviving=[i for i in original if i in kept]
                        mapped=map_edit_selection((s,s+span),result.project.current,n)
                        if not surviving:assert mapped is None;continue
                        a,b=mapped;m=len(kept)
                        assert [kept[i%m] for i in range(a,b)]==surviving


@pytest.fixture
def window(monkeypatch,tmp_path):
    monkeypatch.setattr(QMessageBox,'warning',lambda *a,**k:QMessageBox.StandardButton.Ok)
    w=MainWindow(recovery_root=str(tmp_path/'cache'))
    yield w
    w._recovery_timer.stop();w.hide();w.deleteLater()


def open_record(w,tmp_path,name='a',topology='circular'):
    rec,p,ws=fixture(topology);path=tmp_path/f'{name}.sgene'
    export_sgene(rec,path,project=p,design_workspace=ws);assert w._open_file(str(path));return path


def test_ui_full_selection_deleted_feature_undo_save_and_two_docs(window,tmp_path):
    w=window;path=open_record(w,tmp_path);a=w._active_session
    w._seq_view.set_selection(20,25);w._set_selected_feature(w._record.features[-1])
    w._active_session.analysis_results['pcr']='old'
    before=deepcopy(w._record)
    assert w._transform_current_molecule(EditOperation.delete(20,25,'删除选区 DNA'))
    assert w._seq_view._selection is None and w._selected_feature is None
    assert a.analysis_results['invalidated']['status']=='stale' and a.dirty
    assert w._visible_primer_dicts()==[]
    assert w._on_save();assert import_sgene_document(path)[2].primers[0].status=='stale'
    open_record(w,tmp_path,'b','linear');b=w._active_session;b_state=(b.record,b.project,b.workspace,b.selection)
    w._activate_document(a);w._on_undo()
    assert w._record.features==before.features and w._seq_view._selection==(20,25)
    assert a.analysis_results['pcr']=='old' and a.dirty # saved baseline is edited, not original
    w._on_redo();assert not a.dirty and w._selected_feature is None
    assert (b.record,b.project,b.workspace,b.selection)==b_state and not b.undo_stack.can_undo
    other=MainWindow(recovery_root=str(tmp_path/'other_cache'))
    try:
        assert other._open_file(str(path));assert other._visible_primer_dicts()==[]
        assert other._transform_current_molecule(EditOperation.insert(0,'ACG','插入 DNA 序列'))
        assert other._on_save();assert len(import_sgene_document(path)[0])==28
        assert len(w._record)==25
    finally:other.hide();other.deleteLater()


def test_ui_cancel_invalid_preview_and_document_switch(window,tmp_path,monkeypatch):
    w=window;open_record(w,tmp_path);a=w._active_session;w._seq_view.set_selection(2,5)
    d=LengthEditDialog(w._record,w._project_state,w._design_workspace,'insert',(2,5),w)
    ok=d.buttons.button(QDialogButtonBox.StandardButton.Ok)
    assert not ok.isEnabled()
    d.sequence.setPlainText('AAA');assert ok.isEnabled() and '30 → 33' in d.preview.toPlainText()
    assert not a.dirty and not a.undo_stack.can_undo
    d.sequence.setPlainText('N');assert not ok.isEnabled()
    d.deleteLater()
    monkeypatch.setattr(LengthEditDialog,'exec',lambda self:QDialog.DialogCode.Rejected)
    w._on_length_edit('insert');w._on_length_edit('delete');assert not a.dirty
    open_record(w,tmp_path,'b');b=w._active_session;w._activate_document(a)
    def switch(self):w._activate_document(b);return QDialog.DialogCode.Accepted
    monkeypatch.setattr(LengthEditDialog,'exec',switch)
    w._on_length_edit('insert');assert not a.dirty and not b.dirty


def test_ui_render_failure_keeps_state_stack_and_save_failure(window,tmp_path,monkeypatch):
    w=window;path=open_record(w,tmp_path);a=w._active_session
    before=(a.record,a.project,a.workspace,a.selection)
    render=w._render_document;calls=[]
    def fail_once():
        calls.append(1)
        if len(calls)==1:raise RuntimeError('render failure')
        render()
    monkeypatch.setattr(w,'_render_document',fail_once)
    assert not w._run_molecule_transform(EditOperation.insert(1,'A'))
    assert (a.record,a.project,a.workspace,a.selection)==before and not a.undo_stack.can_undo
    monkeypatch.setattr(w,'_render_document',render)
    assert w._transform_current_molecule(EditOperation.delete(25,34))
    original=path.read_bytes()
    import sproutgene
    monkeypatch.setattr(sproutgene,'save',lambda *a,**k:(_ for _ in ()).throw(OSError('disk failed')))
    assert not w._on_save() and path.read_bytes()==original and a.dirty and a.undo_stack.can_undo


def test_origin_insertion_invalidates_wrapped_primer():
    rec,p,ws=fixture()
    primer=PrimerEntity('wrap','wrap',SEQ[28:]+SEQ[:3],28,33,1,'edit:0')
    r=edit_molecule(rec,p,replace(ws,primers=(primer,)),EditOperation.insert(0,'A'))
    assert r.workspace.primers[0].status=='stale'


def test_stale_cds_not_translated_or_drawn(window,tmp_path):
    from sproutgene.core.selection_copy import translate_cds
    w=window;open_record(w,tmp_path)
    w._transform_current_molecule(EditOperation.insert(6,'A'))
    cds=next(f for f in w._record.features if f.type=='CDS')
    with pytest.raises(ValueError,match='失效'):translate_cds(str(w._record.seq),cds)
    assert not w._seq_view._cds


def test_origin_split_cannot_hide_changed_fish_source():
    from sproutgene.core.molecule_transform import transform_molecule
    rec,p,ws=fixture()
    rotated=transform_molecule(rec,p,ws,EditOperation.rotate(6))
    assert len(rotated.workspace.fish_targets[0].source_mapping)==2
    r=edit_molecule(rotated.record,rotated.project,rotated.workspace,EditOperation.insert(0,'A'))
    assert r.workspace.fish_targets==rotated.workspace.fish_targets and r.workspace.probe_runs[0].status=='stale'


def test_repeated_edit_global_transform_save_and_recovery(window,tmp_path):
    from sproutgene.core.session_recovery import restore
    from sproutgene.core.molecule_transform import transform_molecule
    w=window;path=open_record(w,tmp_path)
    for op in [EditOperation.insert(15,'ATCG'),EditOperation.delete(0,2),EditOperation.reverse_complement(),EditOperation.rotate(5)]:
        assert w._transform_current_molecule(op)
    assert w._on_save()
    rec,p,ws=import_sgene_document(path)
    assert p.revision==4 and ws==w._design_workspace and rec.features==w._record.features
    assert w._checkpoint_session()
    sessions,active,errors=restore(tmp_path/'cache',load_document=import_sgene_document)
    assert not errors and sessions[0].record.features==rec.features and sessions[0].workspace==ws
    for _ in range(4):w._on_undo()
    assert str(w._record.seq)==SEQ
    for _ in range(4):w._on_redo()
    assert w._record.features==rec.features and w._project_state==p and not w._is_modified()


def test_ui_actions_no_dna_and_valid_delete_disabled_all(window,tmp_path):
    w=window;w._refresh_molecule_transform_actions()
    assert not w._insert_sequence_action.isEnabled() and not w._delete_sequence_action.isEnabled()
    open_record(w,tmp_path);w._seq_view.set_selection(0,len(SEQ))
    d=LengthEditDialog(w._record,w._project_state,w._design_workspace,'delete',(0,len(SEQ)),w)
    assert not d.buttons.button(QDialogButtonBox.StandardButton.Ok).isEnabled()
    d.deleteLater()


def test_exhaustive_small_insert_selection_and_biological_parts():
    seq='ATGCCGTA';n=len(seq)
    for pos in range(n):
        p=SequenceProject.create('p',seq)
        rec=SeqRecord(Seq(seq),id='p',annotations={'topology':'circular'})
        child=edit_molecule(rec,p,DesignWorkspace(),EditOperation.insert(pos,'CC')).project.current
        tagged=list(range(n));tagged[pos:pos]=['new','new'];m=len(tagged)
        for start in range(n):
            for span in range(1,n+1):
                old=[(start+i)%n for i in range(span)]
                expected=[]
                for j,i in enumerate(old):
                    if i==pos and j>0:expected+=['new','new']
                    expected.append(i)
                a,b=map_edit_selection((start,start+span),child,n)
                assert [tagged[i%m] for i in range(a,b)]==expected
        for strand in (1,-1):
            for s in range(n):
                for e in range(s+1,n+1):
                    f=SeqFeature(FeatureLocation(s,e,strand=strand))
                    rec.features=[f]
                    r=edit_molecule(rec,p,DesignWorkspace(),EditOperation.insert(pos,'CC'))
                    expected=seq[s:e]
                    if s<pos<e:expected=seq[s:pos]+'CC'+seq[pos:e]
                    if strand==-1:expected=str(Seq(expected).reverse_complement())
                    assert str(r.record.features[0].extract(r.record.seq))==expected


def test_legacy_scalar_note_preserved_and_failed_source_not_promoted():
    rec,p,ws=fixture();rec.features[0].qualifiers['note']='原有说明'
    stale=replace(ws.primers[0],status='stale')
    ws=replace(ws,primers=(stale,))
    r=edit_molecule(rec,p,ws,EditOperation.insert(6,'AAA'))
    assert r.record.features[0].qualifiers['note'][0]=='原有说明'
    assert r.workspace.primers[0]==stale
    assert rec.features[0].qualifiers['note']=='原有说明'
