"""Clipboard edits and independent fragments checked against biological oracles."""
from copy import deepcopy
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation,CompoundLocation,BeforePosition
from PySide6.QtCore import QMimeData,QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication,QDialog,QDialogButtonBox,QMessageBox,QFileDialog
from sproutgene.core.project_model import SequenceProject,EditOperation
from sproutgene.core.clipboard_edit import parse_clipboard_dna
from sproutgene.core.molecule_edit import edit_molecule
from sproutgene.core.selection_document import document_from_selection,PROVENANCE_KEY
from sproutgene.core.fish_sources import target_from_selection,source_mapping_matches_sequence
from sproutgene.core.design_workspace import DesignWorkspace,PrimerEntity,ProbeDesignRun
from sproutgene.core.sgene_format import export_sgene,import_sgene_document
from sproutgene.core.project_persistence import serialize_project,deserialize_project
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.clipboard_edit_dialog import ClipboardEditDialog,SelectionDocumentDialog

SEQ='ATGACCTTAGGTCGAATTCGCTAACCGGTA'


def source(topology='circular',name='clip'):
    p=SequenceProject.create(name,SEQ,topology)
    features=[SeqFeature(FeatureLocation(2,15,strand=1),type='promoter',qualifiers={'label':['中文']}),
              SeqFeature(FeatureLocation(3,12,strand=-1),type='CDS',qualifiers={'translation':['OLD'],'codon_start':['1']}),
              SeqFeature(CompoundLocation([FeatureLocation(22,29,strand=-1),FeatureLocation(0,3,strand=-1)]),type='mRNA'),
              SeqFeature(FeatureLocation(20,25,strand=1),type='misc_feature')]
    rec=SeqRecord(Seq(SEQ),id=name,name=name,features=features,annotations={'molecule_type':'DNA','topology':topology})
    rec.letter_annotations['quality']=list(range(30))
    target=target_from_selection(SEQ,start0=3,end0=12,strand=-1,source_id=name,source_version=p.current.version_id,name='RNA')
    primers=(PrimerEntity('outside','outside','GG'+SEQ[20:25],20,25,1,p.current.version_id),
             PrimerEntity('inside','inside',str(Seq(SEQ[3:12]).reverse_complement()),3,12,-1,p.current.version_id))
    run=ProbeDesignRun('run',target.target_id,target.sequence_sha256,'draft_unchecked','{}','m','r','{}',(),(),(),())
    return rec,p,DesignWorkspace(primers,(target,),(run,))


@pytest.mark.parametrize('text',['ac g\ntt','>one\nAC G\nTT',' \n>one\nacgtt\n'])
def test_clipboard_valid_single_record_and_direction(text):
    assert parse_clipboard_dna(text)=='ACGTT'
    assert parse_clipboard_dna(text,reverse=True)=='AACGT'


@pytest.mark.parametrize('text',['','  ','>empty\n','>a\nACG\n>b\nTTT','ACGU','ACGN','ACG-','1 ACG 3','正向 5′→3′ | ACG','ACG;','ACG\n>foo'])
def test_clipboard_rejects_ambiguous_or_nonsequence_text(text):
    with pytest.raises(ValueError):parse_clipboard_dna(text)


def test_replace_against_independent_sequence_and_feature_oracle():
    for topology in ('linear','circular'):
        rec,p,ws=source(topology)
        for start in range(30):
            for span in (1,3,8,30):
                end=start+span
                if topology=='linear' and end>30:continue
                r=edit_molecule(rec,p,ws,EditOperation.replace(start,end,'GGA'))
                expected=('GGA'+SEQ[end%30:start] if end>30 else SEQ[:start]+'GGA'+SEQ[end:])
                assert str(r.record.seq)==expected and r.project.revision==1
                removed={(start+i)%30 for i in range(span)}
                for old_index,new in zip(r.feature_indices,r.record.features):
                    old=rec.features[old_index];pieces=[]
                    for part in old.location.parts:
                        a,b=int(part.start),int(part.end)
                        piece=SEQ[a:start]+'GGA'+SEQ[end:b] if a<start<end<b else ''.join(SEQ[i] for i in range(a,b) if i not in removed)
                        pieces.append(str(Seq(piece).reverse_complement()) if part.strand==-1 else piece)
                    assert str(new.extract(r.record.seq))==''.join(pieces)
                assert deserialize_project(serialize_project(r.project))==r.project
                assert rec.letter_annotations['quality']==list(range(30))


def test_equal_length_replacement_stales_touched_and_preserves_other_objects():
    rec,p,ws=source();r=edit_molecule(rec,p,ws,EditOperation.replace(5,8,'AAA'))
    assert r.workspace.primers[1].status=='stale' and r.workspace.primers[1].source_version=='clip:0'
    assert r.workspace.primers[0].status=='current' and r.workspace.primers[0].source_version=='clip:1'
    assert r.workspace.fish_targets==ws.fish_targets and r.workspace.probe_runs[0].status=='stale'
    cds=r.record.features[1]
    assert 'translation' not in cds.qualifiers and 'codon_start' not in cds.qualifiers
    assert cds.qualifiers['sgene_frame_review']==['in_frame_requires_review'] and not r.record.letter_annotations


def test_replacement_boundary_clips_without_claiming_inserted_sequence():
    rec,p,ws=source();r=edit_molecule(rec,p,ws,EditOperation.replace(2,5,'AAAAAAAA'))
    assert str(r.record.features[0].extract(r.record.seq))==SEQ[5:15]
    assert r.record.features[0].qualifiers['sgene_edit_status']==['stale']


def test_replace_entire_molecule_is_nonempty_single_version():
    for topology in ('linear','circular'):
        rec,p,ws=source(topology);start=7 if topology=='circular' else 0
        r=edit_molecule(rec,p,ws,EditOperation.replace(start,start+30,'ACGT'))
        assert str(r.record.seq)=='ACGT' and not r.record.features
        assert r.project.current.topology==topology and r.project.revision==1
        assert all(primer.status=='stale' for primer in r.workspace.primers)
        with pytest.raises(ValueError):p.apply(EditOperation.replace(start,start+30,''))


@pytest.mark.parametrize('op',[EditOperation.replace(28,34,'A'),EditOperation.replace(-1,3,'A'),EditOperation.replace(0,31,'A'),EditOperation.replace(1,1,'A')])
def test_invalid_replacement_atomic(op):
    rec,p,ws=source('linear');before=deepcopy(rec)
    with pytest.raises(ValueError):edit_molecule(rec,p,ws,op)
    assert str(rec.seq)==str(before.seq) and rec.features==before.features and p.revision==0


@pytest.mark.parametrize('start,end',[(2,15),(24,36),(0,30),(7,37)])
@pytest.mark.parametrize('reverse',[False,True])
def test_fragment_biological_parts_quality_and_independent_source(start,end,reverse):
    rec,p,ws=source();before=deepcopy(rec)
    r=document_from_selection(rec,p,ws,start,end,name='独立 DNA',reverse=reverse,source_file='/source.sgene')
    selected=[(start+i)%30 for i in range(end-start)];sequence=''.join(SEQ[i] for i in selected)
    assert str(r.record.seq)==(str(Seq(sequence).reverse_complement()) if reverse else sequence)
    assert r.record.letter_annotations['quality']==(selected[::-1] if reverse else selected)
    by_type={f.type:f for f in r.record.features}
    for old in rec.features:
        expected=''
        for part in old.location.parts:
            s=''.join(SEQ[i] for i in range(int(part.start),int(part.end)) if i in selected)
            expected+=str(Seq(s).reverse_complement()) if part.strand==-1 else s
        if expected:
            new=by_type[old.type];assert str(new.extract(r.record.seq))==expected
            assert new.location.strand==(-old.location.strand if reverse else old.location.strand)
            if len(expected)<len(old):assert new.qualifiers['sgene_selection_status']==['clipped']
        else:assert old.type not in by_type
    assert r.project.project_id!=p.project_id and r.project.revision==0
    assert r.project.current.parent_version_id=='clip:0'
    assert r.record.annotations[PROVENANCE_KEY]['source_file']=='/source.sgene'
    assert r.workspace.probe_runs[0].status=='stale' and ws.probe_runs[0].status=='draft_unchecked'
    assert rec.features==before.features and str(rec.seq)==SEQ and rec.letter_annotations==before.letter_annotations
    assert deserialize_project(serialize_project(r.project))==r.project


@pytest.mark.parametrize('reverse',[False,True])
def test_complete_fish_and_primer_migrate_outside_remain_historical(reverse):
    rec,p,ws=source();r=document_from_selection(rec,p,ws,2,15,name='child',reverse=reverse)
    assert r.workspace.primers[0].status=='stale' and r.workspace.primers[0].source_version=='clip:0'
    primer=r.workspace.primers[1];assert primer.status=='current' and primer.source_version==r.project.current.version_id
    assert primer.direction==(1 if reverse else -1)
    target=r.workspace.fish_targets[0];assert target.target_sequence==ws.fish_targets[0].target_sequence
    assert source_mapping_matches_sequence(target,str(r.record.seq),r.project.current.version_id)
    assert all(part.source_id==r.project.project_id for part in target.source_mapping)


def test_clipped_cds_and_fish_do_not_invent_new_transcript():
    rec,p,ws=source();r=document_from_selection(rec,p,ws,5,10,name='clip')
    cds=next(f for f in r.record.features if f.type=='CDS')
    assert 'translation' not in cds.qualifiers and 'codon_start' not in cds.qualifiers
    assert cds.qualifiers['sgene_frame_review']==['clipped_requires_review']
    assert r.workspace.fish_targets==ws.fish_targets and r.workspace.primers[1].status=='stale'
    assert r.workspace.probe_runs[0].status=='stale' and any('FISH' in warning for warning in r.warnings)


def test_topology_unlocated_and_uncertain_features():
    rec,p,ws=source()
    with pytest.raises(ValueError,match='完整'):document_from_selection(rec,p,ws,1,8,name='x',topology='circular')
    assert document_from_selection(rec,p,ws,7,37,name='full',topology='circular',reverse=True).project.current.topology=='circular'
    rec.features.append(SeqFeature(type='misc_feature'))
    assert any('无位置' in warning for warning in document_from_selection(rec,p,ws,2,15,name='x').warnings)
    rec.features[0].location=FeatureLocation(BeforePosition(2),15,strand=1)
    with pytest.raises(ValueError,match='模糊'):document_from_selection(rec,p,ws,2,15,name='x')


@pytest.fixture
def window(tmp_path,monkeypatch):
    monkeypatch.setattr(QMessageBox,'warning',lambda *a,**k:QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Discard)
    original=MainWindow._clipboard_mime_snapshot();w=MainWindow(recovery_root=str(tmp_path/'recovery'))
    rec,p,ws=source();path=tmp_path/'a.sgene';export_sgene(rec,path,project=p,design_workspace=ws)
    assert w._open_file(str(path));w._tab_widget.setCurrentIndex(1);w._seq_view.set_selection(3,12)
    yield w
    for peer in list(w._window_group.windows):
        peer._recovery_timer.stop();peer.hide();peer.close();peer.deleteLater()
    QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete);QApplication.clipboard().setMimeData(original)


def models(session):return str(session.record.seq),deepcopy(session.record.features),session.project,session.workspace,session.dirty


def test_cut_clipboard_and_undo_independence(window):
    w=window;before=models(w._active_session)
    QApplication.clipboard().setText('original')
    assert w._commit_clipboard_edit(EditOperation.delete(3,12,'剪切 DNA 选区'))
    assert QApplication.clipboard().text()==SEQ[3:12] and str(w._record.seq)==SEQ[:3]+SEQ[12:]
    QApplication.clipboard().setText('later clipboard');w._on_undo()
    assert models(w._active_session)==before and w._seq_view._selection==(3,12)
    assert QApplication.clipboard().text()=='later clipboard'
    w._on_redo();assert str(w._record.seq)==SEQ[:3]+SEQ[12:] and w._seq_view._selection is None


@pytest.mark.parametrize('failure',['clipboard','render'])
def test_cut_failure_restores_data_mime_and_stacks(window,monkeypatch,failure):
    w=window;w._transform_current_molecule(EditOperation.insert(18,'A'));w._on_undo()
    before=models(w._active_session);stack=w._undo_stack;redo=stack.redo_description
    w._seq_view.set_selection(3,12);history=list(w._active_session.history)
    mime=QMimeData();mime.setText('sentinel');mime.setData('application/test',b'binary');QApplication.clipboard().setMimeData(mime)
    if failure=='clipboard':
        def failed_write(sequence):
            QApplication.clipboard().setText('partial write');raise OSError('clipboard unavailable')
        monkeypatch.setattr(w,'_write_cut_clipboard',failed_write)
    else:
        render=w._render_document;calls=[]
        def fail_once():
            calls.append(1)
            if len(calls)==1:raise RuntimeError('render failed')
            render()
        monkeypatch.setattr(w,'_render_document',fail_once)
    with pytest.raises((OSError,RuntimeError)):w._commit_clipboard_edit(EditOperation.delete(3,12,'cut'))
    assert models(w._active_session)==before and stack.redo_description==redo and not stack.can_undo
    assert w._seq_view._selection==(3,12) and w._active_session.history==history
    assert QApplication.clipboard().text()=='sentinel' and bytes(QApplication.clipboard().mimeData().data('application/test'))==b'binary'


def test_paste_preview_cancel_invalid_and_context_change(window,monkeypatch,tmp_path):
    w=window;before=models(w._active_session);QApplication.clipboard().setText('ACGN')
    d=ClipboardEditDialog(w._record,w._project_state,w._design_workspace,'paste',(3,12),'ACGN',w)
    assert not d.buttons.button(QDialogButtonBox.StandardButton.Ok).isEnabled()
    d.sequence.setPlainText('>one\nAAA');assert d.operation().kind=='replace'
    assert d.buttons.button(QDialogButtonBox.StandardButton.Ok).isEnabled();d.close();d.deleteLater()
    monkeypatch.setattr(ClipboardEditDialog,'exec',lambda self:QDialog.DialogCode.Rejected)
    assert not w._on_clipboard_edit('paste') and models(w._active_session)==before and QApplication.clipboard().text()=='ACGN'
    rec,p,ws=source(name='b');path=tmp_path/'b.sgene';export_sgene(rec,path,project=p,design_workspace=ws);a=w._active_session
    assert w._open_file(str(path));b=w._active_session;w._activate_document(a)
    monkeypatch.setattr(ClipboardEditDialog,'exec',lambda self:(w._activate_document(b) or QDialog.DialogCode.Accepted))
    assert not w._on_clipboard_edit('paste') and models(a)==before and not b.dirty


def test_cross_origin_paste_one_undo_and_written_base_selection(window):
    w=window;w._seq_view.set_selection(26,34);before=models(w._active_session)
    assert w._commit_clipboard_edit(EditOperation.replace(26,34,'AACGT','反向互补粘贴 DNA'))
    assert str(w._record.seq)=='AACGT'+SEQ[4:26] and w._seq_view._selection==(0,5)
    assert w._project_state.revision==1 and len(w._undo_stack._undo_stack)==1
    w._on_undo();assert models(w._active_session)==before and w._seq_view._selection==(26,34)
    w._on_redo();assert w._seq_view._selection==(0,5)


def test_new_project_save_reopen_edit_and_cross_window_isolation(window,tmp_path):
    w=window;a=w._active_session;before=models(a)
    r=document_from_selection(w._record,w._project_state,w._design_workspace,24,36,name='独立负链',reverse=True,source_file=a.path)
    child=w._open_selection_document(r)
    assert child is w._active_session and child.path is None and child.dirty and not child.undo_stack.can_undo
    assert models(a)==before and len(w._sessions)==2
    path=tmp_path/'child.sgene';assert w._save_to_path(str(path)) and not child.dirty
    actual=import_sgene_document(path)
    assert str(actual[0].seq)==str(r.record.seq) and actual[0].features==r.record.features and actual[0].annotations==r.record.annotations
    assert actual[1]==r.project and actual[2]==r.workspace
    peer=w._on_move_document_window();assert w._active_session is a
    assert peer._commit_clipboard_edit(EditOperation.insert(0,'AAA','粘贴 DNA'))
    assert models(a)==before and '历史来源' in peer._info_view.toPlainText()
    peer._on_undo();assert not child.dirty and models(a)==before
    assert peer._close_document();assert peer._open_file(str(path))
    assert peer._project_state==r.project and not peer._undo_stack.can_undo


def test_new_document_cancel_render_failure_save_cancel_and_failure(window,tmp_path,monkeypatch):
    w=window;a=w._active_session;before=models(a)
    monkeypatch.setattr(SelectionDocumentDialog,'exec',lambda self:QDialog.DialogCode.Rejected)
    assert not w._on_selection_document() and w._sessions==[a] and models(a)==before
    r=document_from_selection(w._record,w._project_state,w._design_workspace,3,12,name='child')
    render=w._render_document;calls=[]
    def fail_once():
        calls.append(1)
        if len(calls)==1:raise RuntimeError('render')
        render()
    monkeypatch.setattr(w,'_render_document',fail_once)
    with pytest.raises(RuntimeError):w._open_selection_document(r)
    assert w._sessions==[a] and w._active_session is a and models(a)==before
    child=w._open_selection_document(r)
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a,**k:('',''))
    assert not w._on_save() and child.path is None and child.dirty
    assert not w._save_to_path(str(tmp_path/'missing'/'child.sgene')) and child.path is None and child.dirty
    assert models(a)==before


def test_new_document_preview_direction_and_topology(window):
    w=window;d=SelectionDocumentDialog(w._record,w._project_state,w._design_workspace,(24,36),parent=w)
    assert not d.topology.model().item(1).isEnabled()
    d.direction.setCurrentIndex(1);assert str(d.result.record.seq)==str(Seq(SEQ[24:]+SEQ[:6]).reverse_complement())
    d.name.clear();assert d.result is None and not d.buttons.button(QDialogButtonBox.StandardButton.Ok).isEnabled()
    d.close();d.deleteLater()


def test_running_tasks_block_edit_and_new_project(window,monkeypatch):
    w=window;before=models(w._active_session);monkeypatch.setattr(w,'_has_running_fish_tasks',lambda *a,**k:True)
    assert not w._on_clipboard_edit('cut') and not w._on_selection_document()
    with pytest.raises(ValueError):w._commit_clipboard_edit(EditOperation.insert(0,'AAA'))
    assert models(w._active_session)==before


def test_text_input_paste_and_cut_do_not_edit_dna(window):
    w=window;w.show();w._sequence_search_bar.show();w._sequence_search_bar._input.setFocus();QApplication.processEvents()
    before=models(w._active_session);QApplication.clipboard().setText('invalid query');w._on_clipboard_edit('paste')
    assert w._sequence_search_bar.query_text=='invalid query' and models(w._active_session)==before
    w._sequence_search_bar._input.selectAll();w._on_clipboard_edit('cut')
    assert not w._sequence_search_bar.query_text and models(w._active_session)==before
    w.hide()


@pytest.mark.parametrize('kind',['cut','paste','reverse_paste'])
def test_real_menu_handler_commits_preview_one_command(window,monkeypatch,kind):
    w=window;QApplication.clipboard().setText('>single\nACGTT')
    monkeypatch.setattr(ClipboardEditDialog,'exec',lambda self:QDialog.DialogCode.Accepted)
    assert w._on_clipboard_edit(kind)
    added='AACGT' if kind=='reverse_paste' else 'ACGTT'
    assert str(w._record.seq)==SEQ[:3]+('' if kind=='cut' else added)+SEQ[12:]
    assert w._project_state.revision==1 and len(w._undo_stack._undo_stack)==1
    w._on_undo();assert str(w._record.seq)==SEQ and not w._active_session.dirty


def test_new_document_file_action_and_context_change(window,monkeypatch):
    w=window;a=w._active_session
    monkeypatch.setattr(SelectionDocumentDialog,'exec',lambda self:QDialog.DialogCode.Accepted)
    w._new_selection_action.trigger()
    assert len(w._sessions)==2 and w._active_session is not a and w._active_session.dirty
    w._activate_document(a);count=len(w._sessions)
    def changed(self):
        w._seq_view.set_selection(4,11)
        return QDialog.DialogCode.Accepted
    monkeypatch.setattr(SelectionDocumentDialog,'exec',changed)
    assert not w._on_selection_document() and len(w._sessions)==count and not a.dirty


def test_paste_at_linear_end_without_selection_and_preview_mode(window,monkeypatch):
    w=window;rec,p,ws=source('linear');w._record=rec;w._project_state=p;w._design_workspace=ws
    w._render_document();w._seq_view.clear_selection();QApplication.clipboard().setText('AAA')
    def accept_insert(self):
        assert self.mode.currentData()=='insert' and not self.mode.model().item(0).isEnabled()
        self.position.setValue(31)
        return QDialog.DialogCode.Accepted
    monkeypatch.setattr(ClipboardEditDialog,'exec',accept_insert)
    assert w._on_clipboard_edit('paste') and str(w._record.seq)==SEQ+'AAA' and w._seq_view._selection==(30,33)


@pytest.mark.parametrize('reverse',[False,True])
def test_primer_tail_and_compound_fish_source_migration(reverse):
    from dataclasses import replace
    from sproutgene.core.fish_sources import target_from_feature
    rec,p,ws=source();target=target_from_feature(SEQ,rec.features[2],source_id=p.project_id,source_version=p.current.version_id,name='compound',circular=True)
    ws=replace(ws,fish_targets=(target,),probe_runs=())
    r=document_from_selection(rec,p,ws,20,36,name='compound-child',reverse=reverse)
    assert r.workspace.primers[0].sequence_5to3==ws.primers[0].sequence_5to3
    assert r.workspace.primers[0].status=='current'
    assert source_mapping_matches_sequence(r.workspace.fish_targets[0],str(r.record.seq),r.project.current.version_id)
    assert r.workspace.fish_targets[0].target_sequence==target.target_sequence


def test_invalid_provenance_is_explained_without_blocking_sequence_view(window):
    from sproutgene.core.selection_document import provenance_summary
    w=window;w._record.annotations[PROVENANCE_KEY]={'schema':1,'model':'selected-dna-v1','ranges0':['bad']}
    assert '无效' in provenance_summary(w._record)
    assert '无效' in w._build_info_text('x',w._record)


def test_paste_failure_keeps_pending_redo_and_new_document_close_cancel(window,monkeypatch):
    w=window;w._commit_clipboard_edit(EditOperation.insert(0,'AAA','paste'));w._on_undo()
    before=models(w._active_session);redo=w._undo_stack.redo_description
    render=w._render_document;calls=[]
    def fail_once():
        calls.append(1)
        if len(calls)==1:raise RuntimeError('render failed')
        render()
    monkeypatch.setattr(w,'_render_document',fail_once)
    with pytest.raises(RuntimeError):w._commit_clipboard_edit(EditOperation.replace(3,12,'AAA','paste'))
    assert models(w._active_session)==before and w._undo_stack.redo_description==redo
    r=document_from_selection(w._record,w._project_state,w._design_workspace,3,12,name='unsaved')
    child=w._open_selection_document(r);sessions=list(w._sessions)
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Cancel)
    assert not w._close_document() and w._sessions==sessions and w._active_session is child and child.dirty


def test_unsaved_dna_identity_in_title_close_prompt_and_save_suggestion(window,monkeypatch):
    w=window
    r=document_from_selection(w._record,w._project_state,w._design_workspace,3,12,name='独立 DNA')
    child=w._open_selection_document(r)
    assert w.windowTitle()=='SproutGene — 独立 DNA *'
    prompts=[]
    def cancel(parent,title,message,*args):
        prompts.append(message)
        return QMessageBox.StandardButton.Cancel
    monkeypatch.setattr(QMessageBox,'question',cancel)
    assert not w._close_document() and prompts==['独立 DNA 有未保存的修改。是否先保存？']
    suggestions=[]
    def save_cancel(parent,title,suggested,*args):
        suggestions.append(suggested)
        return '', ''
    monkeypatch.setattr(QFileDialog,'getSaveFileName',save_cancel)
    assert not w._on_save_as() and suggestions==['独立 DNA'] and child.dirty
