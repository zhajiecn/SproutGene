"""Real document commands following owners, transactional layouts and restart boundaries."""
from pathlib import Path
import json
from copy import deepcopy
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation
from PySide6.QtWidgets import QMessageBox,QFileDialog,QLabel,QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from sproutgene.core.project_model import SequenceProject,EditOperation
from sproutgene.core.design_workspace import DesignWorkspace,FishTarget
from sproutgene.core.sgene_format import export_sgene,import_sgene_document
from sproutgene.core import session_recovery
from sproutgene.ui.main_window import MainWindow

SEQ='ATGACCTTAGGTCGAATTCGCTAACCGGTA'


@pytest.fixture
def window(tmp_path,monkeypatch):
    monkeypatch.setattr(QMessageBox,'warning',lambda *a,**k:QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Discard)
    w=MainWindow(recovery_root=str(tmp_path/'recovery'))
    yield w
    for peer in list(w._window_group.windows):
        peer._recovery_timer.stop();peer.hide();peer.close();peer.deleteLater()
    QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)


def open_file(w,tmp_path,name='a'):
    path=tmp_path/f'{name}.sgene'
    rec=SeqRecord(Seq(SEQ),id=name,name=name,annotations={'topology':'circular','molecule_type':'DNA'},
                  features=[SeqFeature(FeatureLocation(2,12,strand=-1),type='CDS',qualifiers={'label':['中文']})])
    p=SequenceProject.create(name,SEQ)
    export_sgene(rec,path,project=p,design_workspace=DesignWorkspace())
    assert w._open_file(str(path))
    return path


def contents(s):
    return str(s.record.seq) if s.record else None,deepcopy(s.record.features) if s.record else None,s.project,s.workspace,s.dirty


def test_move_preserves_identity_save_baseline_search_digest_and_undo(window,tmp_path):
    w=window;path=open_file(w,tmp_path);a=w._active_session
    w._sequence_search_bar.set_query_text('GAATTC');w._sequence_search_bar._emit_search_requested()
    w._seq_view.set_selection(2,9);w._set_selected_feature(w._record.features[0]);w._log_action('only-a')
    original=contents(a)
    assert w._transform_current_molecule(EditOperation.insert(15,'AAA'))
    edited=contents(a);stack=a.undo_stack
    open_file(w,tmp_path,'b');b=w._active_session;original_b=contents(b)
    w._activate_document(a);w._capture_document();selection=a.selection;analysis=deepcopy(a.analysis_results)
    token=w._design_context_token()
    peer=w._on_move_document_window()
    assert peer and a is peer._active_session and a.owner is peer and a.undo_stack is stack
    assert w._sessions==[b] and w._active_session is b and contents(b)==original_b
    assert contents(a)==edited and a.path==str(path) and a.selection==selection and a.analysis_results==analysis
    assert peer._sequence_search_bar.query_text=='GAATTC' and peer._selected_feature is a.record.features[0]
    assert w._design_context_token()!=token and peer._seq_view._selection==selection
    peer._on_undo();assert contents(a)==original and contents(b)==original_b
    peer._on_redo();assert contents(a)==edited
    assert peer._on_save() and not a.dirty
    peer._on_undo();assert a.dirty
    peer._on_redo();assert not a.dirty
    assert import_sgene_document(path)[1]==a.project


def test_multiple_command_kinds_survive_original_window_deleted(window,tmp_path):
    w=window;open_file(w,tmp_path)
    a=w._active_session
    assert w._replace_sequence_range(0,3,'CCC')
    feature=w._record.features[0]
    assert w._edit_feature(feature,name='changed',type='CDS',strand=-1,start=2,end=12)
    target=FishTarget.from_input('AUGCUAGCUA',name='RNA',source_kind='pasted_rna',representation='rna_u')
    w.add_fish_target(target)
    assert w._transform_current_molecule(EditOperation.rotate(5))
    final=contents(a)
    peer=w._on_move_document_window()
    # Merge into peer closes/deletes the original window: no old-window callbacks remain.
    assert peer._on_merge_document_windows()
    QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)
    for _ in range(3):peer._on_undo()
    assert peer._record.features[0] is feature
    peer._on_undo()
    assert str(peer._record.seq)==SEQ and not peer._design_workspace.fish_targets and not a.dirty
    for _ in range(4):peer._on_redo()
    assert contents(a)==final


def test_retained_analysis_page_reparented_in_undo_history(window,tmp_path):
    w=window;open_file(w,tmp_path)
    page=QLabel('historical result',w._tab_widget)
    w._tab_widget.addTab(page,'analysis');w._tab_widget.setCurrentIndex(3)
    assert w._transform_current_molecule(EditOperation.insert(15,'A'))
    assert not w._active_session.extra_views
    peer=w._on_move_document_window();assert peer._on_merge_document_windows()
    QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)
    peer._on_undo()
    assert peer._tab_widget.widget(3) is page and page.text()=='historical result'
    assert peer._tab_widget.currentIndex()==3
    peer._on_redo();assert peer._tab_widget.count()==3


def test_merge_order_target_active_and_undo_redo_branches(window,tmp_path):
    w=window;open_file(w,tmp_path,'a');a=w._active_session
    open_file(w,tmp_path,'b');b=w._active_session
    peer=w._on_move_document_window();assert peer._active_session is b
    assert peer._replace_sequence_range(0,3,'CCC');peer._on_undo();assert b.undo_stack.can_redo
    open_file(w,tmp_path,'c');c=w._active_session
    assert w._on_merge_document_windows()
    assert w._sessions==[a,c,b] and w._active_session is c and len(w._window_group.windows)==1
    w._activate_document(b);w._on_redo();assert str(b.record.seq).startswith('CCC')
    assert str(a.record.seq)==str(c.record.seq)==SEQ


def test_global_open_deduplicates_and_save_as_cannot_overwrite_other_window(window,tmp_path):
    w=window;pa=open_file(w,tmp_path,'a');a=w._active_session
    pb=open_file(w,tmp_path,'b');peer=w._on_move_document_window();b=peer._active_session
    assert peer._open_file(str(pa.parent/'.'/'a.sgene'))
    assert len(peer._sessions)==len(w._sessions)==1 and w._active_session is a
    original=pb.read_bytes();assert not w._save_to_path(pb) and pb.read_bytes()==original
    assert a.path==str(pa) and b.path==str(pb)


@pytest.mark.parametrize('kind',['construct','render','checkpoint'])
def test_move_failures_restore_models_owner_layout_and_cache(window,tmp_path,monkeypatch,kind):
    w=window;open_file(w,tmp_path,'a');a=w._active_session
    open_file(w,tmp_path,'b');b=w._active_session;before=[contents(s) for s in w._sessions]
    w._recovery_enabled=True;w._recovery_armed=True
    assert w._checkpoint_session();manifest=Path(w._recovery_root)/'manifest.json';old=manifest.read_bytes()
    group=w._window_group
    if kind=='construct':monkeypatch.setattr(group,'new_window',lambda source:(_ for _ in ()).throw(RuntimeError('construct')))
    elif kind=='checkpoint':monkeypatch.setattr(group,'checkpoint',lambda *a,**k:(_ for _ in ()).throw(OSError('disk failed')))
    else:
        render=w._render_document;count=[]
        def fail_once():
            count.append(1)
            if len(count)==1:raise RuntimeError('render')
            render()
        monkeypatch.setattr(w,'_render_document',fail_once)
    assert not w._on_move_document_window()
    assert w._sessions==[a,b] and w._active_session is b and len(group.windows)==1
    assert all(s.owner is w for s in w._sessions) and [contents(s) for s in w._sessions]==before
    assert manifest.read_bytes()==old and not group.busy


def test_merge_checkpoint_failure_keeps_all_windows_and_commands(window,tmp_path,monkeypatch):
    w=window;open_file(w,tmp_path,'a');a=w._active_session
    open_file(w,tmp_path,'b');peer=w._on_move_document_window();b=peer._active_session
    peer._replace_sequence_range(0,3,'CCC');before=contents(b)
    w._recovery_enabled=True;w._recovery_armed=True
    assert w._checkpoint_session();manifest=Path(w._recovery_root)/'manifest.json';original=manifest.read_bytes()
    monkeypatch.setattr(w._window_group,'checkpoint',lambda *a,**k:(_ for _ in ()).throw(OSError('failure')))
    assert not w._on_merge_document_windows()
    assert w._sessions==[a] and peer._sessions==[b] and b.owner is peer and contents(b)==before
    assert len(w._window_group.windows)==2 and manifest.read_bytes()==original
    peer._on_undo();assert str(peer._record.seq)==SEQ


def test_dirty_new_fish_workspace_moves_and_undo_preserved(window):
    w=window;w._on_new_fish_workspace()
    t=FishTarget.from_input('AUGCUAGCUA',name='RNA',source_kind='pasted_rna',representation='rna_u')
    w.add_fish_target(t);s=w._active_session
    peer=w._on_move_document_window()
    assert not w._sessions and peer._active_session is s and s.fish_mode and s.dirty and s.path is None
    peer._on_undo();assert not s.dirty and not s.workspace.fish_targets
    peer._on_redo();assert s.dirty and s.workspace.fish_targets==(t,)


@pytest.mark.parametrize('mode',['cancel','save_failure','save_as_cancel'])
def test_global_quit_cancel_and_failure_close_no_window(window,tmp_path,monkeypatch,mode):
    import sproutgene
    w=window;open_file(w,tmp_path,'a');w._replace_sequence_range(0,3,'CCC')
    open_file(w,tmp_path,'b');peer=w._on_move_document_window();peer._replace_sequence_range(0,3,'AAA')
    if mode=='cancel':
        answers=iter([QMessageBox.StandardButton.Discard,QMessageBox.StandardButton.Cancel])
        monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:next(answers))
    else:
        monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Save)
        if mode=='save_failure':monkeypatch.setattr(sproutgene,'save',lambda *a,**k:(_ for _ in ()).throw(OSError('full')))
        else:
            w._active_session.path=None
            monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a,**k:('',''))
    assert not w._window_group.quit_all()
    assert len(w._window_group.windows)==2 and w._sessions and peer._sessions
    assert all(s.dirty for win in w._window_group.windows for s in win._sessions)


def test_current_window_save_all_does_not_save_peer(window,tmp_path):
    w=window;pa=open_file(w,tmp_path,'a');a=w._active_session
    w._replace_sequence_range(0,3,'CCC')
    pb=open_file(w,tmp_path,'b');peer=w._on_move_document_window();b=peer._active_session
    peer._replace_sequence_range(0,3,'AAA');assert peer._on_save_all()
    assert a.dirty and not b.dirty and str(import_sgene_document(pa)[0].seq)==SEQ
    assert str(import_sgene_document(pb)[0].seq).startswith('AAA')


def test_two_windows_checkpoint_and_restart_rebuilds_owners_not_undo(window,tmp_path):
    w=window;open_file(w,tmp_path,'a');a=w._active_session
    w._replace_sequence_range(0,3,'CCC');w._seq_view.set_selection(2,7)
    open_file(w,tmp_path,'b');peer=w._on_move_document_window();b=peer._active_session
    peer._replace_sequence_range(0,3,'AAA');peer._seq_view.set_selection(10,15)
    peer._sequence_search_bar.set_query_text('GAATTC');peer._sequence_search_bar._emit_search_requested()
    peer._seq_view.set_selection(10,15)
    w._window_group.active=peer
    assert w._checkpoint_session()
    data=json.loads((Path(w._recovery_root)/'manifest.json').read_text(encoding="utf-8"))
    assert data['version']==2 and len(data['windows'])==2 and len(data['documents'])==2
    new=MainWindow(recovery_root=w._recovery_root)
    try:
        assert new._restore_session()==2 and len(new._window_group.windows)==2
        windows=new._window_group.windows
        assert windows[0]._sessions[0].session_id==a.session_id and windows[1]._sessions[0].session_id==b.session_id
        assert windows[0]._seq_view._selection==(2,7) and windows[1]._seq_view._selection==(10,15)
        assert new._window_group.active is windows[1]
        assert all(s.owner is win and s.dirty and not s.undo_stack.can_undo for win in windows for s in win._sessions)
        assert windows[1]._sequence_search_result.query=='GAATTC'
        assert new._restore_session()==0 and len(new._window_group.windows)==2
    finally:
        for win in list(new._window_group.windows):win.hide();win.close();win.deleteLater()


def test_quit_discard_checkpoint_keeps_windows_without_resurrecting_edits(window,tmp_path):
    w=window;pa=open_file(w,tmp_path,'a');w._replace_sequence_range(0,3,'CCC')
    open_file(w,tmp_path,'b');peer=w._on_move_document_window();peer._replace_sequence_range(0,3,'AAA')
    w._recovery_enabled=True;w._recovery_armed=True
    assert w._window_group.quit_all() and not w._window_group.windows
    sessions,_,errors=session_recovery.restore(w._recovery_root,load_document=w._load_document)
    layout,_,layout_errors=session_recovery.restore_layout(w._recovery_root,sessions)
    assert not errors and not layout_errors and len(layout)==2 and len(sessions)==2
    assert all(str(s.record.seq)==SEQ and not s.dirty for s in sessions)


def test_legacy_manifest_and_corrupt_window_layout(window,tmp_path):
    w=window;open_file(w,tmp_path);w._capture_document()
    root=tmp_path/'legacy';session_recovery.checkpoint(root,w._sessions,w._active_session.session_id,load_document=w._load_document)
    old=MainWindow(recovery_root=str(root))
    try:
        assert old._restore_session()==1 and len(old._window_group.windows)==1
    finally:old.hide();old.close();old.deleteLater()
    root2=Path(w._recovery_root);assert w._checkpoint_session();data=json.loads((root2/'manifest.json').read_text(encoding="utf-8"))
    data['windows'].append(dict(data['windows'][0],id='another'))
    (root2/'manifest.json').write_text(json.dumps(data))
    sessions,_,_=session_recovery.restore(root2,load_document=w._load_document)
    layout,_,errors=session_recovery.restore_layout(root2,sessions)
    assert errors and len(layout)==1 and len(layout[0]['documents'])==1


def test_blocked_tasks_do_not_move_or_merge(window,tmp_path,monkeypatch):
    w=window;open_file(w,tmp_path);a=w._active_session
    monkeypatch.setattr(w,'_has_running_fish_tasks',lambda cancel=False:True)
    assert not w._on_move_document_window() and w._sessions==[a] and a.owner is w
    assert not w._window_group.quit_all()


def test_close_window_keeps_other_window_dirty_checkpoint(window,tmp_path,monkeypatch):
    w=window;open_file(w,tmp_path,'a');a=w._active_session
    open_file(w,tmp_path,'b');peer=w._on_move_document_window();b=peer._active_session
    peer._replace_sequence_range(0,3,'CCC')
    w._recovery_enabled=True;w._recovery_armed=True
    assert w._window_group.close_window(w,prompt=True)
    sessions,_,errors=session_recovery.restore(w._recovery_root,load_document=w._load_document)
    layout,_,errors2=session_recovery.restore_layout(w._recovery_root,sessions)
    assert not errors and not errors2 and len(sessions)==1 and sessions[0].session_id==b.session_id and sessions[0].dirty
    assert len(layout)==1 and layout[0]['id']==peer._window_id and b.owner is peer


def test_discard_length_change_does_not_restore_out_of_bounds_selection(window,tmp_path):
    w=window;open_file(w,tmp_path)
    w._transform_current_molecule(EditOperation.insert(0,'A'*40));w._seq_view.set_selection(45,60)
    assert w._checkpoint_session(for_exit=True)
    sessions,_,errors=session_recovery.restore(w._recovery_root,load_document=w._load_document)
    assert not errors and len(sessions)==1 and str(sessions[0].record.seq)==SEQ
    assert sessions[0].selection is None and not sessions[0].dirty


def test_moved_undo_failure_retains_stack_models_and_peer(window,tmp_path,monkeypatch):
    w=window;open_file(w,tmp_path,'a');a=w._active_session
    open_file(w,tmp_path,'b');w._transform_current_molecule(EditOperation.insert(15,'AAA'))
    peer=w._on_move_document_window();b=peer._active_session;before=contents(b)
    render=peer._render_document;calls=[]
    def fail_once():
        calls.append(1)
        if len(calls)==1:raise RuntimeError('undo render')
        render()
    monkeypatch.setattr(peer,'_render_document',fail_once)
    with pytest.raises(RuntimeError):peer._on_undo()
    assert contents(b)==before and b.undo_stack.can_undo and not b.undo_stack.can_redo and a.owner is w
    peer._on_undo();assert str(b.record.seq)==SEQ


def test_repeated_move_merge_and_pending_redo(window,tmp_path):
    w=window;open_file(w,tmp_path);a=w._active_session
    w._replace_sequence_range(0,3,'CCC');w._on_undo()
    for _ in range(4):
        peer=w._on_move_document_window();assert a.owner is peer and a.undo_stack.can_redo
        assert w._on_merge_document_windows();assert a.owner is w and len(w._window_group.windows)==1
    w._on_redo();assert str(w._record.seq).startswith('CCC')


def test_window_menu_and_partial_restore_layout(window,tmp_path):
    w=window;assert not w._move_window_action.isEnabled() and not w._merge_windows_action.isEnabled()
    open_file(w,tmp_path,'a');open_file(w,tmp_path,'b');peer=w._on_move_document_window()
    assert w._merge_windows_action.isEnabled() and peer._merge_windows_action.isEnabled()
    assert w._checkpoint_session()
    root=Path(w._recovery_root);data=json.loads((root/'manifest.json').read_text(encoding="utf-8"))
    (root/data['documents'][1]['snapshot']).unlink()
    restored=MainWindow(recovery_root=str(root))
    try:
        assert restored._restore_session()==1
        assert sum(len(win._sessions) for win in restored._window_group.windows)==1
        assert all(s.owner is win for win in restored._window_group.windows for s in win._sessions)
    finally:
        for win in list(restored._window_group.windows):win.hide();win.close();win.deleteLater()


def test_macos_quit_action_routes_through_group_preflight(window,tmp_path,monkeypatch):
    from PySide6.QtGui import QAction
    w=window;open_file(w,tmp_path,'a')
    open_file(w,tmp_path,'b');peer=w._on_move_document_window()
    calls=[]
    monkeypatch.setattr(w,'_preflight_close',lambda sessions:calls.append('a') or True)
    monkeypatch.setattr(peer,'_preflight_close',lambda sessions:calls.append('b') or False)
    action=next(a for a in peer._file_menu.actions() if a.text().startswith('退出'))
    assert action.menuRole()==QAction.MenuRole.QuitRole
    action.trigger()
    assert calls==['a','b'] and len(w._window_group.windows)==2
