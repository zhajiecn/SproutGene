"""G5 final closure: actual UI document reopening, source independence and restart."""
from copy import deepcopy
import json
from pathlib import Path
import shutil
import pytest
from PySide6.QtWidgets import QFileDialog, QMessageBox, QApplication
from PySide6.QtCore import QCoreApplication, QEvent
from sproutgene.core.feature_templates import create_template
from sproutgene.core.feature_template_store import FeatureTemplateStore
from sproutgene.core import session_recovery
from sproutgene.core.sgene_format import import_sgene_document
from sproutgene.ui.main_window import MainWindow
from tests.test_g5_feature_template_ui import close_test_window, window, open_target, seed, run, select


def annotate(w,policy='oriented'):
    seed(w,create_template('目的片段','AACCGT',feature_type='CDS',strand_policy=policy),
         create_template('回文模板','GAATTC'))
    d=run(w)
    for row in d.rows:
        if row.match.requires_orientation_choice:d.choose_direction(row.match,-1)
    select(d);assert d.apply_selected();d.reject()
    return deepcopy(w._record),w._project_state,w._design_workspace


def semantic(w,expected):
    rec,project,workspace=expected
    assert str(w._record.seq)==str(rec.seq) and w._record.features==rec.features
    assert w._record.letter_annotations==rec.letter_annotations
    assert w._project_state==project and w._design_workspace==workspace
    for f in w._record.features:
        if 'sgene_template_source' in f.qualifiers:
            data=json.loads(f.qualifiers['sgene_template_source'][0])
            assert data['target_project_id']==project.project_id
            assert data['target_version']==project.current.version_id
            assert data['template']['name'] in ('目的片段','回文模板')
            assert data['template']['template_version']==1
            assert data['annotation_strand']==f.location.strand
    assert not w._is_modified()

@pytest.mark.parametrize('topology',['linear','circular'])
@pytest.mark.parametrize('policy',['oriented','unstranded'])
def test_save_close_actual_reopen_continue_edit_search_undo(window,tmp_path,topology,policy):
    w=window;open_target(w,tmp_path,topology=topology);expected=annotate(w,policy)
    dest=tmp_path/'annotated.sgene';assert w._save_to_path(str(dest));assert w._close_document()
    assert w._record is None and not w._sessions;assert w._open_file(str(dest));semantic(w,expected)
    assert not w._undo_stack.can_undo and not w._undo_stack.can_redo
    old=next(f for f in w._record.features if 'sgene_template_source' in f.qualifiers)
    provenance=old.qualifiers['sgene_template_source'][:]
    assert w._edit_feature(old,name='重开后复核',type='CDS',strand=old.location.strand,
                           start=int(old.location.start),end=int(old.location.end))
    assert w._is_modified();w._on_undo();semantic(w,expected);w._on_redo();assert w._is_modified()
    w._on_undo();w._on_sequence_search_requested('AACCGT',True)
    assert w._sequence_search_result is not None and len(w._sequence_search_result.matches)==3
    assert next(f for f in w._record.features if f.id==old.id).qualifiers['sgene_template_source']==provenance

@pytest.mark.parametrize('change',['edit','delete','move_directory','corrupt'])
def test_reopen_independent_of_live_library(window,tmp_path,change):
    w=window;open_target(w,tmp_path);expected=annotate(w);dest=tmp_path/'saved.sgene'
    assert w._save_to_path(str(dest));assert w._close_document();store=w._feature_template_store
    snap=store.load()
    if change=='edit':store.edit(snap.library.templates[0].template_id,expected=snap,name='已改名',sequence='CCCCCCCC')
    elif change=='delete':
        for t in snap.library.templates:store.delete(t.template_id,expected=store.load())
    elif change=='move_directory':store.path.parent.rename(tmp_path/'moved-library')
    else:store.path.write_text('{damaged')
    assert w._open_file(str(dest));semantic(w,expected)
    assert w._record.features[-1].qualifiers['sgene_template_source']==expected[0].features[-1].qualifiers['sgene_template_source']
    if change=='corrupt':
        manager=w._on_feature_library();assert '加载失败' in manager.message.text()
        assert store.path.read_text()=='{damaged';semantic(w,expected);manager.reject()


def test_save_dialog_cancel_and_close_cancel_keep_original_dirty(window,tmp_path,monkeypatch):
    w=window;path=open_target(w,tmp_path);expected=annotate(w);raw=path.read_bytes();active=w._active_session
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a,**k:('', ''))
    assert not w._on_save_as();assert w._active_session is active and w._is_modified() and path.read_bytes()==raw
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Cancel)
    assert not w._close_document();assert w._active_session is active and w._record.features==expected[0].features
    assert w._undo_stack.can_undo;w._on_undo();assert not w._is_modified()


def test_real_disk_failure_preserves_file_project_and_retries(window,tmp_path,monkeypatch):
    import sproutgene.core.sgene_format as fmt
    w=window;path=open_target(w,tmp_path);expected=annotate(w);raw=path.read_bytes();replace_fn=fmt.os.replace
    def failing_replace(src,dst):
        if Path(dst).resolve()==path.resolve():raise OSError('injected atomic replace failure')
        return replace_fn(src,dst)
    monkeypatch.setattr(fmt.os,'replace',failing_replace)
    assert not w._on_save() and path.read_bytes()==raw and w._is_modified()
    assert w._record.features==expected[0].features and w._undo_stack.can_undo
    monkeypatch.setattr(fmt.os,'replace',replace_fn);assert w._on_save();assert w._close_document();assert w._open_file(str(path))
    semantic(w,expected)


def test_two_windows_independent_save_move_merge_close_and_reopen(window,tmp_path):
    w=window;pa=open_target(w,tmp_path);a=w._active_session;expected_a=annotate(w)
    pb=open_target(w,tmp_path,'b');b=w._active_session;before_b=deepcopy(b.record)
    w._activate_document(a);peer=w._window_group.move_current(w)
    assert peer._active_session is a and w._active_session is b and not b.dirty
    assert peer._on_save();assert import_sgene_document(pa)[0].features==expected_a[0].features
    assert pb.read_bytes() and b.record.features==before_b.features
    w._record.features[0].qualifiers['note']=['B 的独立编辑'];w._update_modified_state();assert b.dirty
    assert w._on_save();assert not a.dirty and not b.dirty
    assert peer._window_group.merge_into(peer)
    for s in (a,b):
        peer._activate_document(s);assert peer._close_document()
    assert peer._open_file(str(pa));semantic(peer,expected_a)
    assert peer._open_file(str(pb));assert peer._record.features[0].qualifiers['note']==['B 的独立编辑']
    assert not peer._undo_stack.can_undo

@pytest.mark.parametrize('dirty',[False,True])
def test_restart_two_windows_annotations_selection_filters_and_library_missing(window,tmp_path,dirty):
    w=window;pa=open_target(w,tmp_path);a=w._active_session;expected_a=annotate(w)
    if not dirty:assert w._on_save()
    w._seq_view.set_selection(3,9);w._set_hidden_feature_types({'CDS'})
    pb=open_target(w,tmp_path,'b');b=w._active_session;w._activate_document(a)
    peer=w._window_group.move_current(w);peer._seq_view.set_selection(3,9)
    peer._recovery_enabled=True;peer._recovery_armed=True
    root=Path(w._recovery_root);assert peer._checkpoint_session()
    snapshots,_,errors=session_recovery.restore(root,load_document=w._load_document)
    assert not errors and next(s for s in snapshots if s.session_id==a.session_id).dirty==dirty
    # No library lookup should occur when restoring annotations.
    w._feature_template_store.path.parent.rename(tmp_path/'retired-library')
    restored=MainWindow(recovery_root=str(root),feature_template_store=w._feature_template_store)
    try:
        assert restored._restore_session()==2 and len(restored._window_group.windows)==2
        owners={s.session_id:(owner,s) for owner in restored._window_group.windows for s in owner._sessions}
        ra,rs=owners[a.session_id];rb,bs=owners[b.session_id]
        assert ra is not rb and rs.record.features==expected_a[0].features and rs.project==expected_a[1]
        assert rs.workspace==expected_a[2] and rs.dirty==dirty and rs.selection==(3,9)
        assert rs.undo_stack is not bs.undo_stack and not rs.undo_stack.can_undo
        assert ra._seq_view._hidden_feature_types=={'CDS'} and len(rs.record.features)==5
        assert bs.record.features==b.record.features and not bs.dirty
        ra._activate_document(rs);assert ra._on_save();assert ra._close_document();assert ra._open_file(str(pa));semantic(ra,expected_a)
    finally:
        for owner in list(restored._window_group.windows):
            owner._recovery_enabled = False
            close_test_window(owner)
        QApplication.processEvents();w._set_hidden_feature_types(set())


def test_normal_exit_discards_unsaved_batch_and_restores_saved_document(window,tmp_path):
    w=window;path=open_target(w,tmp_path);saved=deepcopy(w._record);annotate(w)
    w._capture_document();w._window_group.checkpoint(w,for_exit=True)
    restored,_,errors=session_recovery.restore(w._recovery_root,load_document=w._load_document)
    assert not errors and len(restored)==1 and not restored[0].dirty
    assert restored[0].record.features==saved.features


def test_failed_checkpoint_retains_prior_manifest_and_current_annotations(window,tmp_path,monkeypatch):
    import sproutgene
    w=window;open_target(w,tmp_path);assert w._checkpoint_session()
    root=Path(w._recovery_root);previous=(root/'manifest.json').read_bytes();expected=annotate(w)
    monkeypatch.setattr(sproutgene,'save',lambda *a,**k:(_ for _ in ()).throw(OSError('checkpoint disk failure')))
    assert not w._checkpoint_session() and (root/'manifest.json').read_bytes()==previous
    assert w._record.features==expected[0].features and w._is_modified() and w._undo_stack.can_undo


def test_keyboard_return_preserves_preview_and_bulk_choices_keep_combo_alive(window,tmp_path):
    from PySide6.QtTest import QTest
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from shiboken6 import Shiboken
    w=window;open_target(w,tmp_path)
    seed(w,create_template('purpose','AACCGT'),create_template('palindrome','GAATTC'))
    d=run(w);result=d.result;count=d.table.rowCount()
    d.table.setFocus();QTest.keyClick(d.table,Qt.Key.Key_Return)
    assert d.result is result and d.table.rowCount()==count
    assert all(not b.autoDefault() and not b.isDefault() for b in d.findChildren(QPushButton))
    pal=next(i for i,row in enumerate(d.rows) if row.match.requires_orientation_choice)
    combo=d.table.cellWidget(pal,5);combo.setCurrentIndex(combo.findData(-1))
    assert Shiboken.isValid(combo) and d.table.cellWidget(pal,5) is combo
    assert d.choices[d.rows[pal].match]==-1 and d.rows[pal].can_select
    d.set_palindrome_direction(1);assert d.choices[d.rows[pal].match]==1
    d._select_candidates(True);assert len(d.selected_matches())==sum(row.can_select for row in d.rows)
    assert d.apply_button.isEnabled()
    d._select_candidates(False);assert not d.apply_button.isEnabled()
    d.reload();assert d.result is None and d.table.rowCount()==0


def test_verified_native_guard_scope_includes_installed_qt_6110():
    from sproutgene.platform.macos_accessibility import AFFECTED_QT_VERSIONS
    assert AFFECTED_QT_VERSIONS==frozenset({'6.11.0','6.11.1','6.11.2'})
