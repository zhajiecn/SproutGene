"""Real Qt worker delivery and one-document annotation transactions; isolated libraries."""
from copy import deepcopy
from dataclasses import replace
import json
import time
import threading
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation
from PySide6.QtCore import Qt, QCoreApplication, QEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox, QInputDialog, QDialog, QLabel
from sproutgene.core.feature_templates import (create_template, FeatureTemplateLibrary,
    template_from_feature, TemplateValidationError)
from sproutgene.core.feature_template_store import (FeatureTemplateStore, FeatureLibraryLockedError,
    FeatureLibraryConflictError, FeatureLibraryStorageError)
from sproutgene.core.feature_template_matching import match_feature_templates
from sproutgene.core.feature_template_annotations import preview_annotations, build_annotation_batch
from sproutgene.core.project_model import SequenceProject
from sproutgene.core.design_workspace import DesignWorkspace, PrimerEntity
from sproutgene.core.fish_sources import target_from_selection
from sproutgene.core.sgene_format import export_sgene, import_sgene_document
from sproutgene.ui.feature_library_dialog import FeatureLibraryDialog, TemplateEditorDialog
from sproutgene.ui.feature_template_match_dialog import TemplateMatchWorker
from sproutgene.ui.main_window import MainWindow

SEQ = 'TTTAACCGTGGGAACCGTAAAACGGTTCCCGAATTCTTT'

def record(sequence=SEQ, topology='linear', features=()):
    return SeqRecord(Seq(sequence), id='target', name='目标中文', features=list(features),
                     annotations={'molecule_type':'DNA','topology':topology})

def search(r, *templates):
    return match_feature_templates(str(r.seq), FeatureTemplateLibrary(tuple(templates),1),
                                  topology=r.annotations['topology'])

def batch(r,result,selected=None,choices=None):
    return build_annotation_batch(r,result,result.matches if selected is None else selected,
                                 orientation_choices=choices,project_id='p',sequence_version='p:0')

@pytest.mark.parametrize('strand',[1,-1,None])
@pytest.mark.parametrize('circular',[False,True])
def test_preview_duplicate_geometry_and_possible_unknown_chain(strand,circular):
    r=record('GTAAAAAACC' if circular else 'AACCGTAAA', 'circular' if circular else 'linear')
    t=create_template('t','AACCGT',strand_policy='unstranded' if strand is None else 'oriented')
    result=search(r,t);match=result.matches[0];loc=match.location(len(r))
    if strand==-1:
        # A reverse biological extraction describes the same physical interval.
        parts=[FeatureLocation(p.start,p.end,strand=-1) for p in reversed(loc.parts)]
        loc=parts[0] if len(parts)==1 else CompoundLocation(parts)
    r.features=[SeqFeature(loc,type=t.feature_type)]
    row=preview_annotations(r,result)[0]
    expected='duplicate' if strand in (1,None) else 'new'
    assert row.status==expected
    if expected=='duplicate':
        with pytest.raises(ValueError):batch(r,result)
    else:assert row.can_select
    r.features[0].location=match.location(len(r),choice=None) if match.is_palindromic else (
        FeatureLocation(loc.start,loc.end) if not circular else CompoundLocation([FeatureLocation(p.start,p.end) for p in match.location(len(r)).parts]))
    row=preview_annotations(r,result)[0]
    assert row.status==('duplicate' if strand is None else 'possible_duplicate') and not row.can_select

@pytest.mark.parametrize('choice',[1,-1,None])
def test_palindrome_requires_explicit_direction_then_constructs(choice):
    r=record('TTGAATTCAA');result=search(r,create_template('pal','GAATTC'))
    assert len(result.matches)==1 and not preview_annotations(r,result)[0].can_select
    with pytest.raises(ValueError):batch(r,result)
    choices={result.matches[0]:choice};b=batch(r,result,choices=choices)
    assert b.added[0].location.strand==choice and str(b.added[0].extract(r.seq))=='GAATTC'
    assert not r.features

@pytest.mark.parametrize('topology,seq',[('linear',SEQ),('circular','GTAAAAAACC')])
def test_full_annotation_provenance_and_source_preservation(topology,seq):
    r=record(seq,topology,[SeqFeature(FeatureLocation(0,2),type='promoter')])
    r.letter_annotations['quality']=list(range(len(r)))
    t=create_template('中文模板','AACCGT',feature_type='CDS',qualifiers={'note':['safe']})
    result=search(r,t);b=batch(r,result);old=r.features[0]
    assert b.record.features[0] is old and len(r.features)==1
    assert b.record.letter_annotations==r.letter_annotations and str(b.record.seq)==seq
    for f,m in zip(b.added,result.matches):
        assert str(f.extract(r.seq))=='AACCGT' and f.location.strand==m.match_strand
        assert 'translation' not in f.qualifiers and 'codon_start' not in f.qualifiers
        assert f.qualifiers['pseudo']==[''] and f.qualifiers['note']==['safe']
        data=json.loads(f.qualifiers['sgene_template_source'][0])
        assert data['template']==t.as_dict() and data['target_project_id']=='p'
        assert data['match_strand']==m.match_strand and data['algorithm']=='exact_dna_v1'
        assert data['library_revision']==1 and f.id!='<unknown id>'

@pytest.mark.parametrize('strand_policy',['oriented','unstranded'])
def test_candidate_conflict_is_decision_not_silent_drop(strand_policy):
    r=record('AACCGT');a=create_template('a','AACCGT',strand_policy=strand_policy)
    b=create_template('b','ACGGTT',strand_policy=strand_policy)
    result=search(r,a,b);rows=preview_annotations(r,result)
    if strand_policy=='unstranded':
        assert all(x.status=='candidate_conflict' for x in rows)
        with pytest.raises(ValueError,match='候选冲突'):batch(r,result)
    else:assert all(x.can_select for x in rows) and len(batch(r,result).added)==2
    assert len(batch(r,result,(result.matches[0],)).added)==1

@pytest.mark.parametrize('change',['seq','topology','metadata','length','invalid_second','incomplete'])
def test_staged_batch_rejects_stale_or_illegal_whole_batch(change):
    r=record();res=search(r,create_template('t','AACCGT'));before=deepcopy(r)
    if change=='seq':r.seq=Seq('C'+SEQ[1:])
    if change=='topology':r.annotations['topology']='circular'
    if change=='metadata':res=replace(res,matches=(replace(res.matches[0],template_version=50),)+res.matches[1:])
    if change=='length':res=replace(res,sequence_length=len(r)+1)
    if change=='invalid_second':res=replace(res,matches=(res.matches[0],replace(res.matches[1],end0=999))+res.matches[2:])
    if change=='incomplete':res=replace(res,complete=False,reason='timeout')
    with pytest.raises(ValueError):batch(r,res)
    assert r.features==before.features


def wait_finished(dialog, timeout=5000):
    deadline=time.monotonic()+timeout/1000
    while dialog.running and time.monotonic()<deadline:QTest.qWait(10)
    assert not dialog.running

def close_test_window(owner):
    """Only queue deletion once the window accepts closing and its workers stop."""
    if owner._feature_template_match_dialog and owner._feature_template_match_dialog.running:
        owner._feature_template_match_dialog.cancel();wait_finished(owner._feature_template_match_dialog)
    # A pending selection timer can start a worker while a dialog closes.
    # Never force-delete its parent after an ignored close event.
    owner.hide()
    owner._selection_info_bar.cancel_tasks()
    deadline = time.monotonic() + 5
    while owner._selection_info_bar.tm_running and time.monotonic() < deadline:
        QTest.qWait(10)
    assert not owner._selection_info_bar.tm_running
    deadline = time.monotonic() + 5
    while not owner.close():
        if time.monotonic() >= deadline:
            pytest.fail("Window did not finish closing after cancellation")
        QCoreApplication.processEvents()
        time.sleep(0.005)
    owner.deleteLater()


@pytest.fixture
def window(tmp_path,monkeypatch):
    monkeypatch.setattr(QMessageBox,'warning',lambda *a,**k:QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Discard)
    store=FeatureTemplateStore(tmp_path/'library'/'lib.json')
    w=MainWindow(recovery_root=str(tmp_path/'sessions'),feature_template_store=store)
    w._hidden_feature_types=set()
    yield w
    for owner in list(w._window_group.windows):
        close_test_window(owner)
    QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)


def open_target(w,tmp_path,name='a',seq=SEQ,topology='linear'):
    p=SequenceProject.create(name,seq,topology)
    r=record(seq,topology,[SeqFeature(FeatureLocation(0,2,strand=1),type='promoter',qualifiers={'label':['old']})])
    r.name=name;r.letter_annotations['quality']=list(range(len(seq)))
    t=target_from_selection(seq,start0=3,end0=min(9,len(seq)),strand=1,source_id=name,source_version=p.current.version_id,name='fish')
    ws=DesignWorkspace((PrimerEntity('p','primer',seq[3:9],3,min(9,len(seq)),1,p.current.version_id),),(t,),())
    path=tmp_path/(name+'.sgene');export_sgene(r,path,project=p,design_workspace=ws)
    assert w._open_file(str(path));w._seq_view.set_selection(3,min(9,len(seq)));w._set_selected_feature(w._record.features[0])
    # Let the debounced selection job finish before testing other controls.
    # Otherwise a loaded runner can correctly disable Apply during that job.
    bar = w._selection_info_bar
    deadline = time.monotonic() + 5
    while bar._tm_timer.isActive() or bar.tm_running:
        if time.monotonic() >= deadline:
            pytest.fail("Selection job did not settle after opening the fixture")
        QCoreApplication.processEvents()
        time.sleep(0.005)
    return path


def seed(w,*templates):
    store=w._feature_template_store
    for t in templates:store.create(t,expected=store.load())
    return store.load()


def run(w):
    d=w._on_template_match();d._select_templates(True);d.start();wait_finished(d)
    return d


def select(d,indices=None):
    # The independent selection preview may still be running when matching
    # finishes. Exercise the dialog only once its normal busy guard clears.
    deadline = time.monotonic() + 5
    while d.busy() and time.monotonic() < deadline:
        QTest.qWait(10)
    assert not d.busy()
    for i in (range(len(d.rows)) if indices is None else indices):
        if d.rows[i].can_select:d.table.item(i,0).setCheckState(Qt.CheckState.Checked)
    d.refresh_apply()


def test_no_document_manager_crud_and_source_actions(window,tmp_path,monkeypatch):
    w=window;assert not w._template_match_action.isEnabled()
    manager=w._on_feature_library();assert manager.new_button.isEnabled()
    assert not manager.feature_button.isEnabled() and not manager.selection_button.isEnabled()
    assert not w._feature_template_store.path.exists()
    def create(dialog):
        dialog.name.setText('中文');dialog.sequence.setPlainText('AACCGT');dialog.save()
        return dialog.result()
    monkeypatch.setattr(TemplateEditorDialog,'exec',create);manager.open_editor()
    snap=w._feature_template_store.load();t=snap.library.templates[0]
    assert manager.list.count()==1 and t.name=='中文' and not w._undo_stack._undo_stack
    def edit(dialog):
        assert not dialog.save_button.isEnabled()
        dialog.name.setText('改名');dialog.save();return dialog.result()
    monkeypatch.setattr(TemplateEditorDialog,'exec',edit);manager.edit_selected()
    assert manager.selected_template().template_version==2 and manager.selected_template().name=='改名'
    raw=w._feature_template_store.path.read_bytes()
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Cancel)
    manager.delete_selected();assert w._feature_template_store.path.read_bytes()==raw
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Yes)
    manager.delete_selected();assert not w._feature_template_store.load().library.templates

@pytest.mark.parametrize('kind,negative,wrap',[('selection',False,False),('selection',True,True),('feature',False,False),('feature',True,True)])
def test_source_ui_provides_correct_sequence_and_history(window,tmp_path,monkeypatch,kind,negative,wrap):
    w=window;open_target(w,tmp_path,seq='GTAAAAAACC' if wrap else SEQ,topology='circular' if wrap else 'linear')
    if wrap:
        w._seq_view.set_selection(6,12)
        parts=[FeatureLocation(6,10,strand=-1),FeatureLocation(0,2,strand=-1)]
        w._record.features[0].location=CompoundLocation(list(reversed(parts)))
    else:
        w._record.features[0].location=FeatureLocation(3,9,strand=1)
    monkeypatch.setattr(QInputDialog,'getItem',lambda *a,**k:('反向互补（−）' if negative else '参考正向（+）',True))
    before=deepcopy(w._record);prototype=w._template_source(kind)
    assert prototype.sequence==('ACGGTT' if negative else 'AACCGT')
    assert prototype.source.kind==kind and prototype.source.sequence_version==w._project_state.current.version_id
    assert w._record.features==before.features and str(w._record.seq)==str(before.seq)
    manager=w._on_feature_library();captured=[]
    monkeypatch.setattr(manager,'open_editor',lambda template:captured.append(template))
    manager.from_source(kind);assert captured[0].sequence==prototype.sequence


def test_source_ui_rejects_gap_and_cancel_is_unchanged(window,tmp_path,monkeypatch):
    w=window;open_target(w,tmp_path)
    w._record.features[0].location=CompoundLocation([FeatureLocation(1,3,strand=1),FeatureLocation(6,9,strand=1)])
    d=w._on_feature_library();d.from_source('feature')
    assert '来源提取失败' in d.message.text() and not w._feature_template_store.path.exists()
    monkeypatch.setattr(QInputDialog,'getItem',lambda *a,**k:('',False))
    assert w._template_source('selection') is None and not w._undo_stack._undo_stack


def test_editor_invalid_save_failure_stale_revision_preserves_input(window,monkeypatch):
    store=window._feature_template_store;manager=window._on_feature_library()
    def fail(dialog):
        dialog.name.setText('a');dialog.sequence.setPlainText('AACCGT')
        assert dialog.save_button.isEnabled()
        dialog.qualifiers.setPlainText('{"note":["a"],"note":["b"]}')
        assert not dialog.save_button.isEnabled() and dialog.preview.toPlainText()==''
        dialog.qualifiers.setPlainText('{}')
        store.create(create_template('peer','TTGGCC'),expected=store.load())
        dialog.save()
        assert '保存失败' in dialog.message.text() and dialog.sequence.toPlainText()=='AACCGT'
        assert dialog.result()!=QDialog.DialogCode.Accepted
        dialog.reject();return dialog.result()
    monkeypatch.setattr(TemplateEditorDialog,'exec',fail);manager.open_editor()
    assert [t.name for t in store.load().library.templates]==['peer']


def test_editor_disk_error_no_overwrite(window,monkeypatch):
    store=window._feature_template_store;seed(window,create_template('a','AACCGT'));raw=store.path.read_bytes()
    d=window._on_feature_library()
    monkeypatch.setattr(store,'edit',lambda *a,**k:(_ for _ in ()).throw(OSError('disk full')))
    def edit(editor):
        editor.name.setText('changed');editor.save();assert 'disk full' in editor.message.text()
        assert editor.name.text()=='changed';editor.reject();return editor.result()
    monkeypatch.setattr(TemplateEditorDialog,'exec',edit);d.edit_selected()
    assert store.path.read_bytes()==raw


def test_editor_negative_source_policy_and_manual_override():
    r=record('ACGGTT');p=SequenceProject.create('p',str(r.seq),'linear')
    t=template_from_feature(r,p,SeqFeature(FeatureLocation(0,6,strand=-1),type='promoter'))
    d=TemplateEditorDialog(template=t,editing=True,save_callback=lambda t:None)
    d.policy.setCurrentIndex(d.policy.findData('unstranded'))
    assert d.staged_template.sequence=='ACGGTT' and d.staged_template.source==t.source
    d.sequence.setPlainText('TTTT');assert d.staged_template is None
    d.manual.setChecked(True);assert d.staged_template.source.kind=='manual'
    d.close();d.deleteLater()


def test_manager_corrupt_library_explicit_error_keeps_bytes(window):
    store=window._feature_template_store;store.path.parent.mkdir();store.path.write_text('{bad')
    d=window._on_feature_library()
    assert '加载失败' in d.message.text() and not d.new_button.isEnabled()
    assert store.path.read_text()=='{bad'


def test_real_async_complete_preview_and_one_command(window,tmp_path):
    w=window;open_target(w,tmp_path);seed(w,create_template('模板','AACCGT',feature_type='CDS'))
    old_record=w._record;old_project=w._project_state;old_ws=w._design_workspace;old_feature=w._selected_feature
    w._active_session.analysis_results={'prior':{'a':1}}
    widget=QLabel('analysis');w._active_session.extra_views=[(widget,'analysis')];w._tab_widget.addTab(widget,'analysis')
    old_selection=w._seq_view._selection
    w._capture_document();old_analysis=deepcopy(w._active_session.analysis_results)
    d=run(w);assert d.result.complete and len(d.rows)==3 and not d.apply_button.isEnabled()
    assert all(d.table.item(i,0).checkState()==Qt.CheckState.Unchecked for i in range(3))
    d.table.setCurrentCell(2,1);assert 'AACCGT' in d.preview.toPlainText() and '模板完整快照' in d.preview.toPlainText()
    assert w._seq_view._selection==old_selection
    select(d);assert d.apply_button.isEnabled();assert d.apply_selected()
    assert len(w._record.features)==4 and w._project_state is old_project and w._design_workspace is old_ws
    assert w._record.features[0] is old_feature and w._selected_feature is old_feature
    assert w._record.letter_annotations==old_record.letter_annotations
    assert w._seq_view._selection==old_selection and len(w._undo_stack._undo_stack)==1 and w._is_modified()
    features=deepcopy(w._record.features);assert w._active_session.analysis_results['invalidated']['status']=='stale'
    w._on_undo();assert w._record is old_record and w._selected_feature is old_feature
    assert w._active_session.analysis_results==old_analysis and w._active_session.extra_views==[(widget,'analysis')]
    assert w._seq_view._selection==old_selection
    w._on_redo();assert w._record.features==features and len(w._undo_stack._undo_stack)==1

@pytest.mark.parametrize('choice',[1,-1,None])
def test_ui_palindrome_choice_and_add(window,tmp_path,choice):
    w=window;open_target(w,tmp_path);seed(w,create_template('pal','GAATTC'));d=run(w)
    assert len(d.rows)==1 and not d.rows[0].can_select
    combo=d.table.cellWidget(0,5);combo.setCurrentIndex(combo.findData(choice))
    assert d.rows[0].can_select;select(d);assert d.apply_button.isEnabled();assert d.apply_selected()
    assert w._record.features[-1].location.strand==choice


def test_ui_duplicate_overlap_candidate_conflict(window,tmp_path):
    w=window;open_target(w,tmp_path)
    w._record.features += [SeqFeature(FeatureLocation(3,9,strand=None),type='misc_feature'),
                           SeqFeature(FeatureLocation(12,18,strand=1),type='misc_feature')]
    seed(w,create_template('a','AACCGT'),create_template('b','ACGGTT',strand_policy='unstranded'))
    d=run(w);assert any(r.status=='duplicate' for r in d.rows) and any(r.status=='possible_duplicate' for r in d.rows)
    select(d);assert not d.apply_button.isEnabled() or len(d.selected_matches())>0
    w._record.features=w._record.features[:1];d.invalidate('annotation changed');d.reload();d._select_templates(True);d.start();wait_finished(d)
    assert all(r.can_select for r in d.rows)
    select(d);assert d.apply_selected()


def test_ui_unstranded_conflict_disables_until_one_selected(window,tmp_path):
    w=window;open_target(w,tmp_path,seq='AACCGT')
    seed(w,create_template('a','AACCGT',strand_policy='unstranded'),create_template('b','ACGGTT',strand_policy='unstranded'))
    d=run(w);select(d);assert not d.apply_button.isEnabled() and '候选冲突' in d.selection_status.text()
    d.table.item(1,0).setCheckState(Qt.CheckState.Unchecked)
    assert d.apply_button.isEnabled() and d.apply_selected()
    assert w._record.features[-1].location.strand is None

@pytest.mark.parametrize('mode',['limit','timeout','cancel','worker_error'])
def test_async_incomplete_never_adds(window,tmp_path,monkeypatch,mode):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));d=w._on_template_match();d._select_templates(True)
    if mode=='limit':d.limit.setValue(1)
    if mode=='timeout':
        import sproutgene.ui.feature_template_match_dialog as module
        real=module.match_feature_templates
        def timed(*a,**k):
            ticks=iter([0,10,20,30,40,50,60]);return real(*a,**k,clock=lambda:next(ticks))
        monkeypatch.setattr(module,'match_feature_templates',timed);d.budget.setValue(.001)
    if mode=='worker_error':
        monkeypatch.setattr(TemplateMatchWorker,'run',lambda self:setattr(self,'error','broken tool'))
    d.start()
    if mode=='cancel':d.cancel()
    wait_finished(d)
    assert '不完整' in d.status.text() and not d.apply_button.isEnabled()
    assert not d.apply_selected() and len(w._record.features)==1 and not w._undo_stack._undo_stack


def slow_worker(monkeypatch):
    entered=threading.Event();release=threading.Event();real=TemplateMatchWorker.run
    def slowed(self):entered.set();release.wait(5);real(self)
    monkeypatch.setattr(TemplateMatchWorker,'run',slowed)
    return entered,release

@pytest.mark.parametrize('mode',['dialog_close','window_close','move'])
def test_running_close_and_move_safe_owned_worker(window,tmp_path,monkeypatch,mode):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'))
    entered,release=slow_worker(monkeypatch);d=w._on_template_match();d._select_templates(True);d.start()
    assert entered.wait(2)
    try:
        if mode=='dialog_close':d.reject();assert d.running and d._closing
        elif mode=='window_close':assert not w.close() and w in w._window_group.windows and d.running
        else:
            with pytest.raises(ValueError,match='模板匹配'):w._window_group.move_current(w)
        assert d._worker is not None
    finally:release.set();wait_finished(d)
    if mode=='dialog_close':assert w._feature_template_match_dialog is None
    elif mode=='window_close':assert not d.apply_button.isEnabled()
    assert len(w._record.features)==1

@pytest.mark.parametrize('mutation',['switch','annotation','seq','library','same_revision_bytes'])
def test_stale_preview_current_document_and_revision_recheck(window,tmp_path,mutation):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));d=run(w);select(d)
    args=(d.result,d.selected_matches(),d.choices,d._context,d.snapshot)
    if mutation=='switch':open_target(w,tmp_path,'b')
    elif mutation=='annotation':w._record.features[0].qualifiers['note']=['changed']
    elif mutation=='seq':w._record.seq=Seq('C'+SEQ[1:])
    elif mutation=='library':w._feature_template_store.edit(d.snapshot.library.templates[0].template_id,expected=d.snapshot,name='changed')
    else:w._feature_template_store.path.write_bytes(w._feature_template_store.path.read_bytes()+b'\n')
    with pytest.raises((ValueError, FeatureLibraryStorageError)):w._commit_template_annotations(*args)
    assert len(w._record.features)==1 and not w._undo_stack._undo_stack
    d.check_context();assert not d.apply_button.isEnabled() and '失效' in d.status.text()


def test_switch_during_search_cancels_old_doc(window,tmp_path,monkeypatch):
    w=window;open_target(w,tmp_path);a=w._active_session;seed(w,create_template('a','AACCGT'))
    entered,release=slow_worker(monkeypatch);d=w._on_template_match();d._select_templates(True);d.start();assert entered.wait(2)
    try:open_target(w,tmp_path,'b');d.check_context();assert d._invalid
    finally:release.set();wait_finished(d)
    assert not d.apply_button.isEnabled() and len(a.record.features)==1 and len(w._record.features)==1


def test_real_checked_library_lock_held_through_commit(window,tmp_path,monkeypatch):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));d=run(w);select(d)
    store=FeatureTemplateStore(w._feature_template_store.path);real=w._execute_document_command;checked=[]
    def execute(cmd):
        with pytest.raises(FeatureLibraryLockedError):store.edit(d.snapshot.library.templates[0].template_id,expected=d.snapshot,name='peer')
        checked.append(True);return real(cmd)
    monkeypatch.setattr(w,'_execute_document_command',execute)
    assert d.apply_selected() and checked and store.load()==d.snapshot
    with store.checked_snapshot(d.snapshot):pass


def test_render_failure_rolls_back_and_preserves_redo(window,tmp_path,monkeypatch):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));d=run(w);select(d);assert d.apply_selected();w._on_undo()
    redo=list(w._undo_stack._redo_stack);before=w._record;analysis=deepcopy(w._active_session.analysis_results)
    d.reload();d._select_templates(True);d.start();wait_finished(d);select(d)
    real=w._render_document;calls=[]
    def fail_once():
        calls.append(1)
        if len(calls)==1:raise RuntimeError('render error')
        return real()
    monkeypatch.setattr(w,'_render_document',fail_once)
    assert not d.apply_selected() and 'render error' in d.status.text()
    assert w._record is before and len(w._record.features)==1
    assert w._undo_stack._redo_stack==redo and not w._undo_stack._undo_stack
    assert w._active_session.analysis_results==analysis
    w._on_redo();assert len(w._record.features)==4


def test_filters_and_crosswindow_owner_command_move_merge(window,tmp_path):
    w=window;path=open_target(w,tmp_path);a=w._active_session;seed(w,create_template('a','AACCGT',feature_type='CDS'))
    open_target(w,tmp_path,'b');b=w._active_session;before_b=deepcopy(b.record.features);w._activate_document(a)
    w._set_hidden_feature_types({'CDS'});d=run(w);select(d);assert d.apply_selected()
    assert len(w._record.features)==4 and w._seq_view._hidden_feature_types=={'CDS'} and w._plasmid_view._hidden_feature_types=={'CDS'}
    assert b.record.features==before_b and not b.undo_stack._undo_stack
    destination=w._window_group.move_current(w)
    assert destination._feature_template_store is w._feature_template_store and destination._active_session is a
    destination._on_undo();assert len(a.record.features)==1 and b.record.features==before_b
    destination._on_redo();assert len(a.record.features)==4 and destination._current_file==str(path)
    w._window_group.merge_into(w);w._activate_document(a);w._on_undo()
    assert len(a.record.features)==1 and b.record.features==before_b
    w._set_hidden_feature_types(set())


def test_peer_library_change_broadcast_invalidates_preview(window,tmp_path):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));d=run(w);select(d)
    peer=w._window_group.new_window(w);manager=peer._on_feature_library()
    new=peer._feature_template_store.edit(d.snapshot.library.templates[0].template_id,expected=d.snapshot,name='peer edit')
    manager.changed.emit(new)
    assert d._invalid and not d.apply_button.isEnabled()
    with pytest.raises((ValueError, FeatureLibraryStorageError)):w._commit_template_annotations(d.result,d.selected_matches(),d.choices,d._context,d.snapshot)
    assert len(w._record.features)==1


def test_annotation_sgene_smoke_snapshot_survives_library_delete(window,tmp_path):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));d=run(w);select(d);assert d.apply_selected()
    target=tmp_path/'annotated.sgene';assert w._save_to_path(str(target))
    store=w._feature_template_store;store.delete(d.snapshot.library.templates[0].template_id,expected=d.snapshot)
    loaded=import_sgene_document(target);assert loaded[0].features==w._record.features and loaded[2]==w._design_workspace
    assert json.loads(loaded[0].features[-1].qualifiers['sgene_template_source'][0])['template']['sequence']=='AACCGT'
    # This source-level smoke does not replace batch-four native save/close/reopen acceptance.


def test_current_busy_analysis_disables_apply(window,tmp_path,monkeypatch):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));d=run(w);select(d)
    monkeypatch.setattr(w,'_template_analysis_busy',lambda:True);d.busy=w._template_analysis_busy
    d.refresh_apply();assert not d.apply_button.isEnabled()
    with pytest.raises(ValueError,match='任务仍在运行'):
        w._commit_template_annotations(d.result,d.selected_matches(),d.choices,d._context,d.snapshot)
    assert len(w._record.features)==1


def test_new_attempt_validation_failure_clears_previous_result(window,tmp_path):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));d=run(w);select(d)
    assert d.apply_button.isEnabled();d._select_templates(False);d.start()
    assert d.result is None and not d.apply_button.isEnabled() and d.table.rowCount()==0
    assert '请至少选择' in d.status.text()


def test_no_hit_full_result_and_matching_progress_delivery(window,tmp_path):
    w=window;open_target(w,tmp_path);seed(w,create_template('absent','CCCCCCCC'));d=run(w)
    assert d.result.complete and d.result.matches==() and '无精确匹配' in d.status.text()
    assert d.progress.value()==100 and not d.apply_button.isEnabled()


def test_real_worker_does_not_block_ui_and_cancel_even_if_finished_delivery_pending(window,tmp_path,monkeypatch):
    from PySide6.QtCore import QTimer
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'))
    entered,release=slow_worker(monkeypatch);d=w._on_template_match();d._select_templates(True);d.start();assert entered.wait(2)
    heartbeat=[];QTimer.singleShot(0,lambda:heartbeat.append(True));QTest.qWait(20)
    assert heartbeat and d.running and d.cancel_button.isEnabled()
    try:d.cancel();assert d._invalid and not d.apply_button.isEnabled()
    finally:release.set();wait_finished(d)
    assert not d.apply_button.isEnabled()


def test_library_change_during_search_cancels_and_retains_current_doc(window,tmp_path,monkeypatch):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'))
    entered,release=slow_worker(monkeypatch);d=w._on_template_match();d._select_templates(True);d.start();assert entered.wait(2)
    try:
        w._feature_template_store.edit(d.snapshot.library.templates[0].template_id,expected=d.snapshot,name='new')
        d.check_context();assert d._invalid and d._worker.token.is_cancelled
    finally:release.set();wait_finished(d)
    assert len(w._record.features)==1 and not d.apply_button.isEnabled()


def test_two_independent_window_groups_share_library_signals_only(window,tmp_path):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));d=run(w);select(d)
    peer=MainWindow(feature_template_store=FeatureTemplateStore(w._feature_template_store.path),recovery_root=str(tmp_path/'peer'))
    try:
        open_target(peer,tmp_path,'peer');before=deepcopy(peer._record.features)
        snap=peer._feature_template_store.load();new=peer._feature_template_store.edit(snap.library.templates[0].template_id,expected=snap,name='new')
        peer._broadcast_template_library(new)
        assert d._invalid and peer._record.features==before and len(w._record.features)==1
    finally:peer.hide();peer.close();peer.deleteLater()


def test_project_save_failure_preserves_added_annotations_dirty_and_undo(window,tmp_path,monkeypatch):
    import sproutgene
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));d=run(w);select(d);assert d.apply_selected()
    old=w._record;path=w._current_file
    monkeypatch.setattr(sproutgene,'save',lambda *a,**k:(_ for _ in ()).throw(OSError('disk failure')))
    assert not w._save_to_path(str(tmp_path/'failed.sgene'))
    assert w._record is old and w._is_modified() and w._current_file==path and len(w._undo_stack._undo_stack)==1
    w._on_undo();assert len(w._record.features)==1


def test_preview_reference_extraction_for_unstranded_reverse_origin():
    r=record('GTAAAAAACC','circular');t=create_template('r','ACGGTT',strand_policy='unstranded')
    res=search(r,t);rows=preview_annotations(r,res,include_sequence=True)
    assert len(rows)==1 and rows[0].extracted_sequence=='AACCGT'
    assert rows[0].location.strand is None and rows[0].match.match_strand==-1
    added=batch(r,res).added[0];assert str(added.extract(r.seq))=='AACCGT'


def test_cancelled_editor_and_match_preview_close_write_nothing(window,tmp_path,monkeypatch):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));raw=w._feature_template_store.path.read_bytes()
    def canceled(dialog):
        dialog.name.setText('cancelled');dialog.sequence.setPlainText('TTGGCC');dialog.reject();return dialog.result()
    monkeypatch.setattr(TemplateEditorDialog,'exec',canceled)
    manager=w._on_feature_library();manager.open_editor();manager.edit_selected()
    d=run(w);select(d);d.reject()
    assert w._feature_template_store.path.read_bytes()==raw and len(w._record.features)==1 and not w._undo_stack._undo_stack


def test_preview_cooperative_cancellation_leaves_all_objects_unchanged():
    from sproutgene.core.tasks import CancellationToken, TaskCancelled
    r=record('A'*200);result=search(r,create_template('dense','AA'));token=CancellationToken();checks=[]
    def cancel_during_preview():
        checks.append(1)
        if len(checks)==2:token.cancel()
        token.raise_if_cancelled()
    with pytest.raises(TaskCancelled):preview_annotations(r,result,check_cancel=cancel_during_preview)
    assert checks==[1,1] and not r.features


def test_adjacent_join_duplicate_normalization_and_full_turn_order():
    r=record('AACCGT');result=search(r,create_template('all','AACCGT'))
    r.features=[SeqFeature(CompoundLocation([FeatureLocation(0,3,strand=1),FeatureLocation(3,6,strand=1)]),type='misc_feature')]
    assert preview_annotations(r,result)[0].status=='duplicate'
    r=record('GT AACC'.replace(' ',''),'circular');result=search(r,create_template('all','AACCGT'))
    row=preview_annotations(r,result)[0]
    assert len(row.location)==len(r) and row.match.wraps_origin and str(row.location.extract(r.seq))=='AACCGT'
    assert len(batch(r,result).added)==1


def test_preview_failure_marks_worker_result_incomplete_at_core_gate(window,tmp_path,monkeypatch):
    import sproutgene.ui.feature_template_match_dialog as module
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'))
    monkeypatch.setattr(module,'preview_annotations',lambda *a,**k:(_ for _ in ()).throw(TimeoutError('preview timeout')))
    d=run(w);assert d.result is not None and not d.result.complete and d.result.reason=='timeout'
    with pytest.raises(ValueError):d.result.require_submittable(d.result.matches)
    assert not d.apply_button.isEnabled() and '不完整' in d.status.text() and not w._undo_stack._undo_stack


def test_cancel_after_worker_finished_before_delivery_is_incomplete(window,tmp_path):
    w=window;open_target(w,tmp_path);seed(w,create_template('a','AACCGT'));d=w._on_template_match();d._select_templates(True);d.start()
    assert d._worker.wait(2000)  # Block only this isolated test before queued finished delivery.
    assert d._worker.result.complete
    d.cancel();wait_finished(d)
    assert not d.result.complete and d.result.reason=='cancelled' and not d.apply_button.isEnabled()
