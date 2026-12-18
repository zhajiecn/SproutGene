"""Fifth batch: source independence, corrupted archives, stale history and restart."""
from copy import deepcopy
from dataclasses import replace
import json
from pathlib import Path
import shutil

import pytest
from Bio.Seq import Seq
from PySide6.QtCore import QCoreApplication,QEvent,Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QMessageBox

from sproutgene.core.project_model import EditOperation
from sproutgene.core.sgene_format import export_sgene
from sproutgene.core.sanger_consensus_workspace import workspace_from_record,WORKSPACE_KEY,PRODUCT_KEY
from sproutgene.ui.main_window import MainWindow
from tests.test_g5_consensus_ui import window,setup,open_reference,text_reads,calculate,wait,FIX,REF


def test_review_refresh_never_removes_live_combo_rows(window,tmp_path):
    d=setup(window,tmp_path);text_reads(d,[REF[:12]+'AT'+REF[12:]]);calculate(d)
    removed=[]
    for kind,values in [(1,list('ACGTRYSWKMBDHVN')),(2,['accept','reject','reference']),(0,['exclude']),(2,['accept','reject','reference'])]:
        previous=d.choice.model();previous.rowsRemoved.connect(lambda *args:removed.append(args))
        d.review_kind.setCurrentIndex(kind);d.review_selected(0)
        assert [d.choice.itemData(i) for i in range(d.choice.count())]==values
        assert not removed
    d.reason.setText('原生崩溃回归：保留 AT 插入');assert d.apply_review();wait(d)
    assert d.result.can_save and d.result.product.sequence==REF[:12]+'AT'+REF[12:]
    assert '原生崩溃回归' in d.review_detail.toPlainText()


def ab1_workspace(w,tmp,monkeypatch):
    from PySide6.QtWidgets import QFileDialog
    d=setup(w,tmp,seq='ATGCCAGTTCGA')
    folder=tmp/'original-inputs';folder.mkdir()
    paths=[]
    for name in ('forward','reverse'):
        p=folder/f'{name}.ab1';shutil.copy2(FIX/f'{name}_synthetic.ab1',p);paths.append(str(p))
    monkeypatch.setattr(QFileDialog,'getOpenFileNames',lambda *a,**k:(paths,''))
    d.browse_files();wait(d);run=calculate(d);assert run.can_save
    return d,folder,run


@pytest.mark.parametrize('kind',['ab1','fasta'])
def test_real_close_reopen_after_source_directory_moved(window,tmp_path,monkeypatch,kind):
    from PySide6.QtWidgets import QFileDialog
    if kind=='ab1':d,folder,run=ab1_workspace(window,tmp_path,monkeypatch)
    else:
        d=setup(window,tmp_path);folder=tmp_path/'original-inputs';folder.mkdir()
        p=folder/'reads.fasta';p.write_text('>forward\n'+REF+'\n>reverse\n'+str(Seq(REF).reverse_complement())+'\n')
        monkeypatch.setattr(QFileDialog,'getOpenFileNames',lambda *a,**k:([str(p)],''))
        d.browse_files();wait(d);run=calculate(d)
    source=window._active_session;source_path=tmp_path/'source-archive.sgene'
    assert window._save_to_path(str(source_path))
    product_path=tmp_path/'product-archive.sgene'
    assert window._save_consensus_product(d.workspace,d._context,str(product_path))
    product=window._active_session;d.close()
    assert window._close_document(window._sessions.index(product))
    assert window._close_document(window._sessions.index(source))
    moved=tmp_path/'moved-original-inputs';folder.rename(moved)
    assert not folder.exists()
    assert window._open_file(str(source_path))
    current=window._on_sanger_consensus();assert current.result==run
    assert current.workspace.reads==run.mapping_run.reads and current.save_button.isEnabled()
    observation=next((c.reference0,o) for c in run.columns for o in c.observations if o.raw_index is not None)
    current.show_observation(observation[1],observation[0])
    if kind=='ab1':assert current.trace.isEnabled() and current.trace.trace.channels==run.mapping_run.reads[0].trace.channels
    else:assert not current.trace.isEnabled() and '质量未知' in current.evidence_label.text()
    current.close();assert window._open_file(str(product_path))
    history=window._on_sanger_consensus(history=True)
    assert history.result==run and history.readonly
    history.show_observation(observation[1],observation[0])
    assert history.trace.isEnabled()==(kind=='ab1')


def test_manual_reason_history_independent_of_input_files(window,tmp_path,monkeypatch):
    from PySide6.QtWidgets import QFileDialog
    d=setup(window,tmp_path);folder=tmp_path/'input';folder.mkdir()
    p=folder/'read.fasta';p.write_text('>insertion\n'+REF[:12]+'AT'+REF[12:]+'\n')
    monkeypatch.setattr(QFileDialog,'getOpenFileNames',lambda *a,**k:([str(p)],''))
    d.browse_files();wait(d);calculate(d)
    d.review_kind.setCurrentIndex(2);d.review_selected(0);d.reason.setText('明确理由：合成插入验证，保留原始证据')
    assert d.apply_review();wait(d);run=d.result
    path=tmp_path/'reviewed.sgene';assert window._save_consensus_product(d.workspace,d._context,str(path))
    product=window._active_session;d.close();assert window._close_document(window._sessions.index(product))
    folder.rename(tmp_path/'moved-input');assert window._open_file(str(path))
    h=window._on_sanger_consensus(history=True);h.review_kind.setCurrentIndex(2);h.review_selected(0)
    assert h.result==run and run.decisions[-1].reason in h.review_detail.toPlainText()
    assert run.decisions[-1].timestamp in h.review_detail.toPlainText() and '人工接受' in h.review_detail.toPlainText()


@pytest.mark.parametrize('defect',['null','unknown','missing_field','coverage','raw_index','base','parameters','source_quality','reason'])
def test_invalid_workspace_archive_preserved_and_actions_disabled(window,tmp_path,defect):
    d=setup(window,tmp_path);text_reads(d,[REF]);calculate(d);d.close()
    raw=deepcopy(window._record.annotations[WORKSPACE_KEY])
    if defect=='null':raw=None
    elif defect=='unknown':raw['schema_version']=999
    elif defect=='missing_field':del raw['reads'][0]['raw_sequence']
    elif defect=='coverage':raw['current_run']['columns'][0]['total_coverage']=99
    elif defect=='raw_index':raw['current_run']['columns'][0]['observations'][0]['raw_index']=1
    elif defect=='base':raw['current_run']['columns'][0]['base']='C'
    elif defect=='parameters':raw['mapping_parameters']['min_aligned_bases']=7
    elif defect=='source_quality':raw['reads'][0]['phred']=[30]*len(REF)
    else:raw['current_run']['decisions']=[{'reason':'invented'}]
    window._record.annotations[WORKSPACE_KEY]=raw
    path=tmp_path/'bad-workspace.sgene';export_sgene(window._record,str(path),project=window._project_state)
    assert window._close_document();assert window._open_file(str(path))
    saved=deepcopy(window._record.annotations);before=path.read_bytes()
    h=window._on_sanger_consensus();assert h._invalid and not h.run_button.isEnabled() and not h.save_button.isEnabled()
    h.reload();assert h._invalid and window._record.annotations==saved and path.read_bytes()==before
    assert '保留原始归档' in h.status.text()


@pytest.mark.parametrize('defect',['null','unknown','sequence','coverage','source','missing_field'])
def test_invalid_product_history_rejected_without_losing_dna(window,tmp_path,monkeypatch,defect):
    d=setup(window,tmp_path);text_reads(d,[REF]);run=calculate(d)
    assert window._save_consensus_product(d.workspace,d._context,str(tmp_path/'product.sgene'));d.close()
    raw=deepcopy(window._record.annotations[PRODUCT_KEY])
    if defect=='null':raw=None
    elif defect=='unknown':raw['schema_version']=999
    elif defect=='sequence':raw['product']['sequence']='C'+REF[1:]
    elif defect=='coverage':raw['columns'][0]['qualified_coverage']=99
    elif defect=='source':raw['mapping_run']['reads'][0]['raw_sequence']='C'+REF[1:]
    else:del raw['evidence_sha256']
    window._record.annotations[PRODUCT_KEY]=raw
    path=tmp_path/'bad-product.sgene';export_sgene(window._record,str(path),project=window._project_state)
    assert window._close_document();assert window._open_file(str(path))
    messages=[];monkeypatch.setattr(QMessageBox,'warning',lambda *a,**k:messages.append(a[2]))
    assert window._on_sanger_consensus(history=True) is None
    assert messages and '原始归档保留' in messages[-1]
    assert str(window._record.seq)==REF and window._record.annotations[PRODUCT_KEY]==raw


@pytest.mark.parametrize('operation',['insert','delete','reverse','rotate'])
def test_source_edit_stale_and_undo_restores_exact_run(window,tmp_path,operation):
    d=setup(window,tmp_path,topology='circular' if operation=='rotate' else 'linear')
    text_reads(d,[REF]);run=calculate(d)
    operations={'insert':EditOperation.insert(0,'ACG'),'delete':EditOperation.delete(0,2),
                'reverse':EditOperation.reverse_complement(),'rotate':EditOperation.rotate(7)}
    assert window._transform_current_molecule(operations[operation]);d.check_context();assert d._invalid
    d.reload();assert d.result==run and not d.save_button.isEnabled() and d._failed
    window._on_undo();d.reload();assert d.result==run and d.save_button.isEnabled()
    window._on_redo();d.reload();assert d.result==run and not d.save_button.isEnabled()


def test_circular_origin_projection_and_original_read_navigation(window,tmp_path):
    d=setup(window,tmp_path,topology='circular');query=REF[-7:]+REF[:9]
    text_reads(d,[query]);run=calculate(d);assert run.can_save
    candidate=run.mapping_run.placements[0].candidates[0]
    assert candidate.reference_start_lifted0+candidate.reference_span>len(REF)
    d.select_evidence(5,len(REF)-1);assert '原始位置 7' in d.evidence_label.text()
    d.select_evidence(5,0);assert '原始位置 8' in d.evidence_label.text()
    assert run.product.topology=='linear'


def test_two_window_normal_exit_restart_preserves_archive_and_no_task(window,tmp_path):
    w=window;d=setup(w,tmp_path);text_reads(d,[REF]);run=calculate(d)
    assert w._save_to_path(str(tmp_path/'reference.sgene'));d.close()
    source=w._active_session;peer=w._window_group.move_current(w)
    open_reference(w,tmp_path,'second');peer._consensus_action.trigger();pd=peer._consensus_dialog
    assert pd.result==run
    # Saved normal-exit checkpoint, with no worker/undo commands serialized.
    assert w._window_group.checkpoint(w,for_exit=True)
    root=w._recovery_root
    for owner in list(w._window_group.windows):owner._recovery_timer.stop();owner._consensus_dialog.close() if owner._consensus_dialog else None
    restarted=MainWindow(recovery_root=root)
    assert restarted._restore_session()
    owners=list(restarted._window_group.windows);assert len(owners)==2
    session=next(s for owner in owners for s in owner._sessions if s.path==str(tmp_path/'reference.sgene'))
    assert workspace_from_record(session.record).current_run==run and not session.undo_stack.can_undo
    session.owner._activate_document(session);dialog=session.owner._on_sanger_consensus()
    assert dialog.result==run and not dialog.running and dialog.save_button.isEnabled()
    for owner in owners:
        owner._recovery_timer.stop()
        if owner._consensus_dialog:owner._consensus_dialog.close()
        owner.hide();owner.close();owner.deleteLater()
    QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)
