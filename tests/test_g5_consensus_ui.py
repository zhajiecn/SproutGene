"""G5 fourth-batch source Qt workflow, real workers/files and document isolation."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import json
import threading
import time

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation
from PySide6.QtCore import QCoreApplication,QEvent,Qt,QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QFileDialog,QMessageBox

from sproutgene.core.project_model import SequenceProject,EditOperation
from sproutgene.core.sgene_format import export_sgene,import_sgene_document
from sproutgene.core.sanger_read_import import ImportInput,import_reads
from sproutgene.core.sanger_consensus import ConsensusRun
from sproutgene.core.sanger_consensus_models import TrimSelection,MappingParameters,ConsensusValidationError
from sproutgene.core.sanger_consensus_workspace import ConsensusWorkspace,workspace_from_record,WORKSPACE_KEY
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.sanger_consensus_dialog import ConsensusWorker

REF='ACGTTGCATAGCTACCGATGCAGTACGT'
FIX=Path(__file__).parent/'fixtures/g5_consensus'


def wait(d,timeout=7000):
    end=time.monotonic()+timeout/1000
    while d.running and time.monotonic()<end:QTest.qWait(10)
    assert not d.running,d.status.text()


@pytest.fixture
def window(tmp_path,monkeypatch):
    monkeypatch.setattr(QMessageBox,'warning',lambda *a,**k:QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**k:QMessageBox.StandardButton.Discard)
    w=MainWindow(recovery_root=str(tmp_path/'recovery'))
    yield w
    for owner in list(w._window_group.windows):
        if owner._consensus_dialog and owner._consensus_dialog.running:owner._consensus_dialog.cancel();wait(owner._consensus_dialog)
        owner.hide();owner.close();owner.deleteLater()
    QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)


def open_reference(w,tmp,name='reference',seq=REF,topology='linear'):
    record=SeqRecord(Seq(seq),id=name,name=name)
    record.annotations={'molecule_type':'DNA','topology':topology}
    record.features=[SeqFeature(FeatureLocation(2,min(12,len(seq)),strand=-1),type='CDS',qualifiers={'label':['中文来源'],'translation':['OLD']})]
    project=SequenceProject.create(name,seq,topology)
    path=tmp/f'{name}.sgene'; export_sgene(record,str(path),project=project)
    assert w._open_file(str(path)); return path


def setup(w,tmp,*,seq=REF,topology='linear'):
    open_reference(w,tmp,seq=seq,topology=topology)
    w._consensus_action.trigger(); d=w._consensus_dialog
    assert d is not None
    d.minimum.setValue(6);d.near.setValue(0)
    QTest.mouseClick(d.parameters_button,Qt.MouseButton.LeftButton)
    return d


def text_reads(d,sequences):
    d.text_input.setPlainText('\n'.join(f'>read{i}\n{seq}' for i,seq in enumerate(sequences)))
    QTest.mouseClick(d.text_button,Qt.MouseButton.LeftButton);wait(d)
    assert len(d.workspace.reads)==len(sequences),d.status.text()


def calculate(d):
    QTest.mouseClick(d.run_button,Qt.MouseButton.LeftButton);wait(d)
    assert d.result is not None,d.status.text()
    return d.result


def test_real_menu_no_dna_and_parameter_commands_dirty_undo_redo(window,tmp_path):
    w=window
    assert w._on_sanger_consensus() is None
    path=open_reference(w,tmp_path);before=path.read_bytes(); assert not w._is_modified()
    w._consensus_action.trigger();d=w._consensus_dialog; assert d
    d.minimum.setValue(6);d.near.setValue(0);d.apply_parameters()
    assert w._is_modified() and workspace_from_record(w._record).mapping_parameters.min_aligned_bases==6
    assert len(w._undo_stack._undo_stack)==1
    w._on_undo();assert not w._is_modified() and WORKSPACE_KEY not in w._record.annotations and d._invalid
    w._on_redo();assert w._is_modified();d.reload()
    assert d.minimum.value()==6 and not d._invalid
    assert w._save_to_path(str(path));assert not w._is_modified() and path.read_bytes()!=before


def test_fasta_import_dedup_missing_quality_and_failed_batch_atomic(window,tmp_path):
    d=setup(window,tmp_path);text_reads(d,[REF,str(Seq(REF).reverse_complement())])
    assert d.workspace.reads[0].phred is None and d.read_table.item(0,1).text()=='质量未知'
    before=window._record.annotations[WORKSPACE_KEY];size=len(window._undo_stack._undo_stack)
    d.text_input.setPlainText(f'>read0\n{REF}\n>read1\n{str(Seq(REF).reverse_complement())}')
    d.import_text();wait(d)
    assert len(d.workspace.reads)==2 and len(window._undo_stack._undo_stack)==size
    d.text_input.setPlainText('ACGU');d.import_text();wait(d)
    assert d._failed and not d.save_button.isEnabled() and window._record.annotations[WORKSPACE_KEY]==before
    assert '结果不完整' in d.status.text()


def test_actual_file_dialog_multi_ab1_quality_trim_and_original_trace(window,tmp_path,monkeypatch):
    d=setup(window,tmp_path,seq='ATGCCAGTTCGA')
    paths=[str(FIX/f'{name}_synthetic.ab1') for name in ('forward','reverse')]
    monkeypatch.setattr(QFileDialog,'getOpenFileNames',lambda *a,**k:(paths,''))
    d.browse_files();wait(d);assert len(d.workspace.reads)==2 and all(r.phred is not None for r in d.workspace.reads)
    d.read_table.selectRow(1);raw=d.workspace.reads[1]
    d.trim_start.setValue(2);d.trim_end.setValue(7);d.apply_trim()
    assert d.workspace.reads[1].raw_sequence==raw.raw_sequence and d.workspace.reads[1].trim==TrimSelection(1,7,revision=2,user_modified=True)
    d.qcut.setValue(37);d.mixed.setValue(.45);d.apply_parameters()
    result=calculate(d);assert result.complete
    r=result.mapping_run.reads[1]
    coordinate=next(c.reference0 for c in result.columns if any(o.read_id==r.read_id and o.raw_index==6 for o in c.observations))
    d.select_evidence(6,coordinate)
    assert d.trace.isEnabled() and d.trace.selected_base==6 and '原始位置 7' in d.evidence_label.text()
    assert d.trace._quality_threshold==37 and d.trace._mixed_ratio==.45
    d.trace.base_selected.emit(5)
    assert d.trace.selected_base==5 and '原始位置 6' in d.evidence_label.text()
    assert window._seq_view._selection is not None if hasattr(window._seq_view,'_selection') else True


def test_no_quality_coverage_click_and_full_sequence(window,tmp_path):
    d=setup(window,tmp_path);text_reads(d,[REF[4:24]])
    result=calculate(d)
    assert result.product.sequence=='NNNN'+REF[4:24]+'NNNN'
    assert d.save_button.isEnabled() and '完整产物' in d.full_sequence.toPlainText()
    d.select_evidence(5,4)
    assert '质量未知' in d.evidence_label.text() and '禁用联动' in d.evidence_label.text() and not d.trace.isEnabled()
    d.select_evidence(5,0);assert '没有实际碱基' in d.evidence_label.text()
    assert d.track.item(1,0).text()=='N' and d.track.item(2,0).text()=='0'


def test_unknown_quality_conflict_manual_reason_and_undo(window,tmp_path):
    d=setup(window,tmp_path);variant=REF[:12]+'G'+REF[13:]
    text_reads(d,[REF,str(Seq(variant).reverse_complement())]);run=calculate(d)
    assert run.columns[12].base=='K' and run.columns[12].state=='unresolved_quality_conflict'
    d.review_kind.setCurrentIndex(1);d.review_table.selectRow(12);d.review_selected(12)
    d.choice.setCurrentIndex(d.choice.findData('G'))
    assert not d.apply_review() and not d.running
    assert '理由' in d.status.text() or '字符串' in d.status.text()
    d.reason.setText('核对样本与原始序列，人工选择 G');assert d.apply_review();wait(d)
    assert d.result.columns[12].state=='manual_reviewed' and d.result.columns[12].base=='G'
    assert d.result.decisions[-1].reason and len(d.workspace.history)==1
    window._on_undo();d.reload();assert d.result.columns[12].base=='K'
    window._on_redo();d.reload();assert d.result.columns[12].base=='G'


def test_single_insertion_review_no_product_before_manual_choice(window,tmp_path):
    d=setup(window,tmp_path);seq=REF[:12]+'AT'+REF[12:];text_reads(d,[seq]);run=calculate(d)
    assert run.events and not d.save_button.isEnabled()
    d.review_kind.setCurrentIndex(2);d.review_selected(0);d.choice.setCurrentIndex(d.choice.findData('accept'))
    d.reason.setText('已核对本合成事件，测试人工接受路径');d.apply_review();wait(d)
    assert d.save_button.isEnabled() and d.result.product.sequence==seq and d.result.events[0].state=='manual_accept'
    assert not d.result.full_bidirectional_support


def test_ambiguous_read_selection_exclusion_and_stale_parameter_choices(window,tmp_path):
    d=setup(window,tmp_path,seq=REF+REF);text_reads(d,[REF]);run=calculate(d)
    assert run.mapping_run.placements[0].status=='ambiguous' and not run.can_save
    d.review_kind.setCurrentIndex(0);d.review_selected(0);d.reason.setText('明确选择首个完整候选')
    assert d.apply_review();wait(d);assert d.result.can_save
    assert any(c.state=='manual_reviewed' for c in d.result.columns)
    old=d.result;d.qcut.setValue(21);d.apply_parameters()
    assert d.result is None and d.workspace.history[-1]==old and not d.save_button.isEnabled()
    calculate(d);assert not d.result.can_save and not d.result.decisions


def test_source_and_product_actual_save_reopen_history_independence(window,tmp_path,monkeypatch):
    w=window;d=setup(w,tmp_path);text_reads(d,[REF]);run=calculate(d)
    source=w._active_session; assert source.dirty
    assert w._save_to_path(str(tmp_path/'reference.sgene'));assert not source.dirty
    assert w._save_consensus_product(d.workspace,d._context,str(tmp_path/'product.sgene'))
    product=w._active_session; assert product is not source and not product.dirty
    assert product.project.project_id==run.product.project_id and product.path!=source.path
    assert str(source.record.seq)==REF and workspace_from_record(source.record).current_run==run
    history=w._on_sanger_consensus(history=True);assert history.readonly and not history.save_button.isEnabled()
    assert '当前初始版本' in history.status.text() and history.result==run
    history.close();assert w._open_file(str(tmp_path/'reference.sgene'))
    w._activate_document(source);w._consensus_action.trigger();reloaded=w._consensus_dialog
    assert reloaded.result==run and reloaded.save_button.isEnabled()
    # A new window actually parses disk; no direct object reuse or source files.
    assert w._close_document(w._sessions.index(product))
    other=w._window_group.new_window(w);assert other._open_file(str(tmp_path/'product.sgene'))
    h=other._on_sanger_consensus(history=True);assert h.result==run
    assert not other._design_workspace.primers and not other._design_workspace.fish_targets


@pytest.mark.parametrize('cause',['cancel','path_conflict','write','replace','attach'])
def test_save_failure_and_cancel_no_orphan_and_no_reference_mutation(window,tmp_path,monkeypatch,cause):
    w=window;d=setup(w,tmp_path);text_reads(d,[REF]);calculate(d)
    before=deepcopy(w._record);sessions=list(w._sessions);original=w._active_session;stack=list(w._undo_stack._undo_stack)
    dest=tmp_path/'existing.sgene';dest.write_bytes(b'previous-file')
    if cause=='cancel':
        monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a,**k:('',''))
        assert not d.save_product()
    elif cause=='path_conflict':
        with pytest.raises(ValueError):w._save_consensus_product(d.workspace,d._context,original.path)
    else:
        if cause=='write':
            import sproutgene
            monkeypatch.setattr(sproutgene,'save',lambda *a,**k:(_ for _ in ()).throw(OSError('save failure')))
        elif cause=='attach':monkeypatch.setattr(w,'_add_document',lambda *a:(_ for _ in ()).throw(RuntimeError('attach failure')))
        else:
            import sproutgene.ui.main_window as main
            real=main.os.replace
            def fail(src,target):
                if Path(target)==dest:raise OSError('destination replace failure')
                return real(src,target)
            monkeypatch.setattr(main.os,'replace',fail)
        with pytest.raises((ValueError,OSError,RuntimeError)):w._save_consensus_product(d.workspace,d._context,str(dest))
    assert dest.read_bytes()==b'previous-file' and w._active_session is original and w._sessions==sessions
    assert w._record.annotations==before.annotations and str(w._record.seq)==str(before.seq) and w._undo_stack._undo_stack==stack
    assert not list(tmp_path.glob('.consensus-*'))


def slow(monkeypatch):
    entered,release=threading.Event(),threading.Event();original=ConsensusWorker.run
    def blocked(self):entered.set();release.wait(5);original(self)
    monkeypatch.setattr(ConsensusWorker,'run',blocked);return entered,release


@pytest.mark.parametrize('change',['switch','undo','annotate','close','cancel','window_close','merge','move'])
def test_owned_workers_cancel_invalidated_or_closing_requests(window,tmp_path,monkeypatch,change):
    w=window;d=setup(w,tmp_path);text_reads(d,[REF]);source=w._active_session
    peer=None
    if change in ('merge','move'):peer=w._window_group.new_window(w);open_reference(peer,tmp_path,'peer')
    entered,release=slow(monkeypatch); assert d.start() and entered.wait(2)
    assert d.running and not d.save_button.isEnabled()
    try:
        if change=='switch':open_reference(w,tmp_path,'second');assert d._invalid
        elif change=='undo':w._on_undo();assert d._invalid
        elif change=='annotate':w._record.features[0].qualifiers['note']=['changed'];d.check_context();assert d._invalid
        elif change=='close':d.close();assert d._closing and d.running
        elif change=='cancel':d.cancel()
        elif change=='window_close':assert not w._window_group.close_window(w,prompt=False) and d._worker.token.is_cancelled
        elif change=='merge':
            with pytest.raises(ValueError,match='共识'):w._window_group.merge_into(w)
        elif change=='move':
            with pytest.raises(ValueError,match='共识'):w._window_group.move_current(w)
    finally:release.set();wait(d)
    if change not in ('merge','move'):assert workspace_from_record(source.record).current_run is None
    if not d._closing:assert not d.save_button.isEnabled() or change in ('merge','move')
    assert not d.running


def test_late_cancel_before_finished_delivery_does_not_commit(window,tmp_path):
    w=window;d=setup(w,tmp_path);text_reads(d,[REF]);revision=d.workspace.revision
    d.start();assert d._worker.wait(4000)  # hold GUI events until the worker finishes
    assert d.running and d._worker.output is not None
    d.cancel();wait(d)
    assert workspace_from_record(w._record).revision==revision and d.result is None


def test_two_windows_independent_workspace_and_commands_follow_moved_document(window,tmp_path):
    w=window;d=setup(w,tmp_path);text_reads(d,[REF]);source=w._active_session
    peer=w._window_group.new_window(w);open_reference(peer,tmp_path,'peer');peer_before=deepcopy(peer._record)
    d.qcut.setValue(25);d.apply_parameters();assert source.dirty and not peer._active_session.dirty
    assert peer._record.annotations==peer_before.annotations
    d.close();moved=w._window_group.move_current(w);assert source.owner is moved
    moved._on_undo();assert workspace_from_record(source.record).consensus_parameters.quality_cutoff==20
    moved._on_redo();assert workspace_from_record(source.record).consensus_parameters.quality_cutoff==25
    assert peer._record.annotations==peer_before.annotations


def test_recovery_pure_workspace_no_worker_or_executable_undo(window,tmp_path):
    w=window;d=setup(w,tmp_path);text_reads(d,[REF]);run=calculate(d)
    w._window_group.checkpoint(w)
    from sproutgene.core.session_recovery import restore
    sessions,active,errors=restore(w._recovery_root,load_document=w._load_document)
    assert not errors and workspace_from_record(sessions[0].record).current_run==run
    assert sessions[0].dirty and not sessions[0].undo_stack.can_undo


def test_workspace_unknown_or_corrupt_not_overwritten(window,tmp_path):
    w=window;open_reference(w,tmp_path)
    raw={'format':'future','schema_version':999,'revision':1}
    w._record.annotations[WORKSPACE_KEY]=raw;before=deepcopy(w._record.annotations)
    d=w._on_sanger_consensus();assert d._invalid and not d.run_button.isEnabled() and not d.save_button.isEnabled()
    assert w._record.annotations==before and '保留原始归档' in d.status.text()


def test_lossy_genbank_export_does_not_clean_consensus_workspace(window,tmp_path):
    w=window;d=setup(w,tmp_path);text_reads(d,[REF]);assert w._is_modified()
    assert not w._save_to_path(str(tmp_path/'lossy.gb')) and w._is_modified()


def test_workspace_typed_loader_and_duplicate_source_validation():
    batch=import_reads([ImportInput('text',text=REF)])
    ws=ConsensusWorkspace(reads=batch.reads)
    assert ConsensusWorkspace.from_dict(json.loads(json.dumps(ws.to_dict())))==ws
    with pytest.raises(ConsensusValidationError):replace(ws,reads=ws.reads*2)
    with pytest.raises(ConsensusValidationError):replace(ws,revision=True)


def test_large_reference_review_is_paged_without_truncating_evidence(window,tmp_path):
    d=setup(window,tmp_path,seq=REF+'A'*600);text_reads(d,[REF]);run=calculate(d)
    assert len(run.columns)==628
    d.review_kind.setCurrentIndex(1);assert d.review_table.rowCount()==500 and d.review_page.maximum()==2
    d.review_page.setValue(2);assert d.review_table.rowCount()==128
    assert d._review_rows[-1].reference0==627 and len(d.result.columns)==628


@pytest.mark.parametrize('draft',['parameter','trim','text'])
def test_unapplied_inputs_block_old_result_submission(window,tmp_path,draft):
    d=setup(window,tmp_path);text_reads(d,[REF]);run=calculate(d)
    revision=d.workspace.revision
    if draft=='parameter':d.qcut.setValue(23)
    elif draft=='trim':d.trim_start.setValue(2)
    else:d.text_input.setPlainText('ACGT')
    assert d.pending_input() and not d.save_button.isEnabled() and not d.run_button.isEnabled()
    assert not d.review_button.isEnabled() and not d.start() and not d.save_product()
    assert d.result==run and d.workspace.revision==revision
    if draft=='text':d.text_input.clear();assert d.save_button.isEnabled()
    elif draft=='parameter':d.apply_parameters();assert d.result is None and d.workspace.history[-1]==run
    else:d.apply_trim();assert d.result is None and d.workspace.history[-1]==run


def test_mapping_failure_preserves_old_evidence_and_blocks_save(window,tmp_path,monkeypatch):
    d=setup(window,tmp_path);text_reads(d,[REF]);run=calculate(d)
    before=deepcopy(window._record.annotations[WORKSPACE_KEY])
    import sproutgene.ui.sanger_consensus_dialog as module
    monkeypatch.setattr(module,'map_reads',lambda *a,**k:(_ for _ in ()).throw(TimeoutError('验收注入定位超时')))
    assert d.start();wait(d)
    assert d.result==run and window._record.annotations[WORKSPACE_KEY]==before
    assert '结果不完整' in d.status.text() and not d.save_button.isEnabled()
    d.reload();assert d.save_button.isEnabled()  # explicit re-read of the last successful archived request


def test_reopened_product_remains_editable_with_historical_evidence(window,tmp_path):
    w=window;d=setup(w,tmp_path);text_reads(d,[REF]);run=calculate(d)
    path=tmp_path/'editable-product.sgene'
    assert w._save_consensus_product(d.workspace,d._context,str(path))
    product=w._active_session;assert w._close_document(w._sessions.index(product))
    assert w._open_file(str(path))
    assert w._transform_current_molecule(EditOperation.insert(0,'ACG','重开产物后编辑'))
    assert str(w._record.seq)=='ACG'+REF and w._is_modified()
    history=w._on_sanger_consensus(history=True)
    assert history.result==run and '已失效' in history.status.text() and not history.save_button.isEnabled()
    history.close();edited=tmp_path/'edited-product.sgene';assert w._save_to_path(str(edited))
    assert w._close_document(w._sessions.index(w._active_session));assert w._open_file(str(edited))
    assert str(w._record.seq)=='ACG'+REF
    assert '已失效' in w._on_sanger_consensus(history=True).status.text()
