"""Schema 2 pages, explicit decisions, independent archives and windows."""
from pathlib import Path
from PySide6.QtTest import QTest
from tests.test_g5_consensus_ui import window,setup,text_reads,calculate,wait,open_reference
from sproutgene.core.sanger_consensus_workspace import workspace_from_record
from scripts.g5_consensus_capacity_baseline import load_cases


def test_41_groups_paging_selection_save_reopen_and_window_isolation(window,tmp_path):
 case=next(c for c in load_cases() if c['id']=='repeat_41_complete_explicit')
 d=setup(window,tmp_path,seq=case['reference']);d.minimum.setValue(case['parameters']['min_aligned_bases']);d.near.setValue(0);d.apply_parameters();text_reads(d,[case['query']]);run=calculate(d)
 assert run.mapping_run.schema_version==2 and len(run.mapping_run.placements[0].candidates)==41
 assert d.candidate_group.count()==42 and d.candidate_page.maximum()==2
 assert d.choice.count()==33 and not d.save_button.isEnabled()
 d.candidate_page.setValue(2);assert d.choice.count()==10
 cid=d.choice.itemData(0);assert cid==run.mapping_run.placements[0].candidates[32].candidate_id
 d.reason.setText('第2页明确路径；不把位置组当唯一定位');assert d.apply_review();wait(d)
 assert d.result.can_save and d.result.decisions[-1].value==cid
 source=window._active_session;source_path=tmp_path/'source.sgene';assert window._save_to_path(str(source_path))
 product_path=tmp_path/'product.sgene';assert window._save_consensus_product(d.workspace,d._context,str(product_path));product=window._active_session;d.close()
 assert window._close_document(window._sessions.index(product));assert window._close_document(window._sessions.index(source));assert window._open_file(str(source_path))
 reopened=window._on_sanger_consensus();assert reopened.result.decisions[-1].value==cid;assert len(reopened.result.mapping_run.placements[0].candidates)==41
 reopened.candidate_group.setCurrentIndex(1);assert reopened.choice.count()==2 and reopened.candidate_page.maximum()==1
 reopened.close();snap=workspace_from_record(window._record).to_dict();original_path=window._active_session.path
 open_reference(window,tmp_path,name='another',seq='ACGTACGT')
 moved=window._on_move_document_window();assert moved is not None
 assert window._active_session.path==original_path and workspace_from_record(window._record).to_dict()==snap
 assert moved._save_to_path(str(tmp_path/'other.sgene'))
 assert workspace_from_record(window._record).to_dict()==snap
