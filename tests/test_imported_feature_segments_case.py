"""Feature segmentation accepts imported display case and rejects real changes."""
from copy import deepcopy
import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation,SeqFeature
from Bio.SeqRecord import SeqRecord
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtWidgets import QDialogButtonBox

from sproutgene.core.design_workspace import DesignWorkspace
from sproutgene.core.feature_segments import SegmentRow,edit_feature_segments
from sproutgene.core.project_model import SequenceProject
from sproutgene.core.sgene_format import export_sgene,import_sgene_document
from sproutgene.ui.feature_segments_dialog import FeatureSegmentsDialog
from sproutgene.ui.main_window import MainWindow


@pytest.mark.parametrize('strand',[1,-1])
@pytest.mark.parametrize('topology',['linear','circular'])
def test_mixed_case_segment_preview_commit_undo_redo_and_save(stable_qapplication,tmp_path,strand,topology):
    from sproutgene.core.feature_template_store import FeatureTemplateStore
    text='aTgAcCtTaGgTcGaAtTcGcTaAcCgGtA'
    record=SeqRecord(Seq(text),id='case-segment',name='case-segment',annotations={'molecule_type':'DNA','topology':topology},
        features=[SeqFeature(FeatureLocation(2,12,strand=strand),type='promoter',qualifiers={'label':['中文 promoter']})])
    project=SequenceProject.create('case-segment',text,topology,preserve_case=True)
    path=tmp_path/'source.sgene';export_sgene(record,path,project=project)
    owner=MainWindow(recovery_root=str(tmp_path/'recovery'),feature_template_store=FeatureTemplateStore(tmp_path/'templates.json'))
    owner._recovery_enabled=False
    dialog=None
    try:
        assert owner._open_file(str(path));before=deepcopy(owner._record.features)
        dialog=FeatureSegmentsDialog(owner._record,owner._project_state,owner._design_workspace,0,owner)
        assert dialog.staged_result is not None and '不能应用' not in dialog.preview.toPlainText()
        dialog.start.setValue(4);dialog.end.setValue(12);dialog.update_row()
        assert dialog.staged_result.changed
        assert dialog.buttons.button(QDialogButtonBox.StandardButton.Ok).isEnabled()
        expected=Seq(text[3:12]);expected=expected.reverse_complement() if strand==-1 else expected
        assert str(expected) in dialog.preview.toPlainText()
        assert owner._commit_feature_edit(dialog.staged_result,'mixed case segments')
        assert str(owner._record.seq)==owner._project_state.current.sequence==text
        assert owner._record.features[0].extract(owner._record.seq)==expected
        owner._on_undo();assert owner._record.features==before and not owner._is_modified()
        owner._on_redo();assert owner._is_modified()
        saved=tmp_path/'edited.sgene';assert owner._save_to_path(str(saved))
        reopened=import_sgene_document(saved)
        assert str(reopened[0].seq)==reopened[1].current.sequence==text
        assert reopened[0].features==owner._record.features
        assert owner._close_document(0) and owner._open_file(str(saved))
        assert owner._record.features==reopened[0].features and not owner._is_modified()
    finally:
        if dialog is not None:dialog.close();dialog.deleteLater()
        owner.close();owner.deleteLater();stable_qapplication.processEvents()
        QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)


def test_segment_guard_still_rejects_actual_base_mismatch():
    record=SeqRecord(Seq('aTgCcA'),features=[SeqFeature(FeatureLocation(0,3,strand=1),type='promoter')])
    project=SequenceProject.create('mismatch','ATGCCA',preserve_case=True)
    record.seq=Seq('aTgTcA')
    with pytest.raises(ValueError,match='序列与项目版本不一致'):
        edit_feature_segments(record,project,DesignWorkspace(),0,[SegmentRow(1,2)],1)
