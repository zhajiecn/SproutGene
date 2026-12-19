"""Dynamic fragment snapshots retain accessible labels without row removal."""
import sys

import pytest
from PySide6.QtCore import QCoreApplication, QEvent, Qt
from PySide6.QtGui import QAccessible
from PySide6.QtTest import QSignalSpy, QTest

from sproutgene.ui.assembly_result_dialog import AssemblyResultDialog
from sproutgene.ui.history_panel import HistoryLogModel


@pytest.fixture
def dialog(stable_qapplication):
    owners=[]
    def create(mode='gibson'):
        owner=AssemblyResultDialog(mode=mode);owners.append(owner);owner.show()
        stable_qapplication.processEvents()
        return owner
    yield create
    for owner in owners:owner.close();owner.deleteLater()
    stable_qapplication.processEvents()
    QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)


@pytest.mark.parametrize('mode',['gibson','ligation','golden_gate'])
def test_real_typing_and_accessible_queries_never_remove_fragment_rows(dialog,mode):
    owner=dialog(mode);combo=owner._fragment_combo;model=combo.model()
    assert isinstance(model,HistoryLogModel) and model is owner._fragment_model
    removed=QSignalSpy(model.rowsRemoved);inserted=QSignalSpy(model.rowsInserted)
    owner._seq_input.setFocus()
    for base in 'ACGTACGT':
        QTest.keyClicks(owner._seq_input,base)
        assert combo.count()==1
        assert combo.currentIndex()==0 and combo.currentData() is None
        assert combo.itemText(0)==f'F1 · 片段 1 · linear · {len(owner._seq_input.toPlainText())} bp'
        accessible=QAccessible.queryAccessibleInterface(combo)
        assert accessible is not None and accessible.object() is combo
        assert accessible.role()==QAccessible.Role.ComboBox
        assert combo.accessibleName()=='待组装片段'
        # Windows exposes the field label as Name and the selection as Value.
        if sys.platform == "win32":
            assert accessible.text(QAccessible.Text.Name)==combo.accessibleName()
            assert accessible.text(QAccessible.Text.Value)==combo.currentText()
        else:
            assert accessible.text(QAccessible.Text.Name)==combo.currentText()
        assert model.flags(model.index(0)) & Qt.ItemFlag.ItemIsEnabled
    assert removed.count()==inserted.count()==0


def test_fragment_selection_survives_text_edits_and_all_labels_stay_current(dialog):
    owner=dialog();owner._seq_input.setPlainText('ACGT\n\nTTAA')
    owner._fragment_combo.setCurrentIndex(1)
    owner._seq_input.setPlainText('ACGT\n\nTTAACC')
    assert owner._fragment_combo.currentIndex()==1
    assert [owner._fragment_combo.itemText(i) for i in range(2)]==[
        'F1 · 片段 1 · linear · 4 bp','F2 · 片段 2 · linear · 6 bp']
    assert [f.sequence for f in owner._request()[0]]==['ACGT','TTAACC']
    owner._seq_input.setPlainText('ACGT')
    assert owner._fragment_combo.currentIndex()==0


def test_invalid_and_empty_inputs_publish_empty_snapshot_without_partial_rows(dialog):
    owner=dialog();model=owner._fragment_model;removed=QSignalSpy(model.rowsRemoved)
    for text in ('ACGT\n\nTTAA','ACGX','', 'ACGT\n\n中文','ACGT'):
        owner._seq_input.setPlainText(text)
        expected=2 if text=='ACGT\n\nTTAA' else 1 if text=='ACGT' else 0
        assert owner._fragment_combo.count()==expected
        assert owner._ends_button.isEnabled()==bool(expected)
        assert owner._fragment_combo.currentIndex()==(0 if expected else -1)
    assert removed.count()==0


def test_identical_fragment_snapshot_does_not_reset_or_change_selection(dialog):
    owner=dialog();owner._seq_input.setPlainText('ACGT\n\nTTAA')
    owner._fragment_combo.setCurrentIndex(1)
    resets=QSignalSpy(owner._fragment_model.modelReset)
    owner._input_changed()
    assert resets.count()==0 and owner._fragment_combo.currentIndex()==1
