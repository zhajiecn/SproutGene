"""Mac multiview regression cases using only generated records."""

import hashlib
import json

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from PySide6.QtCore import QPoint, Qt
from PySide6.QtGui import QKeySequence
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QInputDialog, QMessageBox

from sproutgene.core.molecule_type import Preview, candidates
from sproutgene.ui.main_window import MainWindow


@pytest.fixture
def win(tmp_path, monkeypatch, stable_qapplication):
    monkeypatch.setattr(QMessageBox, "warning", lambda _, title, msg, *a: print(title, msg))
    monkeypatch.setattr(QInputDialog, "getItem", lambda *a, **kw: (a[3][0], True))
    w = MainWindow(recovery_root=str(tmp_path / "restore"))
    w.show()
    stable_qapplication.processEvents()
    yield w
    monkeypatch.setattr(MainWindow, "_confirm_discard_changes", lambda s: True)
    for owner in list(w._window_group.windows):
        owner._recovery_enabled = False
        owner.close()
        owner.deleteLater()
    stable_qapplication.processEvents()

from sproutgene.core.selection_copy import translate_cds

def dna(win,tmp_path):
    rec=SeqRecord(Seq("ACGT"*30),id="fixture",annotations={"molecule_type":"DNA","topology":"circular"})
    rec.features=[SeqFeature(loc,type="CDS",qualifiers={"label":["mark"]}) for loc in (
        FeatureLocation(1,31,1),FeatureLocation(4,34,-1),
        CompoundLocation([FeatureLocation(2,7,1),FeatureLocation(15,25,1)]),
        CompoundLocation([FeatureLocation(115,120,1),FeatureLocation(0,7,1)]))]
    path=tmp_path/"fixture.gb"
    SeqIO.write(rec,path,"genbank")
    assert win._open_file(str(path))
    return win._active_session

def test_link(win,tmp_path):
    d=dna(win,tmp_path)
    assert win._change_feature_color(d.record.features[0],"#3355cc")
    win._seq_view.set_selection(3,9)
    c=win._cds_browser
    for i in [0,1,0]:
        f=d.record.features[i]
        c.open(f)
        assert d.dirty
        assert str(win._browser.doc.record.seq)==translate_cds(str(d.record.seq),f).amino_acids
        assert win._active_session.cds_source.index==i
        assert c.back.isEnabled()
        c.back.click()
        assert win._active_session is d and win._seq_view._selection==(3,9)
    assert len(win._sessions)==3
    win._on_undo()
    assert not d.dirty
    win._activate_document(win._sessions[1])
    assert not c.back.isEnabled()
    c.refresh()
    assert c.back.isEnabled()
    c.go_back()
    win._close_document()
    win._activate_document(win._sessions[-1])
    assert not c.back.isEnabled() and "关闭" in c.status.text()

def test_cds_choices(win,tmp_path,monkeypatch):
    d=dna(win,tmp_path)
    win._seq_view.set_selection(4,6)
    monkeypatch.setattr(QInputDialog,"getItem",lambda *a:("",False))
    win._cds_browser.open()
    assert win._active_session is d
    d.record.features[0].qualifiers["exception"]=["unsupported"]
    win._cds_browser.open(d.record.features[0])
    assert win._active_session is d
    win._seq_view.set_selection(80,90)
    win._cds_browser.open()
    assert win._active_session is d
