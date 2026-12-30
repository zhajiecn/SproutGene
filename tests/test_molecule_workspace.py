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

@pytest.mark.parametrize("i",range(4))
@pytest.mark.parametrize("offset",[0,1,2])
def test_mapping(win,tmp_path,i,offset):
    from sproutgene.core.cds_coordinates import to_dna,to_protein
    d=dna(win,tmp_path)
    f=d.record.features[i]
    positions=list(f.location)[offset:]
    size=len(positions)//3
    for r in [(0,1),(size-1,size),(0,size)]:
        parts=to_dna(f,offset,size,[r])
        assert sorted(j for a,b in parts for j in range(a,b))==sorted(positions[3*r[0]:3*r[1]])
        assert to_protein(f,offset,size,parts)==((r,),"")
    pos=positions[0]
    assert "部分密码子" in to_protein(f,offset,size,[(pos,pos+1)])[1]

def test_cross_window_ranges(win,tmp_path):
    d=dna(win,tmp_path)
    win._cds_browser.open(d.record.features[2])
    peer=win._on_move_document_window()
    peer._browser.select(((1,3),))
    peer._cds_browser.to_source()
    expected=((5,7),(15,19))
    assert win._seq_view._linked_ranges==win._plasmid_view._linked_ranges==win._sequence_overview._ranges==expected
    assert not win._seq_view._selection
    win._seq_view.set_selection(1,4)
    assert not win._plasmid_view._linked_ranges
    win._cds_browser.from_selection()
    assert win._browser.ranges==((0,1),)
    win._cds_browser.go_back()
    win._change_feature_color(d.record.features[2],"#3355cc")
    assert not peer._cds_browser.locate.isEnabled()

from sproutgene.core.molecule_edits import independent,edit
from sproutgene.core.document_session import DocumentSession

@pytest.mark.parametrize("kind,text,extra",[("RNA","aUgc","UU"),("PROTEIN","MELk*","XU")])
def test_edit(win,kind,text,extra,monkeypatch):
    monkeypatch.setattr(QInputDialog,"getText",lambda *a,**kw:("demo",True))
    monkeypatch.setattr(QInputDialog,"getMultiLineText",lambda *a:(text,True))
    ed=win._molecule_editor
    ed.new(kind)
    s=win._active_session
    assert s.editable_molecule and s.dirty and ed.edit_button.isVisible()
    b=win._browser
    b.select(((1,3),))
    ed.run("剪切")
    assert QApplication.clipboard().text()==text[1:3] and b.letters.text==text[:1]+text[3:]
    ed.undo.click()
    assert b.letters.text==text and b.ranges==((1,3),)
    ed.redo.click()
    assert b.letters.text==text[:1]+text[3:]
    win._on_undo()
    QApplication.clipboard().setText(extra)
    ed.run("粘贴")
    assert b.letters.text==text[:1]+extra+text[3:]
    prev=s.preview
    QApplication.clipboard().setText("a-g")
    ed.run("粘贴")
    assert s.preview is prev
    monkeypatch.setattr(QMessageBox,"question",lambda *a:QMessageBox.StandardButton.Cancel)
    assert not win._close_document()

def test_copy_edit(win,tmp_path,monkeypatch):
    d=dna(win,tmp_path)
    win._cds_browser.open(d.record.features[0])
    orig=win._active_session
    old=str(orig.preview.record.seq)
    monkeypatch.setattr(QInputDialog,"getText",lambda *a,**kw:("copy",True))
    ed=win._molecule_editor
    ed.clone.click()
    win._browser.select(((2,5),))
    ed.run("删除")
    assert win._browser.letters.text==old[:2]+old[5:]
    assert str(orig.preview.record.seq)==old and not d.dirty
    peer=win._on_move_document_window()
    peer._on_undo()
    assert peer._browser.letters.text==old

def test_shift():
    doc=independent("RNA","demo","ACGU"*50)
    doc.record.features=[SeqFeature(FeatureLocation(10,68),type="region")]
    shifted=edit(doc,0,0,"au")
    assert int(shifted.record.features[0].location.start)==12
    changed=edit(shifted,11,80,"")
    assert changed.record.features[0].location is None
    assert "sg_review" in changed.record.features[0].qualifiers
    assert len(edit(doc,200,200,"A").record)==201
    for arg in ["TT","A-"," * "]:
        with pytest.raises(ValueError):
            edit(doc,10,15,arg)
