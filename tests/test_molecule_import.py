"""Mac multiview regression cases using only generated records."""
import json
import hashlib
import pytest
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from PySide6.QtWidgets import QMessageBox, QInputDialog
from sproutgene.ui.main_window import MainWindow


@pytest.fixture
def win(tmp_path, monkeypatch, stable_qapplication):
    monkeypatch.setattr(QMessageBox, 'warning', lambda _, title, msg, *a: print(title, msg))
    monkeypatch.setattr(QInputDialog, 'getItem', lambda *a, **kw: (a[3][0], True))
    w = MainWindow(recovery_root=str(tmp_path/'restore'))
    w.show()
    stable_qapplication.processEvents()
    yield w
    monkeypatch.setattr(MainWindow, '_confirm_discard_changes', lambda s: True)
    for owner in list(w._window_group.windows):
        owner._recovery_enabled = False
        owner.close()
        owner.deleteLater()
    stable_qapplication.processEvents()


@pytest.mark.parametrize('kind,seq,fmt', [
    ('DNA','acgtACGT','fasta'), ('RNA','AUGCUU','fasta'), ('protein','MELKQ','fasta'),
    ('protein','ACGT','genbank'), ('RNA','ACGC','genbank'), ('RNA','AUGCUU','genbank'),
    ('protein','MELKQ','genbank')])
def test_document_type(win,tmp_path,kind,seq,fmt):
    path = tmp_path/('sample.fa' if fmt=='fasta' else 'sample.gb')
    SeqIO.write(SeqRecord(Seq(seq),id='sample',annotations={'molecule_type':kind}),path,fmt)
    assert win._open_file(str(path))
    if kind == 'DNA':
        assert win._project_state.current.sequence == seq
    else:
        assert win._project_state is None
        doc = win._active_session.preview
        assert doc.kind == kind.upper() and str(doc.record.seq) == seq


def test_existing_projects(win,tmp_path):
    old = tmp_path/'legacy.sgene'
    old.write_text(json.dumps(dict(format='sgene',version='1.0',features=[],
        sequence=dict(name='legacy',id='old',description='old',length=4,bases='ATGC',
                      circular=True,molecule_type='DNA'))))
    assert win._open_file(str(old))
    assert win._on_new_fish_workspace()
    assert win._open_file('test_plasmid.gb')
    assert win._replace_sequence_range(0,3,'CCC' if str(win._record.seq[:3])!='CCC' else 'AAA')
    win._seq_view.set_selection(10,20)
    win._capture_document()
    dna=win._active_session
    print('baseline', [win._document_tabs.tabText(i) for i in range(3)],
          dna.selection,dna.view_state['scroll'],dna.undo_stack.can_undo,
          [i.brush().color().name() for i in win._plasmid_view._arc_items][:4],
          hashlib.sha256(old.read_bytes()).hexdigest())
    assert dna.dirty and win._checkpoint_session()
    win._activate_document(win._sessions[1])
    assert win._fish_workspace_mode
    win._activate_document(dna)
    assert dna.selection==(10,20)
    win._on_undo()
    assert not dna.dirty
