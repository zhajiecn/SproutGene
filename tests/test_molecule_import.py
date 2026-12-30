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


@pytest.mark.parametrize(
    "kind,seq,fmt",
    [
        ("DNA", "acgtACGT", "fasta"),
        ("RNA", "AUGCUU", "fasta"),
        ("protein", "MELKQ", "fasta"),
        ("protein", "ACGT", "genbank"),
        ("RNA", "ACGC", "genbank"),
        ("RNA", "AUGCUU", "genbank"),
        ("protein", "MELKQ", "genbank"),
    ],
)
def test_document_type(win, tmp_path, kind, seq, fmt):
    path = tmp_path / ("sample.fa" if fmt == "fasta" else "sample.gb")
    SeqIO.write(SeqRecord(Seq(seq), id="sample", annotations={"molecule_type": kind}), path, fmt)
    assert win._open_file(str(path))
    if kind == "DNA":
        assert win._project_state.current.sequence == seq
    else:
        assert win._project_state is None
        doc = win._active_session.preview
        assert doc.kind == kind.upper() and str(doc.record.seq) == seq


def test_existing_projects(win, tmp_path):
    old = tmp_path / "legacy.sgene"
    old.write_text(
        json.dumps(
            dict(
                format="sgene",
                version="1.0",
                features=[],
                sequence=dict(
                    name="legacy",
                    id="old",
                    description="old",
                    length=4,
                    bases="ATGC",
                    circular=True,
                    molecule_type="DNA",
                ),
            )
        )
    )
    assert win._open_file(str(old))
    assert win._on_new_fish_workspace()
    assert win._open_file("test_plasmid.gb")
    assert win._replace_sequence_range(0, 3, "CCC" if str(win._record.seq[:3]) != "CCC" else "AAA")
    win._seq_view.set_selection(10, 20)
    win._capture_document()
    dna = win._active_session
    print(
        "baseline",
        [win._document_tabs.tabText(i) for i in range(3)],
        dna.selection,
        dna.view_state["scroll"],
        dna.undo_stack.can_undo,
        [i.brush().color().name() for i in win._plasmid_view._arc_items][:4],
        hashlib.sha256(old.read_bytes()).hexdigest(),
    )
    assert dna.dirty and win._checkpoint_session()
    win._activate_document(win._sessions[1])
    assert win._fish_workspace_mode
    win._activate_document(dna)
    assert dna.selection == (10, 20)
    win._on_undo()
    assert not dna.dirty


def molecule(tmp_path, kind="RNA", n=100):
    seq = ("AUGC" if kind == "RNA" else "MELK") * (n // 4 + 1)
    rec = SeqRecord(Seq(seq[:n]), id=kind, annotations={"molecule_type": kind})
    if n >= 100:
        for name, loc in [
            ("Main", FeatureLocation(20, 80) if kind == "RNA" else FeatureLocation(9, 30)),
            ("Position", FeatureLocation(41, 42)),
            ("Parts", CompoundLocation([FeatureLocation(1, 4), FeatureLocation(8, 10)])),
        ]:
            rec.features.append(SeqFeature(loc, type="misc_feature", qualifiers={"label": [name]}))
    path = tmp_path / f"{kind}{n}.gb"
    SeqIO.write(rec, path, "genbank")
    return str(path)


@pytest.mark.parametrize("kind", ["RNA", "protein"])
def test_three_pages(win, tmp_path, kind, stable_qapplication, monkeypatch):
    def forbidden(*a, **kw):
        pytest.fail("DNA computation in preview")

    monkeypatch.setattr(win, "_find_common_enzymes", forbidden)
    assert win._open_file(molecule(tmp_path, kind))
    app = stable_qapplication
    app.processEvents()
    b = win._browser
    assert b.tabs.count() == 3 and b.isVisible()
    assert not win._save_action.isEnabled() and not win._on_save()
    assert not win._save_to_path(str(tmp_path / "forbidden.sgene"))
    assert not win._on_pcr() and not win._on_primer()
    assert win._on_save_all()
    b.tabs.setCurrentIndex(0)
    app.processEvents()
    idx = b.info.proxy.index(0, 0)
    QTest.mouseClick(
        b.info.table.viewport(),
        Qt.MouseButton.LeftButton,
        pos=b.info.table.visualRect(idx).center(),
    )
    assert b.ranges == (((20, 80),) if kind == "RNA" else ((9, 30),))
    assert ("60 nt" if kind == "RNA" else "21 aa") in b.summary.text()
    assert b.info.table.isColumnHidden(4) == (kind == "protein")
    win._on_copy()
    expected = ("AUGC" * 25)[20:80] if kind == "RNA" else ("MELK" * 25)[9:30]
    assert QApplication.clipboard().text() == expected
    b.info.map.click()
    app.processEvents()
    assert b.tabs.currentIndex() == 2
    point = next(rects[0].center() for f, rects, _, parts in b.map.hits if parts == ((41, 42),))
    QTest.mouseClick(b.map.viewport(), Qt.MouseButton.LeftButton, pos=point)
    assert b.ranges == b.letters.ranges == b.overview._ranges == b.map.ranges == ((41, 42),)
    win._on_copy()
    assert QApplication.clipboard().text() == b.letters.text[41]
    b.locate(b.doc.record.features[2], 1)
    assert b.ranges == ((1, 4), (8, 10))
    b.copy_button.click()
    assert QApplication.clipboard().text() == b.letters.text[1:4] + b.letters.text[8:10]
    assert "5 " + b.doc.unit in b.summary.text()
    for pos in (1, 100):
        b.pos.setValue(pos)
        b.jump()
        assert b.ranges == ((pos - 1, pos),)
    b.tabs.setCurrentIndex(2)
    b.zoom(1)
    assert b.map.zoom == 2
    b.labels.click()
    assert not b.map.labels
    win.resize(630, 470)
    app.processEvents()
    assert not b.grab().isNull()


def test_single_and_ambiguous(win, tmp_path, monkeypatch):
    assert win._open_file(molecule(tmp_path, "protein", 1))
    b = win._browser
    b.tabs.setCurrentIndex(2)
    QApplication.processEvents()
    assert not b.grab().isNull()
    win._on_select_all()
    assert b.ranges == ((0, 1),)
    old = win._active_session
    file = tmp_path / "amb.fa"
    file.write_text(">amb\nACGT\n")
    monkeypatch.setattr(QInputDialog, "getItem", lambda *a: ("", False))
    assert not win._open_file(str(file), interactive=True)
    assert win._active_session is old
    monkeypatch.setattr(QInputDialog, "getItem", lambda *a: ("蛋白质", True))
    assert win._open_file(str(file), interactive=True)
    assert b.doc.kind == "PROTEIN"
    options, msg = candidates(SeqRecord(Seq("AU"), annotations={"molecule_type": "DNA"}))
    assert "RNA" in options and "第 2 位" in msg
    for value in ("A-T", "", "AA."):
        with pytest.raises(ValueError):
            candidates(SeqRecord(Seq(value)))


def test_paste_stop(win, monkeypatch):
    monkeypatch.setattr(QInputDialog, "getMultiLineText", lambda *a: ("Mek*UO", True))
    monkeypatch.setattr(QInputDialog, "getItem", lambda *a: ("蛋白质", True))
    win._paste_preview()
    b = win._browser
    assert "5 aa" in b.title.text() and "位置 4" in b.title.text()
    win._on_select_all()
    win._on_copy()
    assert QApplication.clipboard().text() == "Mek*UO"
    assert not win._active_session.dirty and win._on_save_all()


def test_mixed_sessions(win, tmp_path, stable_qapplication):
    assert win._open_file("test_plasmid.gb")
    dna = win._active_session
    original = str(win._record.seq)
    assert win._replace_sequence_range(0, 3, "CCC" if original[:3] != "CCC" else "AAA")
    win._seq_view.set_selection(30, 42)
    assert win._on_new_fish_workspace()
    fish = win._active_session
    assert win._open_file(molecule(tmp_path, "RNA"))
    rna = win._active_session
    win._browser.locate(rna.preview.record.features[2], 2)
    assert win._open_file(molecule(tmp_path, "protein"))
    protein = win._active_session
    win._browser.jump()
    for i in range(20):
        win._activate_document(rna)
        assert win._browser.ranges == ((1, 4), (8, 10))
        assert win._browser.tabs.currentIndex() == 2
        assert not win._undo_action.isEnabled()
        win._activate_document(fish)
        assert win._fish_workspace_mode
        win._activate_document(protein)
        assert win._browser.ranges == ((0, 1),)
        win._activate_document(dna)
        stable_qapplication.processEvents()
        assert dna.dirty and win._undo_action.isEnabled()
        assert win._seq_view._selection == (30, 42)
    win._on_undo()
    assert not dna.dirty and str(dna.record.seq) == original
    win._activate_document(rna)
    peer = win._on_move_document_window()
    assert peer._browser.ranges == ((1, 4), (8, 10))
    assert win._on_merge_document_windows()
    win._activate_document(rna)
    assert win._browser.ranges == ((1, 4), (8, 10))


def test_recovery_typed_and_partial(win, tmp_path, monkeypatch):
    from pathlib import Path

    from sproutgene.core import session_recovery

    assert win._open_file("test_plasmid.gb")
    rna = molecule(tmp_path, "RNA")
    protein = molecule(tmp_path, "protein")
    for p in (rna, protein):
        assert win._open_file(p)
        win._browser.locate(win._browser.doc.record.features[2], 2)
    assert win._checkpoint_session()
    other = MainWindow(recovery_root=win._recovery_root)
    other._recovery_enabled = False
    try:
        assert other._restore_session() == 3
        assert other._browser.ranges == ((1, 4), (8, 10))
        assert other._active_session.preview.kind == "PROTEIN"
    finally:
        other.close()
        other.deleteLater()
    Path(rna).unlink()
    Path(protein).write_bytes(Path(protein).read_bytes() + b"\n")
    docs, _, errors = session_recovery.restore(win._recovery_root, load_document=win._load_document)
    assert len(docs) == 1 and docs[0].project
    assert len(errors) == 2 and "不存在" in errors[0] and "已变化" in errors[1]


def test_multi_record_and_conflicting_project(win, tmp_path, monkeypatch):
    multi = tmp_path / "two.fasta"
    multi.write_text(">a\nACGT\n>b\nMELKQ\n")
    monkeypatch.setattr(QInputDialog, "getItem", lambda *a: (a[3][-1], True))
    assert win._open_file(str(multi), interactive=True)
    assert win._active_session.preview.index == 1
    assert win._active_session.preview.kind == "PROTEIN"
    assert win._open_file("test_plasmid.gb")
    target = tmp_path / "conflict.sgene"
    assert win._save_to_path(str(target))
    assert win._close_document()
    data = json.loads(target.read_text())
    data["sequence"]["molecule_type"] = "protein"
    target.write_text(json.dumps(data))
    assert not win._open_file(str(target))
    data["sequence"]["molecule_type"] = "DNA"
    data["sequence"]["annotations"]["molecule_type"] = "RNA"
    target.write_text(json.dumps(data))
    before = target.read_bytes()
    assert not win._open_file(str(target))
    assert target.read_bytes() == before


def test_keyboard_and_edges(win, tmp_path):
    assert win._open_file("test_plasmid.gb")
    win._design_panel.show()
    dna = win._active_session
    assert win._open_file(molecule(tmp_path, "RNA", 91))
    assert win._design_panel.isHidden()
    b = win._browser
    win.resize(630, 470)
    b.tabs.setCurrentIndex(2)
    QApplication.processEvents()
    for _ in range(2):
        for i in (0, 90):
            b.map.reveal(i)
            pt = QPoint((b.map.x(i) + b.map.x(i + 1)) // 2, b.map.top) - b.map.origin()
            QTest.mouseClick(b.map.viewport(), Qt.MouseButton.LeftButton, pos=pt)
            assert b.ranges == ((i, i + 1),)
        b.zoom(1)
    b.tabs.setCurrentIndex(1)
    b.letters.setFocus()
    QTest.keySequence(b.letters, QKeySequence(QKeySequence.StandardKey.SelectAll))
    assert b.ranges == ((0, 91),)
    QTest.keySequence(b.letters, QKeySequence(QKeySequence.StandardKey.Copy))
    assert QApplication.clipboard().text() == b.letters.text
    win._activate_document(dna)
    assert not win._design_panel.isHidden()


def test_unlocatable_feature(win, tmp_path):
    assert win._open_file(molecule(tmp_path, "protein", 8))
    b = win._browser
    feature = SeqFeature(None, type="region")
    b.doc.record.features.append(feature)
    b.bind(b.doc, {})
    assert b.info.model.rows[0][2] == "坐标不确定"
    b.locate(feature, 1)
    assert "无法定位" in b.summary.text()
    assert b.ranges == () and not b.copy_button.isEnabled()


@pytest.mark.parametrize("kind,topology", [("ds-RNA", "linear"), ("RNA", "circular")])
def test_unsupported_rna(kind, topology):
    record = SeqRecord(Seq("AGU"), annotations={"molecule_type": kind, "topology": topology})
    with pytest.raises(ValueError, match="线性单链"):
        Preview(record, "RNA")


@pytest.mark.parametrize("kind,n", [("RNA", 100000), ("protein", 10000)])
def test_long_view(win, tmp_path, kind, n):
    assert win._open_file(molecule(tmp_path, kind, n))
    b = win._browser
    QApplication.processEvents()
    b.select(((20, 23),))
    for pos in (0, n // 2, n - 1):
        b.letters.reveal(pos)
        QApplication.processEvents()
        left, right = b.overview._viewport
        assert left <= pos < right
        assert b.ranges == ((20, 23),)
    tail = b.letters.first()
    doc = win._active_session
    assert win._open_file("test_plasmid.gb")
    win._activate_document(doc)
    QApplication.processEvents()
    assert b.letters.first() == tail
    assert b.ranges == ((20, 23),)

@pytest.mark.parametrize("kind", ["PROTEIN", "RNA"])
def test_molecule_entry_points(win, kind, monkeypatch, tmp_path):
    from PySide6.QtWidgets import QFileDialog

    welcome = win._welcome.views[kind]
    button = win._view_buttons[kind]
    assert welcome.isVisible() and not button.isVisible()
    assert welcome.menu() is button.menu()
    open_file, paste, *_, example = button.menu().actions()
    example.trigger()
    sample = win._active_session
    b = win._browser
    assert button.isVisible() and not welcome.isVisible()
    assert b.doc.kind == kind and b.doc.source == "内置示例"
    assert b.tabs.currentIndex() == 2 and b.map.entries
    assert not sample.dirty and not sample.path
    assert win._open_file("test_plasmid.gb")
    assert button.isVisible()
    dna = win._active_session
    win._seq_view.set_selection(10, 20)
    example.trigger()
    assert win._active_session is sample and len(win._sessions) == 2
    seq = "aCgT" if kind == "PROTEIN" else "aCgU"
    path = tmp_path / "ambiguous.fa"
    path.write_text(">fragment\n" + seq + "\n")
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a: (str(path), ""))
    open_file.trigger()
    assert b.doc.kind == kind and b.letters.text == seq
    assert win._active_session.path == str(path)
    monkeypatch.setattr(QInputDialog, "getMultiLineText", lambda *a: (seq, True))
    paste.trigger()
    assert b.doc.kind == kind and b.letters.text == seq and not win._active_session.path
    current = win._active_session
    wrong = molecule(tmp_path, "RNA" if kind == "PROTEIN" else "protein")
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a: (wrong, ""))
    open_file.trigger()
    assert win._active_session is current
    win._activate_document(dna)
    assert win._seq_view._selection == (10, 20)
