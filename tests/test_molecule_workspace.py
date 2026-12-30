"""Mac multiview regression cases using only generated records."""

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from PySide6.QtWidgets import QApplication, QInputDialog, QMessageBox

from sproutgene.core import molecule_project, session_recovery
from sproutgene.core.document_session import DocumentSession
from sproutgene.core.molecule_edits import edit, independent
from sproutgene.core.selection_copy import translate_cds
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


def dna(win, tmp_path):
    rec = SeqRecord(
        Seq("ACGT" * 30), id="fixture", annotations={"molecule_type": "DNA", "topology": "circular"}
    )
    rec.features = [
        SeqFeature(loc, type="CDS", qualifiers={"label": ["mark"]})
        for loc in (
            FeatureLocation(1, 31, 1),
            FeatureLocation(4, 34, -1),
            CompoundLocation([FeatureLocation(2, 7, 1), FeatureLocation(15, 25, 1)]),
            CompoundLocation([FeatureLocation(115, 120, 1), FeatureLocation(0, 7, 1)]),
        )
    ]
    path = tmp_path / "fixture.gb"
    SeqIO.write(rec, path, "genbank")
    assert win._open_file(str(path))
    return win._active_session


def test_link(win, tmp_path):
    d = dna(win, tmp_path)
    assert win._change_feature_color(d.record.features[0], "#3355cc")
    win._seq_view.set_selection(3, 9)
    c = win._cds_browser
    for i in [0, 1, 0]:
        f = d.record.features[i]
        c.open(f)
        assert d.dirty
        assert str(win._browser.doc.record.seq) == translate_cds(str(d.record.seq), f).amino_acids
        assert win._active_session.cds_source.index == i
        assert c.back.isEnabled()
        c.back.click()
        assert win._active_session is d and win._seq_view._selection == (3, 9)
    assert len(win._sessions) == 3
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


def test_cds_choices(win, tmp_path, monkeypatch):
    d = dna(win, tmp_path)
    win._seq_view.set_selection(4, 6)
    monkeypatch.setattr(QInputDialog, "getItem", lambda *a: ("", False))
    win._cds_browser.open()
    assert win._active_session is d
    d.record.features[0].qualifiers["exception"] = ["unsupported"]
    win._cds_browser.open(d.record.features[0])
    assert win._active_session is d
    win._seq_view.set_selection(80, 90)
    win._cds_browser.open()
    assert win._active_session is d


@pytest.mark.parametrize("i", range(4))
@pytest.mark.parametrize("offset", [0, 1, 2])
def test_mapping(win, tmp_path, i, offset):
    from sproutgene.core.cds_coordinates import to_dna, to_protein

    d = dna(win, tmp_path)
    f = d.record.features[i]
    positions = list(f.location)[offset:]
    size = len(positions) // 3
    for r in [(0, 1), (size - 1, size), (0, size)]:
        parts = to_dna(f, offset, size, [r])
        assert sorted(j for a, b in parts for j in range(a, b)) == sorted(
            positions[3 * r[0] : 3 * r[1]]
        )
        assert to_protein(f, offset, size, parts) == ((r,), "")
    pos = positions[0]
    assert "部分密码子" in to_protein(f, offset, size, [(pos, pos + 1)])[1]


def test_cross_window_ranges(win, tmp_path):
    d = dna(win, tmp_path)
    win._cds_browser.open(d.record.features[2])
    peer = win._on_move_document_window()
    peer._browser.select(((1, 3),))
    peer._cds_browser.to_source()
    expected = ((5, 7), (15, 19))
    assert (
        win._seq_view._linked_ranges
        == win._plasmid_view._linked_ranges
        == win._sequence_overview._ranges
        == expected
    )
    assert not win._seq_view._selection
    win._seq_view.set_selection(1, 4)
    assert not win._plasmid_view._linked_ranges
    win._cds_browser.from_selection()
    assert win._browser.ranges == ((0, 1),)
    win._cds_browser.go_back()
    win._change_feature_color(d.record.features[2], "#3355cc")
    assert not peer._cds_browser.locate.isEnabled()


@pytest.mark.parametrize("kind,text,extra", [("RNA", "aUgc", "UU"), ("PROTEIN", "MELk*", "XU")])
def test_edit(win, kind, text, extra, monkeypatch):
    monkeypatch.setattr(QInputDialog, "getText", lambda *a, **kw: ("demo", True))
    monkeypatch.setattr(QInputDialog, "getMultiLineText", lambda *a: (text, True))
    ed = win._molecule_editor
    ed.new(kind)
    s = win._active_session
    assert s.editable_molecule and s.dirty and ed.edit_button.isVisible()
    b = win._browser
    b.select(((1, 3),))
    ed.run("剪切")
    assert QApplication.clipboard().text() == text[1:3] and b.letters.text == text[:1] + text[3:]
    ed.undo.click()
    assert b.letters.text == text and b.ranges == ((1, 3),)
    ed.redo.click()
    assert b.letters.text == text[:1] + text[3:]
    win._on_undo()
    QApplication.clipboard().setText(extra)
    ed.run("粘贴")
    assert b.letters.text == text[:1] + extra + text[3:]
    prev = s.preview
    QApplication.clipboard().setText("a-g")
    ed.run("粘贴")
    assert s.preview is prev
    monkeypatch.setattr(QMessageBox, "question", lambda *a: QMessageBox.StandardButton.Cancel)
    assert not win._close_document()


def test_copy_edit(win, tmp_path, monkeypatch):
    d = dna(win, tmp_path)
    win._cds_browser.open(d.record.features[0])
    orig = win._active_session
    old = str(orig.preview.record.seq)
    monkeypatch.setattr(QInputDialog, "getText", lambda *a, **kw: ("copy", True))
    ed = win._molecule_editor
    ed.clone.click()
    win._browser.select(((2, 5),))
    ed.run("删除")
    assert win._browser.letters.text == old[:2] + old[5:]
    assert str(orig.preview.record.seq) == old and not d.dirty
    peer = win._on_move_document_window()
    peer._on_undo()
    assert peer._browser.letters.text == old


def test_shift():
    doc = independent("RNA", "demo", "ACGU" * 50)
    doc.record.features = [SeqFeature(FeatureLocation(10, 68), type="region")]
    shifted = edit(doc, 0, 0, "au")
    assert int(shifted.record.features[0].location.start) == 12
    changed = edit(shifted, 11, 80, "")
    assert changed.record.features[0].location is None
    assert "sg_review" in changed.record.features[0].qualifiers
    assert len(edit(doc, 200, 200, "A").record) == 201
    for arg in ["TT", "A-", " * "]:
        with pytest.raises(ValueError):
            edit(doc, 10, 15, arg)


@pytest.mark.parametrize("kind,text", [("RNA", "aUgC" * 25), ("PROTEIN", "MeLkX*" * 15)])
def test_projects(win, tmp_path, kind, text, monkeypatch):
    doc = independent(kind, "demo", text)
    doc.record.features = [
        SeqFeature(FeatureLocation(2, 8), type="Region", qualifiers={"label": ["site"]})
    ]
    s = DocumentSession(preview=doc)
    win._add_document(s)
    win._browser.select(((6, 12),))
    target = tmp_path / "test.sgene"
    assert win._save_to_path(target)
    assert not s.dirty and win._save_action.isEnabled()
    assert win._close_document()
    assert win._open_file(target)
    s = win._active_session
    assert s.editable_molecule and not s.dirty
    assert win._browser.ranges == ((6, 12),) and win._browser.letters.text == text
    assert s.preview.record.features[0].qualifiers["label"] == ["site"]
    for ext in ("fasta", "gb"):
        file = tmp_path / ("export." + ext)
        molecule_project.export(s.preview, file)
        out = SeqIO.read(file, "genbank" if ext == "gb" else ext)
        assert str(out.seq).upper() == text.upper()
    win._molecule_editor.run("删除")
    assert s.dirty
    before = target.read_bytes()
    assert win._checkpoint_session()
    recovered, _, errors = session_recovery.restore(
        win._recovery_root, load_document=win._load_document
    )
    assert (
        not errors
        and recovered[0].dirty
        and str(recovered[0].preview.record.seq) == text[:6] + text[12:]
    )
    assert win._checkpoint_session(for_exit=True)
    recovered, _, errors = session_recovery.restore(
        win._recovery_root, load_document=win._load_document
    )
    assert not errors and not recovered[0].dirty and str(recovered[0].preview.record.seq) == text
    monkeypatch.setattr(
        molecule_project, "_atomic_write_json", lambda *a: (_ for _ in ()).throw(OSError("disk"))
    )
    assert not win._on_save()
    assert s.dirty and before == target.read_bytes()


def test_mixed_save(win, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QFileDialog

    d = dna(win, tmp_path)
    assert win._save_to_path(tmp_path / "old.sgene")
    win._change_feature_color(d.record.features[0], "#3355cc")
    win._show_molecule_example("RNA")
    assert win._on_new_fish_workspace()
    assert win._save_to_path(tmp_path / "fish.sgene")
    s = DocumentSession(preview=independent("RNA", "new", "ACuG"))
    win._add_document(s)
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a: ("", ""))
    assert not win._on_save_as() and s.dirty
    monkeypatch.setattr(
        QFileDialog, "getSaveFileName", lambda *a: (str(tmp_path / "RNA.sgene"), "")
    )
    assert win._on_save_all()
    assert s.path and not s.dirty and not d.dirty
    win._browser.select(((1, 2),))
    win._molecule_editor.run("删除")
    assert s.dirty
    win._on_undo()
    assert not s.dirty
    assert win._checkpoint_session()
    restored, _, errors = session_recovery.restore(
        win._recovery_root, load_document=win._load_document
    )
    assert (
        not errors
        and len(restored) == 3
        and restored[1].fish_mode
        and restored[2].editable_molecule
    )


@pytest.mark.parametrize("kind,text", [("PROTEIN", "MeLK" * 25), ("RNA", "aUGc" * 25)])
def test_annotations(win, tmp_path, kind, text, monkeypatch):
    from PySide6.QtWidgets import QDialog

    from sproutgene.ui.molecule_annotation import AnnotationDialog, parse_regions

    win._add_document(DocumentSession(preview=independent(kind, "example", text)))
    b = win._browser
    ed = win._molecule_editor

    def finish(d):
        d.name.setText("片段" if d.current is None else "位点")
        d.coords.setText("2-4, 9-10" if d.current is None else "42")
        d.color.choose("#ED9149" if d.current is None else "#7566C5")
        d.accept()
        return QDialog.DialogCode.Accepted

    monkeypatch.setattr(AnnotationDialog, "exec", finish)
    ed.annotation("新增")
    assert b.ranges == ((1, 4), (8, 10))
    assert b.info.model.rows[0][-1] == "#ed9149"
    b.copy()
    assert QApplication.clipboard().text() == text[1:4] + text[8:10]
    ed.annotation("修改")
    assert b.ranges == ((41, 42),) and b.info.model.rows[0][0] == "位点"
    assert b.info.model.rows[0][-1] == "#7566c5"
    assert b.map.entries[0][1] == b.ranges
    monkeypatch.setattr(QMessageBox, "question", lambda *a: QMessageBox.StandardButton.Yes)
    ed.annotation("删除")
    assert not b.doc.record.features
    win._on_undo()
    assert b.ranges == ((41, 42),)
    assert b.letters.residue_colors == (kind == "PROTEIN")
    if kind == "PROTEIN":
        b.palette_toggle.click()
    b.copy()
    assert QApplication.clipboard().text() == text[41]
    for dark in (True, False):
        win._apply_effective_theme(dark)
        QApplication.processEvents()
        assert not b.grab().isNull()
    target = tmp_path / "features.sgene"
    assert win._save_to_path(target) and win._close_document() and win._open_file(target)
    assert (
        b.ranges == ((41, 42),)
        and not b.letters.residue_colors
        and b.info.model.rows[0][-1] == "#7566c5"
    )
    for invalid in ("0", "3-2", "2-4,4-8", "101"):
        with pytest.raises(ValueError):
            parse_regions(invalid, 100, None)


@pytest.mark.parametrize("fmt", ["svg", "pdf", "png"])
def test_full_export(win, tmp_path, fmt):
    from PySide6.QtGui import QImage
    from PySide6.QtSvg import QSvgRenderer
    from PySide6.QtWidgets import QGraphicsSimpleTextItem

    from sproutgene.ui.molecule_export import export_linear, full_scene

    for kind in ("RNA", "PROTEIN"):
        doc = independent(kind, "中文标签", ("ACGU" if kind == "RNA" else "MLKE") * 25000)
        doc.record.features = [
            SeqFeature(FeatureLocation(i, i + 1), type="Site", qualifiers={"label": [f"位点 {i}"]})
            for i in range(35)
        ]
        doc.record.features.append(
            SeqFeature(
                CompoundLocation([FeatureLocation(1, 4), FeatureLocation(99990, 100000)]),
                type="Region",
                qualifiers={"label": ["跨段特征"]},
            )
        )
        win._add_document(DocumentSession(preview=doc))
        b = win._browser
        b.tabs.setCurrentIndex(2)
        b.zoom(1)
        b.map.horizontalScrollBar().setValue(150)
        b.select(((100, 200),))
        old = b.snapshot()
        scene = full_scene(doc)
        assert scene.sceneRect().contains(scene.itemsBoundingRect())
        texts = [item.text() for item in scene.items() if isinstance(item, QGraphicsSimpleTextItem)]
        assert "跨段特征" in texts and "100,000" in texts and "位点 0" in texts
        out = tmp_path / (kind + "." + fmt)
        assert export_linear(doc, out)["expanded_labels"] == 36
        assert b.snapshot() == old
        if fmt == "png":
            im = QImage(str(out))
            assert (
                not im.isNull()
                and max(im.width(), im.height()) == 4800
                and im.dotsPerMeterX() == 23622
            )
        elif fmt == "svg":
            assert QSvgRenderer(str(out)).isValid()
        else:
            assert out.read_bytes().startswith(b"%PDF-") and b"%%EOF" in out.read_bytes()[-100:]


def test_shortcuts_and_review(win, tmp_path):
    from PySide6.QtGui import QKeySequence
    from PySide6.QtTest import QTest

    doc = independent("RNA", "keyboard", "ACGU" * 40)
    doc.record.features = [
        SeqFeature(FeatureLocation(1, 12, 1), type="Region", qualifiers={"label": ["R"]})
    ]
    s = DocumentSession(preview=doc)
    win._add_document(s)
    b = win._browser
    b.select(((2, 5),))
    b.letters.setFocus()

    def key(command):
        QTest.keySequence(b.letters, QKeySequence(command))
        QApplication.processEvents()

    key(QKeySequence.StandardKey.Cut)
    assert len(b.letters.text) == 157 and "待核对" in b.info.model.rows[0][0]
    key(QKeySequence.StandardKey.Undo)
    assert len(b.letters.text) == 160 and "待核对" not in b.info.model.rows[0][0]
    key(QKeySequence.StandardKey.Redo)
    assert len(b.letters.text) == 157


def test_unsaved_discard_and_corrupt_molecule(win, tmp_path):
    import json

    doc = independent("PROTEIN", "new", "ACGT")
    s = DocumentSession(preview=doc)
    win._add_document(s)
    assert win._checkpoint_session(for_exit=True)
    items, _, errors = session_recovery.restore(
        win._recovery_root, load_document=win._load_document
    )
    assert not items and not errors
    target = tmp_path / "source.sgene"
    molecule_project.write(doc, {}, target)
    data = json.loads(target.read_text())
    for key, value in [("version", 99), ("kind", "DNA"), ("view", {"ranges": [[-1, 4]]})]:
        target.write_text(json.dumps({**data, key: value}))
        assert not win._open_file(target)
        assert win._active_session is s
