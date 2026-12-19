"""G4 behavior: two-document ownership, failure semantics and local recovery."""
import json
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
from PySide6.QtWidgets import QMessageBox, QFileDialog

import sproutgene
from sproutgene.core import session_recovery
from sproutgene.core.design_workspace import FishTarget
from sproutgene.core.document_session import DocumentSession
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.plasmid_view import PlasmidSelection


@pytest.fixture
def window(monkeypatch):
    monkeypatch.setattr(QMessageBox, 'warning', lambda *a, **k: QMessageBox.StandardButton.Ok)
    w = MainWindow()
    yield w
    w._recovery_timer.stop()
    w.close()
    w.deleteLater()


@pytest.fixture
def paths(tmp_path):
    result = []
    for name, seq in [('a', 'ACGTGAATTCACTGACGTTAGCTAGGATCC'),
                      ('b', 'TTTTCCCGGGTTTAAGCTTAACCGGTTAAC')]:
        rec = SeqRecord(Seq(seq), id=name, name=name,
                        annotations={'molecule_type': 'DNA', 'topology': 'linear'},
                        features=[SeqFeature(FeatureLocation(2, 10, strand=1), type='CDS',
                                             qualifiers={'label': [name]})])
        path = tmp_path / f'{name}.sgene'
        sproutgene.save(rec, str(path))
        result.append(str(path))
    return result


def edit(w, value):
    assert w._replace_sequence_range(0, 3, value)


def test_contract_defaults_are_independent():
    a, b = DocumentSession(), DocumentSession()
    assert a.session_id != b.session_id
    assert a.undo_stack is not b.undo_stack
    a.analysis_results['x'] = 3
    a.history.append('a')
    assert not b.analysis_results and not b.history


def test_two_document_undo_dirty_save_and_view_projection(window, paths):
    w = window
    assert w._open_file(paths[0])
    a = w._active_session
    original_a = str(w._record.seq)
    edit(w, 'CCC')
    edited_a_version = w._project_state.current.version_id
    assert w._open_file(paths[1])
    b = w._active_session
    original_b = str(w._record.seq)
    assert b is not a and not b.dirty and a.dirty
    edit(w, 'AAA')
    w._document_tabs.setCurrentIndex(0)
    assert w._record is a.record and str(w._record.seq).startswith('CCC')
    assert w._project_state.current.version_id == edited_a_version
    assert w._seq_view._seq == w._plasmid_view._last[-1] == w._enzyme_panel._seq == str(a.record.seq)
    assert w._record.features[0].qualifiers['label'] == ['a']
    w._on_undo()
    assert str(a.record.seq) == original_a and not a.dirty and b.dirty
    w._on_redo()
    assert a.dirty
    assert w._on_save()
    assert not a.dirty and b.dirty and not w._document_tabs.tabText(0).endswith('*')
    assert w._document_tabs.tabText(1).endswith('*')
    w._document_tabs.setCurrentIndex(1)
    w._on_undo()
    assert str(b.record.seq) == original_b and not b.dirty
    assert str(a.record.seq).startswith('CCC')
    assert sproutgene.load(paths[0]).seq == a.record.seq


def test_selection_search_digest_history_and_fragment_tab_isolation(window, paths):
    w = window
    w._open_file(paths[0])
    a = w._active_session
    w._show_sequence_search()
    w._sequence_search_bar.set_query_text('GAATTC')
    w._sequence_search_bar._emit_search_requested()
    w._seq_view.set_selection(1, 5)
    w._enzyme_panel._checkboxes['EcoRI'].setChecked(True)
    # Preserve unchecked fragment and reordered list with its true sequence.
    digest = list(w._enzyme_panel._fragments)
    if digest:
        w._enzyme_panel._fragment_table.cellWidget(0, 0).setChecked(False)
    w._log_action('only-a')
    w._open_plasmid_selection_fragment(PlasmidSelection(1, 5, len(w._record), str(w._record.seq)))
    w._open_file(paths[1])
    assert w._seq_view._selection is None and w._sequence_search_result is None
    assert w._sequence_search_bar.query_text == '' and w._tab_widget.count() == 3
    assert all('only-a' not in h for h in w._history_panel._history)
    w._seq_view.set_selection(10, 15)
    w._log_action('only-b')
    w._document_tabs.setCurrentIndex(0)
    assert w._active_session is a and w._seq_view._selection == (1, 5)
    assert w._sequence_search_bar.query_text == 'GAATTC'
    assert w._sequence_search_result.query == 'GAATTC'
    assert w._plasmid_view.search_match == w._sequence_search_result.matches[0]
    assert w._enzyme_panel._fragments == digest
    if digest:
        assert not w._enzyme_panel._fragment_table.cellWidget(0, 0).isChecked()
    assert any('only-a' in h for h in w._history_panel._history)
    assert all('only-b' not in h for h in w._history_panel._history)
    assert w._tab_widget.count() == 4
    w._document_tabs.setCurrentIndex(1)
    assert w._seq_view._selection == (10, 15)


def test_new_document_and_duplicate_open_never_discard(window, paths, monkeypatch):
    w = window
    w._open_file(paths[0])
    a = w._active_session
    edit(w, 'CCC')
    monkeypatch.setattr(w, '_confirm_discard_changes', lambda: pytest.fail('opening must not discard'))
    assert w._open_file(paths[1])
    assert w._open_file(str(Path(paths[0]).parent / '.' / 'a.sgene'))
    assert len(w._sessions) == 2 and w._active_session is a and a.dirty
    assert w._on_new_fish_workspace()
    assert len(w._sessions) == 3 and w._fish_workspace_mode
    target = FishTarget.from_input('AUGCCAUUGAAGCUACGUAA', name='RNA', source_kind='pasted_rna', representation='rna_u')
    w.add_fish_target(target)
    fish = w._active_session
    w._document_tabs.setCurrentIndex(0)
    assert not w._design_workspace.fish_targets
    w._document_tabs.setCurrentIndex(2)
    assert w._design_workspace.fish_targets == (target,)
    w._on_undo()
    assert not fish.dirty and a.dirty


def test_open_failure_is_transactional(window, paths, tmp_path):
    w = window
    w._open_file(paths[0]); edit(w, 'CCC')
    session = w._active_session
    assert not w._open_file(str(tmp_path / 'missing.gb'))
    assert w._active_session is session and len(w._sessions) == 1 and session.dirty
    assert session.undo_stack.can_undo


def test_cancel_and_failed_save_retain_closed_document(window, paths, monkeypatch):
    w = window
    w._open_file(paths[0]); edit(w, 'CCC')
    w._open_file(paths[1])
    b = w._active_session
    monkeypatch.setattr(QMessageBox, 'question', lambda *a, **k: QMessageBox.StandardButton.Cancel)
    assert not w._close_document(0)
    assert len(w._sessions) == 2 and w._active_session is b
    monkeypatch.setattr(QMessageBox, 'question', lambda *a, **k: QMessageBox.StandardButton.Save)
    monkeypatch.setattr(sproutgene, 'save', lambda *a, **k: (_ for _ in ()).throw(OSError('disk full')))
    assert not w._close_document(0)
    assert len(w._sessions) == 2 and w._sessions[0].dirty and w._active_session is b


def test_close_all_cancel_removes_nothing_then_discard_closes(window, paths, monkeypatch):
    w = window
    w._open_file(paths[0]); edit(w, 'CCC')
    w._open_file(paths[1]); edit(w, 'AAA')
    original = w._active_session
    choices = iter([QMessageBox.StandardButton.Discard, QMessageBox.StandardButton.Cancel])
    monkeypatch.setattr(QMessageBox, 'question', lambda *a, **k: next(choices))
    assert not w._close_all_documents()
    assert len(w._sessions) == 2 and all(s.dirty for s in w._sessions)
    assert w._active_session is original
    monkeypatch.setattr(QMessageBox, 'question', lambda *a, **k: QMessageBox.StandardButton.Discard)
    assert w._close_all_documents()
    assert not w._sessions and w._record is None
    assert not w._save_action.isEnabled() and not w._undo_action.isEnabled()
    assert w._plasmid_view._last[0] == 0


def test_save_all_stops_on_failure_keeps_active_and_saved_items(window, paths, monkeypatch):
    w = window
    w._open_file(paths[0]); edit(w, 'CCC')
    w._open_file(paths[1]); edit(w, 'AAA')
    a, b = w._sessions
    original_save = sproutgene.save
    def save(rec, filepath, **kw):
        if filepath == paths[1]:
            raise OSError('no space')
        original_save(rec, filepath, **kw)
    monkeypatch.setattr(sproutgene, 'save', save)
    assert not w._on_save_all()
    assert not a.dirty and b.dirty and w._active_session is b
    assert str(sproutgene.load(paths[0]).seq).startswith('CCC')
    assert str(sproutgene.load(paths[1]).seq).startswith('TTT')


def test_save_as_cancel_and_other_open_path_are_safe(window, paths, monkeypatch):
    w = window
    w._open_file(paths[0]); edit(w, 'CCC')
    a = w._active_session
    w._open_file(paths[1]); w._activate_document(a)
    monkeypatch.setattr(QFileDialog, 'getSaveFileName', lambda *a, **k: ('', ''))
    assert not w._on_save_as() and a.path == paths[0] and a.dirty
    assert not w._save_to_path(paths[1])
    assert str(sproutgene.load(paths[1]).seq).startswith('TTT')


def test_crash_recovery_roundtrip_dirty_dna_fish_selection_and_search(window, paths, tmp_path):
    w = window
    root = tmp_path / 'recovery'
    w._recovery_root = str(root)
    w._open_file(paths[0]); edit(w, 'CCC')
    w._sequence_search_bar.set_query_text('GAATTC')
    w._sequence_search_bar._emit_search_requested()
    w._seq_view.set_selection(4, 9)
    w._open_file(paths[1])
    w._on_new_fish_workspace()
    w.add_fish_target(FishTarget.from_input('AUGCCAUUGAAGCUACGUAA', name='RNA', source_kind='pasted_rna', representation='rna_u'))
    w._document_tabs.setCurrentIndex(0)
    assert w._checkpoint_session()
    recovered = MainWindow(recovery_root=str(root))
    try:
        assert recovered._restore_session() == 3
        assert recovered._active_session is recovered._sessions[0]
        assert recovered._seq_view._selection == (4, 9)
        assert recovered._sequence_search_result.query == 'GAATTC'
        assert recovered._sessions[0].dirty and not recovered._sessions[1].dirty
        assert recovered._sessions[2].dirty and recovered._sessions[2].fish_mode
        assert not recovered._undo_stack.can_undo
        assert str(sproutgene.load(paths[0]).seq).startswith('ACG')
        assert recovered._on_save()
        assert not recovered._is_modified()
        assert recovered._restore_session() == 0
    finally:
        recovered.close()


def test_normal_exit_does_not_resurrect_discarded_edits(window, paths, tmp_path):
    w = window; w._recovery_root = str(tmp_path / 'recovery')
    w._open_file(paths[0]); edit(w, 'CCC')
    w._on_new_fish_workspace()
    w.add_fish_target(FishTarget.from_input('AUGCCAUUGAAGCUACGUAA', name='RNA', source_kind='pasted_rna', representation='rna_u'))
    assert w._checkpoint_session(for_exit=True)
    restored, _, errors = session_recovery.restore(w._recovery_root, load_document=w._load_document)
    assert not errors and len(restored) == 1 and not restored[0].dirty
    assert str(restored[0].record.seq).startswith('ACG')


def test_checkpoint_failure_retains_prior_manifest(window, paths, tmp_path, monkeypatch):
    w = window; w._recovery_root = str(tmp_path / 'recovery')
    w._open_file(paths[0]); assert w._checkpoint_session()
    manifest = Path(w._recovery_root) / 'manifest.json'
    baseline = manifest.read_bytes()
    edit(w, 'CCC')
    monkeypatch.setattr(sproutgene, 'save', lambda *a, **k: (_ for _ in ()).throw(OSError('disk full')))
    assert not w._checkpoint_session()
    assert manifest.read_bytes() == baseline and w._is_modified()
    restored, _, errors = session_recovery.restore(w._recovery_root, load_document=w._load_document)
    assert not errors and str(restored[0].record.seq).startswith('ACG')


def test_corrupt_and_missing_recovery_entries_report_partial_results(window, paths, tmp_path):
    w = window; root = tmp_path / 'recovery'; w._recovery_root = str(root)
    w._open_file(paths[0]); w._open_file(paths[1]); assert w._checkpoint_session()
    manifest = root / 'manifest.json'; data = json.loads(manifest.read_text(encoding="utf-8"))
    (root / data['documents'][0]['snapshot']).unlink()
    restored, _, errors = session_recovery.restore(root, load_document=w._load_document)
    assert len(restored) == 1 and len(errors) == 1
    data['documents'][1]['snapshot'] = '../a.sgene'
    manifest.write_text(json.dumps(data))
    assert len(session_recovery.restore(root, load_document=w._load_document)[2]) == 2
    manifest.write_text('not json')
    assert session_recovery.restore(root, load_document=w._load_document)[2]


def test_activation_token_stays_invalid_after_switching_back(window, paths):
    w = window
    w._open_file(paths[0]); before = w._design_context_token()
    w._open_file(paths[1]); w._document_tabs.setCurrentIndex(0)
    assert w._design_context_token() != before


def test_tab_move_and_inactive_close_preserve_owner(window, paths):
    w = window
    w._open_file(paths[0]); a = w._active_session
    w._open_file(paths[1]); b = w._active_session
    w._document_tabs.moveTab(0, 1)
    assert w._sessions == [b, a] and w._active_session is b
    assert w._close_document(1)
    assert w._sessions == [b] and w._active_session is b


@pytest.mark.parametrize('answer', [QMessageBox.StandardButton.Yes, QMessageBox.StandardButton.No])
def test_startup_nested_restore_prompt_cannot_overwrite_checkpoint(window, paths, tmp_path, monkeypatch, answer):
    from PySide6.QtTest import QTest
    w = window
    root = tmp_path / 'recovery'
    w._recovery_root = str(root)
    w._open_file(paths[0]); edit(w, 'CCC')
    w._open_file(paths[1]); assert w._checkpoint_session()
    previous = (root / 'manifest.json').read_bytes()
    def choose(*a, **k):
        # Simulate a human leaving the native modal restore prompt open longer
        # than the 800 ms autosnapshot timer; Qt still services nested events.
        QTest.qWait(1000)
        assert (root / 'manifest.json').read_bytes() == previous
        return answer
    monkeypatch.setattr(QMessageBox, 'question', choose)
    startup = MainWindow(restore_session=True, recovery_root=str(root))
    try:
        QTest.qWait(20)
        if answer == QMessageBox.StandardButton.Yes:
            assert len(startup._sessions) == 2 and startup._sessions[0].dirty
        else:
            assert not startup._sessions and not startup._recovery_timer.isActive()
            assert (root / 'manifest.json').read_bytes() == previous
    finally:
        startup._recovery_timer.stop()
        startup.close(); startup.deleteLater()
