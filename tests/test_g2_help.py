"""Offline help, real shortcut registry, safe examples and feedback regressions."""
import json
import gc
from copy import deepcopy
from pathlib import Path

import pytest
from Bio.Seq import Seq
from PySide6.QtCore import QTimer, QUrl, Qt
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import QApplication, QDialog, QFileDialog, QMessageBox, QMenu
from shiboken6 import Shiboken

from sproutgene.core.sgene_format import import_sgene_document
from sproutgene.ui.help_center import (
    ASSET_ROOT, TOPICS, HelpDialog, copy_example, example_path,
    shortcut_inventory, shortcut_conflicts,
)
from sproutgene.ui.feedback_dialog import FeedbackDialog, diagnostic_summary, save_summary
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.tm_conditions_dialog import TmConditionsDialog
from sproutgene.core.thermodynamics import TmConditions


@pytest.fixture
def window():
    w = MainWindow()
    yield w
    w.close()
    w.deleteLater()


@pytest.mark.parametrize('topic', [key for key, _ in TOPICS])
def test_all_topics_offline_readonly_local_resources(topic, window):
    dialog = HelpDialog(window, topic=topic, shortcuts=shortcut_inventory(window.menuBar()))
    assert dialog.browser.isReadOnly()
    assert not dialog.browser.openExternalLinks()
    assert not dialog.browser.openLinks()
    assert len(dialog.browser.toPlainText()) > 100
    assert dialog.browser.loadResource(2, QUrl('https://example.org/image.png')) is None
    assert dialog.browser.loadResource(2, QUrl('file:///etc/passwd')) is None
    assert dialog.copy_button.isHidden() == (topic != 'examples')
    # No navigation to arbitrary files or URLs, including path traversal.
    dialog._follow_link(QUrl('file:///etc/passwd'))
    dialog._follow_link(QUrl('https://example.org'))
    dialog._follow_link(QUrl('help://tm/../../etc/passwd'))
    assert dialog.topics.currentData() == topic
    dialog._follow_link(QUrl('help://tm'))
    assert dialog.topics.currentData() == 'tm'
    dialog.close()
    dialog.deleteLater()


def test_find_wrap_and_missing(window):
    dialog = HelpDialog(window, topic='tm')
    dialog.search.setText('mol/L')
    dialog.find_next()
    assert '已找到' in dialog.find_status.text()
    dialog.find_next()
    dialog.find_next()
    assert dialog.browser.textCursor().selectedText() == 'mol/L'
    dialog.search.setText('NOT_PRESENT_23952')
    dialog.find_next()
    assert '没有匹配' in dialog.find_status.text()
    dialog.close()
    dialog.deleteLater()


def test_shortcuts_live_changes_prefix_detection_and_old_bindings(window):
    rows = shortcut_inventory(window.menuBar())
    assert len(rows) == 29
    assert not shortcut_conflicts(rows)
    expected = {'Ctrl+O', 'Ctrl+S', 'Ctrl+Shift+S', 'Ctrl+C', 'Ctrl+A',
                'Ctrl+Shift+G', 'Ctrl+Z', 'Ctrl+Y', 'Del', 'Backspace',
                'Ctrl++', 'Ctrl+-', 'Ctrl+Shift+F', 'Ctrl+F', 'Ctrl+L',
                'Ctrl+Alt+Up', 'Ctrl+Alt+Down', 'Alt+Up', 'Alt+Down', 'Ctrl+Shift+M', 'F1',
                'Ctrl+X','Ctrl+V','Ctrl+Shift+V'}
    assert expected <= {row['portable'] for row in rows}
    if QApplication.instance().platformName() == 'cocoa':
        assert '⌘O' in {row['native'] for row in rows}
    window._help_actions['overview'].setShortcut(QKeySequence('Ctrl+O'))
    assert shortcut_conflicts(shortcut_inventory(window.menuBar()))
    sample = [{'action':'first', 'portable':'Ctrl+K', 'native':'Ctrl+K'},
              {'action':'second', 'portable':'Ctrl+K, Ctrl+C', 'native':'Ctrl+K, Ctrl+C'}]
    assert shortcut_conflicts(sample)


def test_shortcuts_state_follows_document_and_deduplicates_shared_actions(window):
    before = shortcut_inventory(window.menuBar())
    save = next(row for row in before if row['portable'] == 'Ctrl+S')
    assert not save['enabled']
    assert window._open_file(str(example_path('dna')))
    after = shortcut_inventory(window.menuBar())
    assert next(row for row in after if row['portable'] == 'Ctrl+S')['enabled']
    window.menuBar().actions()[0].menu().addAction(window._help_actions['overview'])
    assert sum(row['portable'] == 'F1' for row in shortcut_inventory(window.menuBar())) == 1


def test_shortcut_inventory_preserves_all_menu_lifetimes_and_document_open(window, monkeypatch):
    # Keep menu wrappers, but deliberately release the temporary action wrapper
    # lists after inspecting the unchanged Qt structure. The original traversal
    # used QAction.menu() and broke live menu ownership when these were released.
    menus = window.findChildren(QMenu)
    structure = [(menu, [Shiboken.getCppPointer(action)[0] for action in menu.actions()])
                 for menu in menus]
    before = shortcut_inventory(window.menuBar())
    assert len(before) == 29
    for _ in range(3):
        # Other callers still use the public QAction.menu() API. Releasing its
        # temporary wrappers must also preserve every live window-owned menu.
        for action in window.menuBar().actions():
            assert Shiboken.isValid(action.menu())
        del action
        assert shortcut_inventory(window.menuBar()) == before
        gc.collect()
        assert all(Shiboken.isValid(menu) for menu in menus)
        for menu, pointers in structure:
            actions = menu.actions()
            assert all(Shiboken.isValid(action) for action in actions)
            assert [Shiboken.getCppPointer(action)[0] for action in actions] == pointers
    def unexpected_warning(parent, title, message, *args, **kwargs):
        raise AssertionError(f"Opening the valid example raised {title}: {message}")
    monkeypatch.setattr(QMessageBox, 'warning', unexpected_warning)
    assert window._open_file(str(example_path('dna')))
    assert len(window._record.seq) == 1500
    assert len(window._record.features) == 4
    assert window._save_action.isEnabled()
    gc.collect()
    assert all(Shiboken.isValid(menu) for menu in menus)
    assert Shiboken.isValid(window._template_match_action)
    assert Shiboken.isValid(window._move_window_action)


@pytest.mark.parametrize('key', ['dna', 'rna'])
def test_copy_example_bytes_and_document_integrity(key, tmp_path):
    source = example_path(key)
    original = source.read_bytes()
    destination = tmp_path / f'中文示例-{key}.sgene'
    copy_example(key, destination)
    assert source.read_bytes() == original == destination.read_bytes()
    rec, project, workspace = import_sgene_document(str(destination))
    if key == 'dna':
        assert len(rec.seq) == 1500
        assert rec.annotations['topology'] == 'circular'
        assert len(rec.features) == 4
        assert str(rec.seq[50:56]) == 'GAATTC'
        assert len(rec.features[-1].location.parts) == 2
        negative = rec.features[1]
        assert negative.location.strand == -1
        assert str(negative.extract(rec.seq).translate()) == 'M'+'A'*58+'*'
    else:
        assert rec is None and len(workspace.fish_targets) == 1
        assert len(workspace.fish_targets[0].target_sequence) == 600
        assert workspace.probe_runs == ()


def test_copy_rejects_asset_current_unknown_and_failure(tmp_path):
    original = example_path('dna').read_bytes()
    with pytest.raises(ValueError):
        copy_example('dna', example_path('dna'))
    current = tmp_path/'current.sgene'
    current.write_text('KEEP')
    with pytest.raises(ValueError):
        copy_example('dna', current, current)
    with pytest.raises(ValueError):
        copy_example('../private', tmp_path/'anything')
    with pytest.raises(OSError):
        copy_example('dna', tmp_path/'missing'/'anything')
    assert current.read_text(encoding="utf-8") == 'KEEP'
    assert example_path('dna').read_bytes() == original


def test_example_ui_cancel_and_safe_open(window, monkeypatch, tmp_path):
    monkeypatch.setattr(QFileDialog, 'getSaveFileName', lambda *a: ('', ''))
    window._on_help_example('dna')
    assert window._record is None
    dest = tmp_path/'local-copy.sgene'
    monkeypatch.setattr(QFileDialog, 'getSaveFileName', lambda *a: (str(dest), ''))
    window._on_help_example('dna')
    assert window._current_file == str(dest)
    assert not window._is_modified()


def test_new_sample_tab_preserves_dirty_project_and_retains_sample_copy(window, monkeypatch, tmp_path):
    assert window._open_file(str(example_path('dna')))
    window._record.seq = Seq('A' + str(window._record.seq)[1:])
    window._saved_sequence = 'different'
    assert window._is_modified()
    original = window._record
    dest = tmp_path/'rna.sgene'
    monkeypatch.setattr(QFileDialog, 'getSaveFileName', lambda *a: (str(dest), ''))
    monkeypatch.setattr(QMessageBox, 'question', lambda *a, **k: QMessageBox.StandardButton.Cancel)
    window._on_help_example('rna')
    assert window._fish_workspace_mode and len(window._sessions) == 2
    window._document_tabs.setCurrentIndex(0)
    assert window._record is original and window._is_modified()
    assert dest.exists()


def test_help_context_and_preview_are_readonly(window, monkeypatch):
    assert window._open_file(str(example_path('dna')))
    state = (window._current_file, window._project_state, window._design_workspace,
             deepcopy(window._record), window._is_modified())
    original_exec = HelpDialog.exec
    topics = []
    def close_help(dialog):
        topics.append(dialog.topics.currentData())
        QTimer.singleShot(0, dialog.reject)
        return original_exec(dialog)
    monkeypatch.setattr(HelpDialog, 'exec', close_help)
    window._sequence_search_bar._help.click()
    tm = TmConditionsDialog(TmConditions(), window)
    tm.help_requested.connect(lambda: window._show_help('tm', parent=tm))
    tm._help.click()
    window._show_help('overview')
    assert topics == ['search', 'tm', 'overview']
    assert (window._current_file, window._project_state, window._design_workspace, window._is_modified()) == (state[0],state[1],state[2],state[4])
    assert window._record.features == state[3].features
    assert window._record.seq == state[3].seq
    tm.deleteLater()


def test_fish_help_does_not_change_target_or_trigger_worker(window, monkeypatch):
    assert window._open_file(str(example_path('rna')))
    before = window._design_workspace
    topics = []
    monkeypatch.setattr(window, '_show_help', lambda topic, **kwargs: topics.append((topic,kwargs['parent'])))
    window._on_fish_design()
    dialog = window._fish_design_dialog
    dialog._help_button.click()
    assert topics == [('fish', dialog)]
    assert dialog._worker is None
    assert window._design_workspace == before and not window._is_modified()
    dialog.close()


def test_diagnostics_allowlist_and_unrecognized_error_drops_private_strings(monkeypatch):
    monkeypatch.setenv('SECRET_TOKEN', 'PRIVATE_TOKEN_9681')
    summary = diagnostic_summary('/Users/secret/ATCGPRIVATE')
    assert summary['error_category'] == 'none'
    assert summary['user_description'] == ''
    text = json.dumps(summary)
    for private in ('PRIVATE_TOKEN_9681', '/Users/', 'ATCGPRIVATE', 'hostname', 'traceback', 'history', 'sequence'):
        assert private not in text
    assert set(summary) == {'schema','application','environment','error_category','user_description','collection'}
    assert len(diagnostic_summary(description='x'*5000)['user_description']) == 4000


def test_feedback_preview_save_copy_cancel_and_current_file_guard(window, tmp_path, monkeypatch):
    assert window._open_file(str(example_path('dna')))
    dialog = FeedbackDialog(window, current_file=window._current_file)
    assert dialog.preview.isReadOnly()
    assert str(window._record.seq) not in dialog.preview.toPlainText()
    assert window._record.name not in dialog.preview.toPlainText()
    assert window._current_file not in dialog.preview.toPlainText()
    dialog.description.setPlainText('重现：打开帮助后关闭。')
    dialog.category.setCurrentIndex(dialog.category.findData('map_export_failed'))
    expected = dialog.preview.toPlainText()
    dialog.copy()
    assert QApplication.clipboard().text() == expected
    dest = tmp_path/'反馈.json'
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:(str(dest),''))
    dialog.save()
    assert dest.read_text(encoding="utf-8") == expected
    assert json.loads(expected)['error_category'] == 'map_export_failed'
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:('', ''))
    dialog.save()
    original = Path(window._current_file).read_bytes()
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:(window._current_file,''))
    warned = []
    monkeypatch.setattr(QMessageBox,'warning',lambda *a:warned.append(a[1]))
    dialog.save()
    assert warned and Path(window._current_file).read_bytes() == original
    assert not window._is_modified()
    dialog.close()
    dialog.deleteLater()


def test_registered_error_keeps_raw_exception_out(window, monkeypatch, tmp_path):
    monkeypatch.setattr(QMessageBox, 'warning', lambda *a: None)
    assert not window._open_file(str(tmp_path/'PRIVATE_PATH_ATCG.gb'))
    assert window._last_feedback_error == 'document_open_failed'
    assert 'PRIVATE_PATH_ATCG' not in json.dumps(diagnostic_summary(window._last_feedback_error))
    assert window._open_file(str(example_path('dna')))
    assert not window._save_to_path(str(tmp_path/'missing'/'PRIVATE_SAVE.sgene'))
    assert window._last_feedback_error == 'document_save_failed'


def test_atomic_diagnostic_write_failure(tmp_path):
    with pytest.raises(OSError):
        save_summary(tmp_path/'missing'/'feedback.json','{}')
    target = tmp_path/'feedback.json'
    save_summary(target,'{"ok":true}')
    assert json.loads(target.read_text(encoding="utf-8"))['ok']


def test_output_defaults_avoid_finder_root_and_use_current_document(tmp_path, monkeypatch, window):
    from sproutgene.ui.help_center import default_output_path
    monkeypatch.chdir('/')
    assert Path(default_output_path('sample.sgene')).is_absolute()
    assert Path(default_output_path('sample.sgene')).parent != Path('/')
    current = tmp_path/'project.sgene'
    assert default_output_path('sample.sgene', current) == str(tmp_path/'sample.sgene')
    window._current_file = str(current)
    seen=[]
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:(seen.append(a[2]) or '', ''))
    window._on_help_example('dna')
    dialog=FeedbackDialog(window,current_file=str(current))
    dialog.save()
    assert seen == [str(tmp_path/'SproutGene-example-dna.sgene'),str(tmp_path/'SproutGene-feedback.json')]
    dialog.close();dialog.deleteLater()


def test_open_rna_workspace_replaces_old_dna_search_status(window):
    assert window._open_file(str(example_path('dna')))
    window._on_sequence_search_requested('GAATTC',True)
    assert '目的片段命中' in window._status_bar.currentMessage()
    assert window._open_file(str(example_path('rna')))
    assert 'RNA-FISH 工作区' in window._status_bar.currentMessage()
    assert '目的片段命中' not in window._status_bar.currentMessage()
    assert window._sequence_search_result is None
    assert not window._is_modified()
