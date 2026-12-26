"""G3 gel linkage: provenance, co-migration, UI flow and export."""
from dataclasses import replace

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Restriction import EcoRI
from PySide6.QtGui import QImage
from PySide6.QtWidgets import QMessageBox, QFileDialog

from sproutgene.core.enzymes import Fragment
from sproutgene.core.gel_results import (
    GelBand, GelLane, GelSource, manual_lane, pcr_lane, digest_lane,
)
from sproutgene.core.pcr_results import (
    PCRParameters, PCRTemplate, PCRReport, PCRProduct, PrimerBinding,
)
from sproutgene.ui.gel_dialog import GelDialog, render_gel, band_group_label
from sproutgene.ui.pcr_dialog import PCRDialog
from sproutgene.ui.main_window import MainWindow


def _report(products=3):
    template = PCRTemplate('ACGT' * 30, 'linear', name='合成模板',
                           source_file='/tmp/source.sgene', project_id='project-A', version_id='v1')
    forward = PrimerBinding('F', 'ACGTACGTACGT', 1, 5, 12, '')
    reverse = PrimerBinding('R', 'TGCATGCATGCA', -1, 45, 12, '')
    rows = tuple(PCRProduct(f'PCR-{i+1}', 'A' * length, forward, reverse, 5, length)
                 for i, length in enumerate((110, 110, 180)[:products]))
    return PCRReport(template, ('ACGTACGTACGT', 'TGCATGCATGCA'), PCRParameters(10),
                     (forward, reverse), rows, '计算完成' if rows else '无产物')


def _fragments():
    return [Fragment(0, 120, 120, 'A'*20, 50, full_seq='A'*120,
                     right_enzyme='EcoRI'),
            Fragment(120, 240, 120, 'C'*20, 50, full_seq='C'*120,
                     left_enzyme='EcoRI')]


def test_manual_lane_accepts_multiple_lengths_and_rejects_bad_values():
    lane = manual_lane('样品 A', '100, 250\n500 1000')
    assert [b.size_bp for b in lane.bands] == [100, 250, 500, 1000]
    assert all(b.source.kind == 'manual' for b in lane.bands)
    for text in ('', '0', '-10', '100, bad', '20000001'):
        with pytest.raises(ValueError):
            manual_lane('样品', text)


def test_pcr_all_selected_and_empty_keep_snapshot_details():
    report = _report()
    lane = pcr_lane(report, range(len(report.products)))
    assert [b.size_bp for b in lane.bands] == [110, 110, 180]
    assert lane.bands[0].source.project_id == 'project-A'
    assert lane.bands[0].source.version_id == 'v1'
    assert '10 nt' in ' '.join(lane.bands[0].source.conditions)
    assert 'ACGTACGTACGT' in ' '.join(lane.bands[0].source.conditions)
    assert len(pcr_lane(report, (1,)).bands) == 1
    with pytest.raises(ValueError, match='没有可导入'):
        pcr_lane(_report(0), ())
    with pytest.raises(ValueError, match='索引'):
        pcr_lane(report, (0, 0))


def test_digest_all_selected_uncut_and_project_snapshot():
    fragments = _fragments()
    kwargs = dict(enzymes=[('EcoRI', [121])], topology='linear', template_length=240,
                  template_name='旧项目', project_id='A', version_id='v1', source_file='/tmp/a.sgene')
    lane = digest_lane(fragments, (0, 1), **kwargs)
    assert [b.size_bp for b in lane.bands] == [120, 120]
    assert 'EcoRI=[121]' in ' '.join(lane.bands[0].source.conditions)
    assert len(digest_lane(fragments, (1,), **kwargs).bands) == 1
    fragments[0].length = 999
    assert lane.bands[0].size_bp == 120  # imported value is frozen
    assert lane.bands[0].source.project_id == 'A'
    with pytest.raises(ValueError, match='没有勾选'):
        digest_lane(fragments, (), **kwargs)
    linear = digest_lane([], (), **replace_kwargs(kwargs, enzymes=[('EcoRI', [])]))
    assert linear.bands[0].size_bp == 240
    assert linear.bands[0].source.kind == 'digest_uncut_linear'
    with pytest.raises(ValueError, match='环状 DNA 未切开'):
        digest_lane([], (), **replace_kwargs(kwargs, topology='circular'))


def replace_kwargs(original, **changed):
    return {**original, **changed}


def test_dense_equal_size_bands_render_and_export_png(tmp_path, monkeypatch):
    lane = pcr_lane(_report(), (0, 1, 2))
    assert band_group_label(lane.bands[:2]) == '110 bp ×2'
    assert band_group_label((GelBand(220, 'a', GelSource('manual','a')),
                             GelBand(235, 'b', GelSource('manual','b')))) == '220–235×2'
    image = render_gel((lane,), 2)
    assert not image.isNull() and image.width() >= 1300
    dialog = GelDialog(initial_lanes=(lane,))
    try:
        assert dialog._lane_list.count() == 1
        detail = dialog._details.toPlainText()
        assert '同长度共 2 条' in detail and 'PCR-1' in detail and 'PCR-2' in detail
        target = tmp_path / 'gel.png'
        monkeypatch.setattr(QFileDialog, 'getSaveFileName', lambda *a, **k: (str(target), 'PNG'))
        dialog._export()
        actual = QImage(str(target))
        assert not actual.isNull() and actual.size() == image.size()
        dialog._lane_name.setText('手动')
        dialog._fragment_input.setText('220, 330')
        dialog._add_manual()
        assert dialog._lane_list.count() == 2
        dialog._move(-1)
        assert dialog._lanes[0].label == '手动'
        dialog._remove()
        assert dialog._lane_list.count() == 1
    finally:
        dialog.close()


def test_invalid_manual_entry_does_not_replace_existing_image(monkeypatch):
    lane = manual_lane('原泳道', '100 200')
    dialog = GelDialog(initial_lanes=(lane,))
    messages = []
    monkeypatch.setattr(QMessageBox, 'warning', lambda *args: messages.append(args[2]))
    try:
        dialog._fragment_input.setText('0')
        dialog._add_manual()
        assert len(dialog._lanes) == 1
        assert dialog._export_button.isEnabled()
        assert messages
    finally:
        dialog.close()


def test_pcr_dialog_direct_import_selected_all_and_invalidated(monkeypatch):
    opened = []
    show = GelDialog.show
    def watch(d):
        show(d)
        assert not d.isModal()
        opened.append(tuple(d._lanes))
    monkeypatch.setattr(GelDialog, "show", watch)
    dialog = PCRDialog(template_seq='ACGT'*30)
    try:
        dialog._apply_report(_report())
        assert dialog._selected_index is None
        dialog._products.setCurrentIndex(dialog._model.index(0))
        dialog._gel_selected_btn.click()
        dialog._gel_all_btn.click()
        assert [len(item[0].bands) for item in opened] == [1, 3]
        dialog._primer_f_input.setText('AAAA')
        assert not dialog._gel_all_btn.isEnabled()
        dialog._gel_all_btn.click()
        assert len(opened) == 2
        dialog._apply_report(_report(0))
        assert not dialog._gel_all_btn.isEnabled()
    finally:
        dialog.close()


def test_enzyme_panel_to_gel_and_project_switch(monkeypatch):
    opened = []
    show = GelDialog.show
    def watch(d):
        show(d)
        assert not d.isModal()
        opened.append(tuple(d._lanes))
    monkeypatch.setattr(GelDialog, "show", watch)
    messages = []
    monkeypatch.setattr(QMessageBox, 'information', lambda *args: messages.append(args[2]))
    window = MainWindow()
    try:
        sequence = 'AAGAATTCTTGAATTCGG'
        rec = SeqRecord(Seq(sequence), id='a', name='项目 A',
                        annotations={'topology': 'linear', 'molecule_type': 'DNA'})
        window._record = rec
        cuts = list(EcoRI.search(rec.seq, linear=True))
        window._enzyme_panel.set_enzyme_data([('EcoRI', cuts)], len(rec), sequence, circular=False)
        assert len(window._enzyme_panel.available_fragments()) == 3
        window._on_digest_gel(True)
        assert len(opened[-1][0].bands) == 3
        window._enzyme_panel._fragment_table.cellWidget(0, 0).setChecked(False)
        window._on_digest_gel(False)
        assert len(opened[-1][0].bands) == 2
        # Switching projects replaces panel data; old bands cannot be imported.
        rec2 = SeqRecord(Seq('ACGTACGTACGT'), id='b', name='项目 B',
                         annotations={'topology': 'circular', 'molecule_type': 'DNA'})
        window._record = rec2
        window._enzyme_panel.set_enzyme_data([('EcoRI', [])], len(rec2), str(rec2.seq), circular=True)
        window._enzyme_panel._checkboxes['EcoRI'].setChecked(True)
        window._on_digest_gel(True)
        assert len(opened) == 2
        assert any('环状 DNA 未切开' in msg for msg in messages)
    finally:
        window.close()
