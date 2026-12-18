"""Type IIS complete-digest Golden Gate schemes and independent documents."""
import time

import pytest
from Bio.Restriction import BsaI, BbsI, BsmBI
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from PySide6.QtWidgets import QApplication, QFileDialog

from sproutgene.core.assembly_job import run_isolated
from sproutgene.core.assembly_results import (
    AssemblyParameters, PROVENANCE_KEY, fragment_from_record, manual_fragment,
    product_document, provenance_summary, save_product, simulate_assembly,
)
from sproutgene.core.sgene_format import import_sgene
from sproutgene.core.tasks import CancellationToken, TaskCancelled
from sproutgene.ui.assembly_dialog import AssemblyDialog
from sproutgene.ui.assembly_result_dialog import AssemblyResultDialog


def molecule(enzyme, left, right, payload):
    spacer = 'A' * (enzyme.fst5 - len(enzyme.site))
    return 'CCC' + enzyme.site + spacer + left + payload + right + spacer + str(Seq(enzyme.site).reverse_complement()) + 'CCC'


def inputs(enzyme=BsaI):
    return (molecule(enzyme, 'AAAA', 'GGGG', 'ATGCATGC'),
            molecule(enzyme, 'GGGG', 'AAAA', 'CCGTCCGT'))


def params(enzyme='BsaI', topology='circular', **kw):
    return AssemblyParameters(mode='golden_gate', enzyme_name=enzyme, topology=topology,
                              all_orders=False, allow_reverse=False, **kw)


def report(enzyme=BsaI, topology='circular'):
    a, b = inputs(enzyme)
    return simulate_assembly([manual_fragment(a, 1), manual_fragment(b, 2)],
                             params(str(enzyme), topology))


@pytest.fixture(scope='module')
def app():
    return QApplication.instance() or QApplication([])


@pytest.mark.parametrize('enzyme', [BsaI, BbsI, BsmBI])
@pytest.mark.parametrize('topology,expected_length', [('linear', 28), ('circular', 24)])
def test_real_directional_type_iis_cuts_and_product(enzyme, topology, expected_length):
    result = report(enzyme, topology)
    assert len(result['products']) == 1
    assert all(len(d['recognition_sites0']) == 2 and len(d['cut_coordinates']) == 2
               and d['eligible_piece_indices'] == [1] for d in result['digestion'])
    p = result['products'][0]
    assert len(p['sequence']) == expected_length
    assert p['topology'] == topology
    assert all(j['right_end'][0] == "5'" and j['left_end'][0] == "5'"
               for j in p['junctions'])
    assert all(j['right_end'][1] == str(Seq(j['left_end'][1]).reverse_complement())
               for j in p['junctions'])
    assert not enzyme.search(Seq(p['sequence']), linear=topology == 'linear')
    rec, _, _ = product_document(result, 0)
    assert '一致' in provenance_summary(rec)


def test_circular_input_is_really_digested_and_linear_alternative_exists():
    a, b = inputs()
    f = [manual_fragment(a, 1, topology='circular'), manual_fragment(b, 2)]
    result = simulate_assembly(f, params())
    assert result['digestion'][0]['total_digest_pieces'] == 2
    assert result['digestion'][0]['eligible_piece_indices'] == [0, 1]
    assert len(result['products']) == 1
    assert result['products'][0]['route'][0]['cut_piece_index'] in (0, 1)
    assert '一致' in provenance_summary(product_document(result, 0)[0])


def test_circular_origin_spanning_recognition_site_is_directional():
    a, b = inputs()
    rotated = a[5:] + a[:5]
    result = simulate_assembly([manual_fragment(rotated, 1, topology='circular'),
                                manual_fragment(b, 2)], params())
    sites = result['digestion'][0]['recognition_sites']
    assert len(result['products']) == 1
    assert sorted(site['direction'] for site in sites) == [-1, 1]
    assert any(site['start0'] + len(BsaI.site) > len(rotated) for site in sites)
    assert all(site['effective_cut'] for site in sites)


def test_internal_site_splits_intended_insert_and_is_explained():
    a = molecule(BsaI, 'AAAA', 'GGGG', 'ATGCGGTCTCATGCATGC')
    b = inputs()[1]
    result = simulate_assembly([manual_fragment(a, 1), manual_fragment(b, 2)], params())
    assert not result['products']
    assert result['digestion'][0]['extra_internal_sites'] == 1
    assert result['digestion'][0]['eligible_piece_indices'] == [1, 2]
    assert '内部位点' in result['message']


def test_no_cut_bounded_piece_is_not_used_as_blunt_natural_end():
    a, _ = inputs()
    result = simulate_assembly([manual_fragment(a, 1), manual_fragment('ACGTACGT', 2)], params())
    assert not result['products']
    assert result['digestion'][1]['eligible_piece_indices'] == []
    assert '没有两端' in result['message']


def test_recognition_motif_on_single_stranded_end_is_not_an_effective_cut():
    a, b = inputs()
    template = manual_fragment('GGTCTC' + a, 1, left_type="5'", left='GGTC')
    result = simulate_assembly([template, manual_fragment(b, 2)], params())
    sites = result['digestion'][0]['recognition_sites']
    assert [s['effective_cut'] for s in sites] == [False, True, True]
    assert len(result['digestion'][0]['cut_coordinates']) == 2
    assert len(result['products']) == 1


def test_incompatible_ends_do_not_form_product():
    a = inputs()[0]
    b = molecule(BsaI, 'CCCC', 'GGGG', 'CCGTCCGT')
    result = simulate_assembly([manual_fragment(a, 1), manual_fragment(b, 2)], params())
    assert not result['products']
    assert '突出端' in result['message']


def test_reverse_path_and_repeated_overhangs_remain_distinct():
    a = inputs()[0]
    b = molecule(BsaI, 'TTTT', 'GGGG', 'CCGTCCGT')
    options = AssemblyParameters(mode='golden_gate', topology='linear', all_orders=True, allow_reverse=True)
    result = simulate_assembly([manual_fragment(a, 1), manual_fragment(b, 2)], options)
    assert len(result['products']) >= 2
    assert any(any(r['direction'] == -1 for r in p['route']) for p in result['products'])
    assert all('一致' in provenance_summary(product_document(result, i)[0])
               for i in range(len(result['products'])))
    limited = simulate_assembly([manual_fragment(a, 1), manual_fragment(b, 2)],
                                params(topology='linear'))
    assert not limited['products']


def test_full_feature_migrates_cutaway_and_partial_are_omitted():
    a, b = inputs()
    rec = SeqRecord(Seq(a), id='source', name='中文载体', annotations={'topology': 'linear'},
                    features=[SeqFeature(FeatureLocation(15, 20, strand=-1), type='CDS',
                                         qualifiers={'label': ['内段中文']}),
                              SeqFeature(FeatureLocation(0, 6), type='misc_feature',
                                         qualifiers={'label': ['切除']}),
                              SeqFeature(FeatureLocation(15, 27), type='misc_feature',
                                         qualifiers={'label': ['部分保留']})])
    result = simulate_assembly([fragment_from_record(rec, 1), manual_fragment(b, 2)], params())
    p = result['products'][0]
    assert [a['status'] for a in p['annotation_audit']] == ['preserved', 'omitted', 'omitted']
    opened, _, _ = product_document(result, 0)
    assert len(opened.features) == 1
    assert opened.features[0].location.strand == -1
    assert opened.features[0].qualifiers['label'] == ['内段中文']
    assert str(rec.seq) == a and len(rec.features) == 3


def test_independent_save_reopen_edit_and_tamper_detection(tmp_path):
    result = report()
    path = tmp_path / 'golden.sgene'
    saved = save_product(result, 0, path)
    opened = import_sgene(path)
    assert str(opened.seq) == str(saved.seq)
    assert opened.annotations[PROVENANCE_KEY]['parameters']['enzyme_name'] == 'BsaI'
    assert '一致' in provenance_summary(opened)
    opened.annotations[PROVENANCE_KEY]['product']['route'][0]['cut_piece_index'] = 99
    assert '无效' in provenance_summary(opened)
    opened = import_sgene(path)
    opened.annotations[PROVENANCE_KEY]['digestion'][0]['recognition_sites'][0]['direction'] = -1
    assert '无效' in provenance_summary(opened)
    again = import_sgene(path)
    again.seq = Seq('C' + str(again.seq)[1:])
    assert '历史' in provenance_summary(again)


def test_source_file_cannot_be_overwritten(tmp_path):
    a, b = inputs()
    path = tmp_path / 'source.sgene'
    path.write_text('original')
    rec = SeqRecord(Seq(a), id='source', name='source', annotations={'topology': 'linear'})
    result = simulate_assembly([fragment_from_record(rec, 1, source_file=str(path)), manual_fragment(b, 2)], params())
    with pytest.raises(ValueError, match='来源'):
        save_product(result, 0, path)
    assert path.read_text() == 'original'


def test_resource_limit_and_cancellation_return_no_partial_result():
    a, b = inputs()
    fragments = [manual_fragment(a, 1), manual_fragment(b, 2)]
    with pytest.raises(ValueError, match='没有交付截断'):
        simulate_assembly(fragments, AssemblyParameters(mode='golden_gate', topology='linear',
                           all_orders=True, allow_reverse=True, max_schemes=1))
    token = CancellationToken()
    token.cancel()
    with pytest.raises(TaskCancelled):
        run_isolated(fragments, params(), token)
    with pytest.raises(ValueError, match='上限'):
        run_isolated(fragments, params(), timeout=0)


def test_ui_scheme_selection_invalidation_failure_and_save(app, tmp_path, monkeypatch):
    a, b = inputs()
    dialog = AssemblyDialog(mode='golden_gate')
    assert isinstance(dialog, AssemblyResultDialog)
    dialog._seq_input.setPlainText(a + '\n\n' + b)
    dialog._all_orders.setChecked(True)
    dialog._reverse.setChecked(True)
    dialog._topology.setCurrentIndex(1)
    dialog._run()
    assert dialog._model.rowCount() > 1
    dialog._products.setCurrentIndex(dialog._model.index(1))
    assert dialog._selected_index == 1
    assert dialog._report['products'][1]['sequence'] in dialog._result_view.toPlainText().replace('\n', '')
    assert 'Type IIS 来源审计' in dialog._result_view.toPlainText()
    path = tmp_path / 'selected.sgene'
    monkeypatch.setattr(QFileDialog, 'getSaveFileName', lambda *args: (str(path), ''))
    dialog._save(False)
    assert path.exists()
    assert import_sgene(path).annotations[PROVENANCE_KEY]['selected_index0'] == 1
    dialog._enzyme_combo.setCurrentText('BbsI')
    assert dialog._report is None and not dialog._save_button.isEnabled()
    dialog._run()
    assert dialog._model.rowCount() == 0
    assert '未得到产物' in dialog._result_view.toPlainText()
    dialog.reject()


def test_ui_worker_completion_and_close_cancel(app):
    a, b = inputs()
    dialog = AssemblyResultDialog(mode='golden_gate')
    dialog._seq_input.setPlainText(a + '\n\n' + b)
    dialog._start()
    until = time.monotonic() + 5
    while dialog._worker.isRunning() and time.monotonic() < until:
        app.processEvents()
        time.sleep(.01)
    app.processEvents()
    assert dialog._report and dialog._save_button.isEnabled()
    dialog.reject()
    dialog = AssemblyResultDialog(mode='golden_gate')
    dialog._seq_input.setPlainText(a + '\n\n' + b)
    dialog._start()
    dialog.reject()
    until = time.monotonic() + 5
    while dialog._worker.isRunning() and time.monotonic() < until:
        app.processEvents()
        time.sleep(.01)
    app.processEvents()
    assert dialog._closing and dialog._report is None


def test_main_window_saved_product_reopens_for_edit_and_analysis(app, tmp_path):
    from sproutgene.ui.main_window import MainWindow
    from sproutgene.core.sgene_format import export_sgene
    path = tmp_path / 'product.sgene'
    save_product(report(), 0, path)
    window = MainWindow()
    assert window._open_file(str(path))
    assert 'golden_gate 来源' in window._info_view.toPlainText()
    assert window._sequence_search_action.isEnabled()
    original = str(window._record.seq)
    assert window._replace_sequence_range(0, 1, 'C')
    assert window._is_modified()
    window._undo_stack.undo()
    assert str(window._record.seq) == original
    export_sgene(window._record, str(tmp_path / 'reopened.sgene'),
                 project=window._project_state, design_workspace=window._design_workspace)
    assert '一致' in provenance_summary(import_sgene(tmp_path / 'reopened.sgene'))
    window.close()
