"""Desktop design tools on synthetic fixtures. No network or personal settings."""
from random import Random

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from PySide6.QtWidgets import QApplication
import pytest

from sproutgene.core.sgene_format import export_sgene
from sproutgene.ui.main_window import MainWindow, PlasmidSelection
from tests.test_primer3_ui import settle


@pytest.fixture
def design_window(tmp_path, stable_qapplication):
    seq = "".join(Random(20261224).choices("ACGT", k=1000))
    record = SeqRecord(Seq(seq), id="design", name="design",
                       annotations={"molecule_type": "DNA", "topology": "circular"})
    for name in ("a", "b"):
        export_sgene(record, tmp_path / (name + ".sgene"))
    w = MainWindow()
    assert w._open_file(str(tmp_path / "a.sgene"))
    yield w
    w.hide()
    w._selection_info_bar.cancel_tasks()
    settle(stable_qapplication, lambda: not w._has_running_primer3_tasks())
    w.close()
    w.deleteLater()
    stable_qapplication.processEvents()


def test_modeless_binding(design_window, tmp_path):
    w = design_window
    a = w._active_session
    d = w._on_primer()
    assert d is w._on_primer() and d.isVisible()
    assert not QApplication.activeModalWidget()
    d._run()
    assert w._open_file(str(tmp_path / "b.sgene"))
    settle(QApplication.instance(), lambda: not d.running)
    d._result_table.selectRow(0)
    assert d._copy_btn.isEnabled() and not d._backfill_btn.isEnabled()
    d._on_backfill()
    assert not w._design_workspace.primers
    w._activate_document(a)
    assert d._backfill_btn.isEnabled()
    d._on_backfill()
    d._on_backfill()
    assert d.isVisible() and len(w._design_workspace.primers) == 2
    w._on_undo()
    assert not w._design_workspace.primers
    d._result_table.selectRow(1)
    w._replace_sequence_range(0, 3, "CCC")
    d._on_backfill()
    assert not w._design_workspace.primers
    d.close()
    assert not w._tools


def test_selection_reuse(design_window):
    w = design_window
    d = w._on_track_region_selected(10, 300)
    w._seq_view.set_selection(900, 1070)
    assert w._on_track_region_selected(900, 1070) is d
    assert d._source_context["source_ranges"] == [[10, 300]]
    d._use_selection.click()
    assert d._source_context["source_ranges"] == [[900, 1000], [0, 70]]
    assert not d._can_backfill()


def test_feature_colors_preserve_state(design_window, tmp_path):
    from sproutgene.ui.viewer_style import feature_color
    from sproutgene.ui.feature_dialog import EditFeatureDialog
    from sproutgene.io import load, save
    w = design_window
    seq = str(w._record.seq)
    selection = PlasmidSelection(980, 1030, 1000, seq)
    f = w._add_plasmid_selection_feature(selection, "mark", "gene", -1, color="#11abff")
    f.qualifiers["note"] = ["keep", "color: #327855"]
    w._active_session.analysis_results["gel"] = ("lane",)
    w._set_selected_feature(f)
    w._seq_view.set_selection(10, 70)
    version = w._project_state
    form = EditFeatureDialog(f, len(seq))
    form._color.choose("#3355cc")
    assert w._edit_feature(f, **form.feature_spec())
    edited = w._selected_feature
    assert w._project_state is version
    assert w._seq_view._selection == (10, 70)
    assert w._feature_browser.model.rows[0][-1] == "#3355cc"
    assert feature_color(edited) == "#3355cc" and f.qualifiers["sg_color"] == ["#11ABFF"]
    assert edited.location == f.location and edited.qualifiers["note"] == f.qualifiers["note"]
    for suffix in ("gb", "sgene"):
        path = tmp_path / ("edited." + suffix)
        save(w._record, str(path))
        assert feature_color(load(str(path)).features[0]) == "#3355cc"
    assert not w._change_feature_color(edited, "#3355cc")
    w._on_undo()
    assert w._selected_feature is f and feature_color(f) == "#11abff"
    w._on_redo()
    assert w._change_feature_color(edited, None)
    assert feature_color(w._selected_feature) == "#327855"
    assert w._active_session.analysis_results["gel"] == ("lane",)
    with pytest.raises(ValueError):
        w._change_feature_color(w._selected_feature, "#aa112233")
    form.deleteLater()


def test_design_flanks(design_window, tmp_path, monkeypatch):
    w = design_window
    seq = str(w._record.seq)
    w._seq_view.set_selection(200, 800)
    d = w._on_flanking()
    d._control.setPlainText(seq[:200]+seq[800:])
    assert not d.isModal() and d._window.target == (200, 600)
    assert d._product_min.value() == 636 and d._product_max.value() == 1000
    d._run()
    settle(QApplication.instance(), lambda: not d.running)
    assert len(d._rows) == 3, d._status.text()
    for row, candidate in zip(d._rows, d._candidates):
        product, f, r = candidate.locations
        assert f[0][1] <= 200 and r[0][0] >= 800
        assert candidate.details[-1] == f"{row.size-600} bp"
        assert candidate.mapped
    d._result_table.selectRow(0)
    assert w._plasmid_view._primer_preview and not w._is_modified()
    assert d._rows[0].size == 751
    d._write_rows(tmp_path/"flanks.csv", d._rows)
    assert "151 bp" in (tmp_path/"flanks.csv").read_text(encoding="utf-8")
    d._simulate.click()
    sim = next(t for t in w._tools.values() if t is not d)
    settle(QApplication.instance(), lambda: sim._worker._ui_completed)
    assert sim._report.primers == (d._rows[0].forward, d._rows[0].reverse)
    assert len(sim._report.products[0].sequence) == 751
    from PySide6.QtWidgets import QFileDialog
    source = w._active_session
    protected = tmp_path / "b.sgene"
    before = protected.read_bytes()
    assert w._open_file(str(protected))
    w._activate_document(source)
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a: (str(protected), ""))
    sim._save(False)
    assert "正在使用" in sim._status.text() and protected.read_bytes() == before
    sim._primer_f_input.setText("ACGT")
    d._simulate.click()
    fresh = next(t for t in w._tools.values() if t not in (d, sim))
    settle(QApplication.instance(), lambda: fresh._worker._ui_completed)
    assert fresh._report.primers[0] == d._rows[0].forward
    assert sim._primer_f_input.text() == "ACGT"
    fresh.reject()
    sim.reject()
    assert d._backfill_btn.isEnabled()
    d._on_backfill()
    assert len(w._design_workspace.primers) == 2
    assert len(w._record.features[-1].location) == 751
    assert w._primer_provenance()
    w._on_undo()
    assert not w._design_workspace.primers


@pytest.mark.parametrize("offset", [500, 150])
def test_circular_flanks(design_window, offset):
    w = design_window
    seq = str(w._record.seq)
    w._replace_sequence_range(0, len(seq), seq[offset:]+seq[:offset])
    start = (200 - offset) % 1000
    w._seq_view.set_selection(start, start+600)
    d = w._on_flanking()
    d._run()
    settle(QApplication.instance(), lambda: not d.running)
    d._result_table.selectRow(0)
    assert d._rows[0].size == 751
    assert d._backfill_btn.isEnabled() == (offset == 500)
    d._on_backfill()
    if offset == 500:
        assert len(w._record.features[-1].location.parts) == 2
    else:
        assert not w._design_workspace.primers


def test_window_bounds():
    from sproutgene.core.flanking_pcr import FlankWindow
    from sproutgene.core.primer3_protocol import build_design_request
    selection = PlasmidSelection(50, 250, 300, "A"*300)
    assert FlankWindow.build(selection, "circular", 200).target == (50, 200)
    for a, b, topology in [(0, 300, "circular"), (10, 100, "linear"), (220, 310, "linear")]:
        with pytest.raises(ValueError):
            FlankWindow.build(PlasmidSelection(a, b, 300, "A"*300), topology, 200)
    with pytest.raises(ValueError):
        build_design_request("A"*300, target=(50, 200), product_max=210)


def test_utility_windows_and_nested_pages(design_window):
    w = design_window
    assert w._open_file("test_plasmid.gb")
    for action in (w._on_gibson, w._on_golden_gate, w._on_ligation,
                   w._on_codon_optimize, w._on_pcr, w._on_gel, w._on_alignment,
                   w._on_multiple_alignment, w._on_llm_design, w._show_help,
                   w._on_feedback, w._on_about, w._on_tm_conditions,
                   w._enzyme_panel._manage_groups_dialog, w._on_primer3_engine_settings):
        d = action()
        assert d.isVisible() and d is action() and not d.isModal()
        assert not QApplication.activeModalWidget()
        w._seq_view.set_selection(3, 6)
        assert w._current_dna_selection().length == 3
        if action in (w._on_pcr, w._on_gibson, w._on_codon_optimize):
            nested = d._help()
            assert nested.isVisible() and not QApplication.activeModalWidget()
            nested.close()
        if action == w._on_about:
            for nested in (d._show_application_terms(), d._show_notices()):
                assert nested.isVisible() and not QApplication.activeModalWidget()
                nested.close()
        d.close()
        QApplication.processEvents()
    assert not w._tools and not w._is_modified()


def test_utility_guards_and_draft(design_window, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMessageBox
    from PySide6.QtTest import QTest
    from sproutgene.ui.tool_windows import has_drafts
    w = design_window
    a = w._active_session
    pcr = w._on_pcr()
    QTest.keyClicks(pcr._primer_f_input, "TCG")
    assert has_drafts(w)
    w.show()
    monkeypatch.setattr(QMessageBox, "question", lambda *a: QMessageBox.StandardButton.Cancel)
    assert not w.close() and pcr.isVisible()
    alignment = w._on_alignment()
    assert w._open_file(str(tmp_path / "b.sgene"))
    alignment.reference_coordinate_selected.emit(5)
    assert w._current_dna_selection() is None
    w._activate_document(a)
    alignment.reference_coordinate_selected.emit(5)
    assert w._current_dna_selection().start == 5
    pcr.reject()
    alignment.reject()


def test_busy_tool_prevents_move_close_and_quit(design_window):
    import threading
    from PySide6.QtCore import QThread
    from sproutgene.ui.tool_windows import busy_tools
    w = design_window
    d = w._on_alignment()
    gate = threading.Event()

    class Held(QThread):
        def run(self):
            gate.wait(10)
    thread = Held(d)
    thread.start()
    try:
        with pytest.raises(ValueError, match="工具任务"):
            w._window_group.move_current(w)
        assert not w.close()
        assert not w._window_group.quit_all()
        assert busy_tools(w)
    finally:
        gate.set()
        assert thread.wait(3000)
    d.reject()


def test_control_multi_products_do_not_backfill(design_window):
    from sproutgene.core.flanking_pcr import FlankWindow, verify_candidates
    from sproutgene.core.primer3_service import build_design_request, design
    from sproutgene.core.tasks import CancellationToken
    seq = str(design_window._record.seq)
    s = PlasmidSelection(200, 800, 2000, seq*2)
    window = FlankWindow.build(s, "linear", 200)
    request = build_design_request(window.template, product_min=636, product_max=1000,
                                   target=window.target)
    _, rows = verify_candidates(window, design(request), None, CancellationToken(), lambda _: None)
    assert rows and all(row.mapped is None and "需核对" in row.details[3] for row in rows)


def test_filtered_color_change_and_export(design_window, tmp_path, monkeypatch):
    from PySide6.QtCore import Qt
    from sproutgene.ui.map_export import export_map, MapExportOptions
    w = design_window
    seq = str(w._record.seq)
    for name, start, end in (("same", 20, 60), ("other", 100, 180), ("same", 400, 820)):
        w._add_plasmid_selection_feature(PlasmidSelection(start, end, len(seq), seq), name, "gene", 1)
    browser = w._feature_browser
    browser.search.setText("same")
    browser.table.sortByColumn(3, Qt.SortOrder.DescendingOrder)
    assert browser.proxy.rowCount() == 2
    selected = []
    monkeypatch.setattr(w, "_show_feature_context_menu", lambda obj, pos: selected.append(obj))
    w._table_feature_menu(browser.table.visualRect(browser.proxy.index(0, 0)).center())
    assert selected[0] is w._record.features[2]
    before = w._feature_signature(w._record.features, ignore_color=True)
    assert w._change_feature_color(selected[0], "#27BE89")
    assert w._feature_signature(w._record.features, ignore_color=True) == before
    assert "sg_color" not in w._record.features[0].qualifiers
    assert browser.search.text() == "same" and browser.proxy.rowCount() == 2
    path = tmp_path / "colored.svg"
    export_map(w._plasmid_view, path, MapExportOptions("svg"))
    assert "#27be89" in path.read_text(encoding="utf-8").lower()


def test_flank_controls_reachable_on_small_desktop(design_window, stable_qapplication):
    w = design_window
    w._seq_view.set_selection(200, 800)
    dialog = w._on_flanking()
    dialog.resize(540, 340)
    stable_qapplication.processEvents()
    area = dialog._form_scroll
    assert area.horizontalScrollBar().maximum() > 0
    assert area.verticalScrollBar().maximum() > 0
    for control in (dialog._run_btn, dialog._backfill_btn, dialog._width):
        area.ensureWidgetVisible(control)
        stable_qapplication.processEvents()
        assert area.viewport().rect().contains(control.mapTo(area.viewport(), control.rect().center()))
    dialog.reject()
