"""Mac design tools on synthetic fixtures. No network or personal settings."""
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
