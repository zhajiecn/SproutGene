"""Check the rendered bars, not only the data model after a color change."""
import pytest
from tests.test_design_tools import design_window
from sproutgene.ui.main_window import PlasmidSelection
from sproutgene.ui.viewer_style import feature_color


@pytest.mark.parametrize("tab", [1, 2], ids=["sequence", "map"])
@pytest.mark.parametrize("strand", [1, -1])
def test_recolor_visible_bars(design_window, tab, strand):
    w = design_window
    view = w._seq_view
    view.set_bases_per_line(50)
    selection = PlasmidSelection(12, 177, len(w._record), str(w._record.seq))
    original = w._add_plasmid_selection_feature(selection, "label", "gene", strand, "#11ABFF")
    w._tab_widget.setCurrentIndex(tab)
    w._set_selected_feature(original)
    view.set_selection(21, 45)
    offset = view.verticalScrollBar().value()

    def check(expected):
        current = w._record.features[0]
        assert w._selected_feature is current
        assert feature_color(current) == expected
        assert w._feature_browser.model.rows[0][-1] == expected
        arcs = w._plasmid_view._feature_items_by_id[id(current)]
        assert {arc.brush().color().name() for arc in arcs} == {expected}
        assert view._selection == (21, 45) and view.verticalScrollBar().value() == offset
        bars = [item for group in view._annotation_items_by_feature_id.values() for item in group]
        assert len(bars) > 1
        assert {bar.brush().color().name() for bar in bars} == {expected}
        assert all(bar._feat is current and bar._selected for bar in bars)
        for tracks in view._tracks:
            for row in (*tracks.forward, *tracks.reverse):
                assert all(feat is current and color == expected for feat, _, color, *_ in row)

    check("#11abff")
    assert w._change_feature_color(original, "#DC626C")
    check("#dc626c")
    w._on_undo()
    check("#11abff")
    w._on_redo()
    check("#dc626c")
    assert w._change_feature_color(w._selected_feature, None)
    check(feature_color(w._selected_feature))


@pytest.mark.parametrize("fmt", ["png", "pdf"])
def test_recolor_map_output(design_window, tmp_path, fmt):
    from PySide6.QtCore import QSize
    from PySide6.QtGui import QImage
    from PySide6.QtPdf import QPdfDocument
    from sproutgene.ui.map_export import MapExportOptions, export_map

    w = design_window
    region = PlasmidSelection(40, 420, len(w._record), str(w._record.seq))
    feature = w._add_plasmid_selection_feature(region, "demo", "gene", 1, "#11ABFF")
    assert w._change_feature_color(feature, "#27BE89")
    path = tmp_path / ("改色." + fmt)
    export_map(w._plasmid_view, path, MapExportOptions(fmt, 1200, 200))
    if fmt == "pdf":
        pdf = QPdfDocument(None)
        assert pdf.load(str(path)) == QPdfDocument.Error.None_
        img = pdf.render(0, QSize(1200, 1200))
        pdf.close()
    else:
        img = QImage(str(path))
    assert not img.isNull()
    rgb = img.convertToFormat(QImage.Format.Format_RGBA8888)
    assert bytes(rgb.constBits()).count(bytes.fromhex("27be89ff")) > 50
