"""Desktop review regressions. Use Qt scene geometry, not pixel-perfect snapshots."""
from pathlib import Path

import pytest
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from PySide6.QtCore import QPointF
from PySide6.QtWidgets import QGraphicsSimpleTextItem
from sproutgene.ui.document_display import display_name
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.sequence_editor import SequenceViewer


@pytest.fixture
def window(stable_qapplication):
    w = MainWindow()
    w.resize(1600, 900)
    w.show()
    yield w
    w.close()
    w.deleteLater()


@pytest.mark.parametrize("width", [None, 60, 80, 100, 120, 130])
def test_row_geometry(width):
    v = SequenceViewer()
    v.resize(1500, 850)
    v.set_bases_per_line(width)
    v.set_sequence("ACGT" * 65 + "T")
    items = [x for x in v.scene().items() if isinstance(x, QGraphicsSimpleTextItem)]
    for item in items:
        if len(item.text()) < 10 or set(item.text()) - set("ACGT"):
            continue
        rect = item.sceneBoundingRect()
        assert abs(rect.width() - len(item.text()) * v._char_width) < 1
        for end in items:
            if end.text() in ("3′", "5′") and end.x() > rect.left():
                assert end.x() - rect.right() >= 4 or abs(end.y() - item.y()) > 5
    if width == 130:
        for label in ("130", "260", "261"):
            assert sum(t.text() == label for t in items) == 1
    for pos in (0, 3, 59, 129, 130, 259, 260):
        row, col = divmod(pos, v._bases_per_line)
        assert v._base_at(QPointF(v._sequence_x() + (col + .5) * v._char_width,
                                   row * v._block_height + 2)) == pos


def test_name_fallback_is_read_only():
    record = SeqRecord(Seq("A"))
    assert display_name(record, "/a/Example.v2.dna") == "Example.v2"
    assert display_name(record, number=3) == "未命名序列 3"
    assert record.name == "<unknown name>"
    record.id = "ID"
    assert display_name(record) == "ID"
    record.name = "actual"
    assert display_name(record, "/b/test.gb") == "actual"


def test_resize_fit_and_manual(window, stable_qapplication):
    assert window._open_file("test_plasmid.gb")
    window._tab_widget.setCurrentIndex(2)
    view = window._plasmid_view
    stable_qapplication.processEvents()
    before = view.transform().m11()
    window.resize(2300, 1300)
    for _ in range(3):
        stable_qapplication.processEvents()
    assert view.transform().m11() > before
    view.zoomIn()
    manual = view.transform()
    window.resize(1500, 840)
    stable_qapplication.processEvents()
    assert view.transform() == manual
    assert not window._is_modified()


def test_docks_are_document_local(window, stable_qapplication):
    assert window._open_file("test_plasmid.gb")
    stable_qapplication.processEvents()
    assert window.centralWidget().width() >= window.width() * .82
    assert window._tab_widget.currentIndex() == 2
    window._history_panel.toggleViewAction().trigger()
    window._tab_widget.setCurrentIndex(1)
    assert window._open_file("tests/fixtures/circular_cross_origin.gb")
    for _ in range(5):
        assert window._history_panel.isHidden()
        window._document_tabs.setCurrentIndex(0)
        assert not window._history_panel.isHidden()
        assert window._tab_widget.currentIndex() == 1
        window._document_tabs.setCurrentIndex(1)
    assert not window._is_modified()


def test_map_menu_preserves_members_and_targets(window):
    assert window._open_file("test_plasmid.gb")
    view = window._plasmid_view
    assert sum(len(g["members"]) for g in view._label_groups) == len(view._outer_labels)
    for group in view._label_groups:
        assert len({e["kind"] for e in group["members"]}) == 1
    view.populate_labels(window._label_menu)
    for entry, action in zip(view._outer_labels, window._label_menu.actions(), strict=True):
        action.trigger()
        if entry["kind"] == "enzyme":
            assert window._seq_view._selection[0] == int(entry["index"]) % len(window._record)
        else:
            assert window._selected_feature is entry["target"]
    assert not window._is_modified()


def test_variable_height_selection_and_density(window):
    assert window._open_file("test_plasmid.gb")
    window._tab_widget.setCurrentIndex(1)
    v = window._seq_view
    v.set_bases_per_line(60)
    assert len(set(v._line_height(i) for i in range(v._line_count))) > 1
    v.set_selection(119, 135)
    for density in (True, False):
        v.set_compact(density)
        assert v._selection == (119, 135)
        for i in range(v._line_count):
            point = QPointF(v._sequence_x() + v._char_width / 2, v._tops[i] + 1)
            assert v._base_at(point) == i * 60


def test_browser_sort_filter_link_and_compound_location(window):
    from PySide6.QtCore import Qt
    assert window._open_file("tests/fixtures/circular_cross_origin.gb")
    browser = window._feature_browser
    rows = browser.model.rows
    assert len(rows) == 4
    row = next(i for i, values in enumerate(rows) if values[2] == "181–200, 1–40")
    assert rows[row][3] == 60
    target = window._record.features[row]
    browser.table.sortByColumn(3, Qt.SortOrder.DescendingOrder)
    lengths = [browser.proxy.index(i, 3).data(browser.model.sort_role) for i in range(4)]
    assert lengths == sorted(lengths, reverse=True)
    browser.search.setText(rows[row][0])
    browser._first_result()
    assert window._selected_feature is target
    assert window._tab_widget.currentIndex() == 1
    assert "60 bp" in window.statusBar().currentMessage()
    browser.search.setText("no results expected")
    assert not browser.map.isEnabled()
    browser.search.clear()
    assert browser.current_feature() is target
    browser.map.click()
    assert window._tab_widget.currentIndex() == 2
    assert not window._is_modified()


def test_filter_resets_accessible_table_without_incremental_rows(window):
    from PySide6.QtTest import QSignalSpy
    assert window._open_file("tests/fixtures/circular_cross_origin.gb")
    browser = window._feature_browser
    proxy = browser.proxy
    inserted = QSignalSpy(proxy.rowsInserted)
    removed = QSignalSpy(proxy.rowsRemoved)
    resets = QSignalSpy(proxy.modelReset)
    for text in ("missing-feature", "cds", "", "missing-feature", ""):
        browser.search.setText(text)
        expected = [i for i, row in enumerate(browser.model.rows)
                    if any(text in value.casefold() for value in row[:2])]
        assert [proxy.mapToSource(proxy.index(i, 0)).row()
                for i in range(proxy.rowCount())] == expected
    assert resets.count() == 5
    assert inserted.count() == removed.count() == 0


def test_welcome_and_shortcuts(window, stable_qapplication):
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from sproutgene.ui.welcome import recent_label
    assert window._welcome.isVisible()
    paths = ["/one/shared/test.gb", "/two/shared/test.gb"]
    assert recent_label(paths[0], paths) == str(Path("one", "shared", "test.gb"))
    assert window._open_file("test_plasmid.gb")
    assert not window._welcome.isVisible()
    window._tab_widget.setCurrentIndex(0)
    browser = window._feature_browser
    window._on_feature_selected(window._record.features[0])
    before = tuple(window._record.features)
    window.activateWindow()
    browser.search.setFocus()
    stable_qapplication.processEvents()
    browser.search.setText("CDS")
    QTest.keyClick(browser.search, Qt.Key.Key_Backspace)
    assert browser.search.text() == "CD"
    assert tuple(window._record.features) == before
    QTest.keyClick(browser.search, Qt.Key.Key_Escape)
    assert browser.search.text() == ""
    window._close_document()
    assert window._welcome.isVisible()


def test_jump_draws_destination_without_waiting_for_scroll_timer(window, stable_qapplication):
    assert window._open_file("test_plasmid.gb")
    window._tab_widget.setCurrentIndex(1)
    view = window._seq_view
    view.set_bases_per_line(60)
    stable_qapplication.processEvents()
    view.scroll_to_base(2000)
    assert view.visible_base_range()[0] <= 2000 < view.visible_base_range()[1]
    assert view.items(view.viewport().rect())
    assert not view._scroll_timer.isActive()


def test_topology_without_annotation_starts_in_sequence(window, tmp_path):
    path = tmp_path / "short.fa"
    path.write_text(">test\nACGT\n")
    assert window._open_file(str(path))
    assert window._tab_widget.currentIndex() == 1
