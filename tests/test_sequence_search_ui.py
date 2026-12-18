"""目的片段检索栏、线性高亮和主窗口联动测试。"""

import pytest
from PySide6.QtWidgets import QApplication

from sproutgene.core.sequence_search import (
    SequenceSearchMatch,
    SequenceSearchResult,
    search_dna_sequence,
)
from sproutgene.ui.plasmid_view import PlasmidView
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.sequence_editor import SequenceViewer
from sproutgene.ui.sequence_navigation import SequenceOverview
from sproutgene.ui.sequence_search_bar import SequenceSearchBar


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def test_search_bar_emits_raw_multiline_query_and_summarizes_current_match(qapp):
    bar = SequenceSearchBar()
    emitted = []
    bar.search_requested.connect(lambda query, reverse: emitted.append((query, reverse)))
    bar.set_query_text(">purpose fragment\nATGC\n")
    bar._emit_search_requested()

    result = search_dna_sequence("GGATGCACTT", bar.query_text)
    bar.set_result(result, 0)

    assert emitted == [(">purpose fragment\nATGC\n", True)]
    assert "结果：1 / 1" in bar._summary.text()
    assert "3–6 bp" in bar._summary.text()
    assert bar._previous.isEnabled()
    assert bar._next.isEnabled()


def test_search_bar_formats_cross_origin_result_without_claiming_linear_range(qapp):
    bar = SequenceSearchBar()
    result = search_dna_sequence(
        "TACG", "CGTA", topology="circular", include_reverse_complement=False,
    )

    bar.set_result(result, 0)

    assert "3–4 / 1–2 bp（跨原点）" in bar._summary.text()


def test_sequence_viewer_search_layer_is_independent_of_manual_selection(qapp):
    view = SequenceViewer()
    view.resize(700, 300)
    view.set_sequence("GGATGCACTTATGCA")
    matches = search_dna_sequence("GGATGCACTTATGCA", "ATGCA").matches

    view.set_search_matches(matches, 1)
    assert view.search_matches == matches
    assert view._search_current_index == 1
    assert view._search_items

    view.set_selection(0, 2)
    assert view.search_matches == matches
    assert view._search_items
    assert view._selection == (0, 2)

    view.clear_search_matches()
    assert view.search_matches == ()
    assert view._search_items == []
    assert view._selection == (0, 2)


def test_cross_origin_search_match_is_split_into_two_linear_view_ranges(qapp):
    view = SequenceViewer()
    view.resize(700, 300)
    view.set_sequence("A" * 200)
    match = SequenceSearchMatch(
        start=180, end=20, length=40, strand=1, wraps_origin=True,
    )

    view.set_search_matches((match,), 0)

    assert view._search_ranges(match) == ((180, 200), (0, 20))
    assert len(view._search_items) == 2


def test_cross_origin_search_match_draws_two_arc_segments_and_survives_theme_redraw(qapp):
    view = PlasmidView()
    view.resize(520, 520)
    view.set_plasmid(200, [], name="cross-origin", seq="A" * 200)
    match = SequenceSearchMatch(
        start=180, end=20, length=40, strand=1, wraps_origin=True,
    )

    view.set_search_match(match)
    assert view.search_match == match
    assert len(view._search_region_item.childItems()) == 2

    view.set_color_scheme(True)
    assert view.search_match == match
    assert len(view._search_region_item.childItems()) == 2


def test_overview_keeps_search_markers_separate_from_viewport_and_selection(qapp):
    overview = SequenceOverview()
    overview.resize(500, 44)
    matches = search_dna_sequence("GGATGCACTTATGCA", "ATGCA").matches
    overview.set_data(15, [], [])
    overview.set_viewport(3, 10)
    overview.set_selection(4, 8)
    overview.set_search_matches(matches, 1)

    assert overview.search_matches == matches
    assert overview._search_current_index == 1
    assert overview._viewport == (3, 10)
    assert overview._selection == (4, 8)


def test_main_window_search_selects_match_syncs_views_and_restores_original_selection(qapp):
    window = MainWindow()
    try:
        window._open_file("test_plasmid.gb")
        window._seq_view.set_selection(0, 10)
        query = str(window._record.seq)[20:50]

        window._show_sequence_search()
        window._on_sequence_search_requested(query, True)

        result = window._sequence_search_result
        assert window._sequence_search_action.isEnabled()
        assert not window._sequence_search_bar.isHidden()
        assert result is not None and result.matches
        assert window._seq_view.search_matches == result.matches
        assert window._sequence_overview.search_matches == result.matches
        active = result.matches[window._sequence_search_index]
        assert window._seq_view._selection == (active.start, active.end)
        assert window._sequence_overview._selection == (active.start, active.end)
        assert not window._selection_info_bar.isHidden()

        window._clear_sequence_search()
        assert window._sequence_search_result is None
        assert window._seq_view.search_matches == ()
        assert window._sequence_overview.search_matches == ()
        assert window._seq_view._selection == (0, 10)
    finally:
        window.close()


def test_main_window_cross_origin_match_preserves_manual_selection_and_syncs_search_layers(qapp):
    window = MainWindow()
    try:
        window._open_file("tests/fixtures/circular_cross_origin.gb")
        window._seq_view.set_selection(30, 40)
        match = SequenceSearchMatch(
            start=180, end=20, length=40, strand=1, wraps_origin=True,
        )
        result = SequenceSearchResult(
            query="A" * 40, sequence_length=200, topology="circular", matches=(match,),
        )
        window._sequence_search_result = result
        window._seq_view.set_search_matches(result.matches, 0)
        window._sequence_overview.set_search_matches(result.matches, 0)

        window._activate_sequence_search_match(0)

        assert window._seq_view._search_ranges(match) == ((180, 200), (0, 20))
        assert len(window._seq_view._search_items) == 2
        assert window._sequence_overview.search_matches == (match,)
        assert window._plasmid_view.search_match == match
        assert len(window._plasmid_view._search_region_item.childItems()) == 2
        assert window._seq_view._selection == (30, 40)
        assert "两段高亮" in window._status_bar.currentMessage()

        window._clear_sequence_search()
        assert window._plasmid_view.search_match is None
    finally:
        window.close()


def test_search_bar_has_explicit_dark_theme_style(qapp):
    bar = SequenceSearchBar()
    bar.set_color_scheme(True)

    assert "#1f2329" in bar.styleSheet()


def test_manual_selection_after_search_is_not_overwritten_when_search_is_cleared(qapp):
    window = MainWindow()
    try:
        window._open_file("test_plasmid.gb")
        window._seq_view.set_selection(0, 10)
        window._on_sequence_search_requested(str(window._record.seq)[20:50], True)

        window._seq_view.set_selection(80, 90)
        window._clear_sequence_search()

        assert window._seq_view._selection == (80, 90)
    finally:
        window.close()


def test_sequence_reload_clears_query_result_and_highlights(qapp):
    window = MainWindow()
    try:
        window._open_file("test_plasmid.gb")
        window._on_sequence_search_requested(str(window._record.seq)[20:50], True)
        assert window._sequence_search_result is not None

        window._seq_view.set_sequence(str(window._record.seq), window._record.features)

        assert window._sequence_search_result is None
        assert window._seq_view.search_matches == ()
        assert window._sequence_search_bar.query_text == ""
    finally:
        window.close()
