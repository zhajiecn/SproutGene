"""阶段 1：酶切位点视觉布局不依赖 Qt 的契约测试。"""

import pytest

from sproutgene.core.enzymes import CutSiteInfo
from sproutgene.ui.cut_site_layout import CutSiteLayoutOptions, layout_cut_sites


def _info(name, start, end, fcut, rcut=None, *, search_pos=1, strand=1):
    return CutSiteInfo(
        name=name,
        search_pos=search_pos,
        site_start=start,
        site_end=end,
        fcut=fcut,
        rcut=fcut if rcut is None else rcut,
        site_length=end - start,
        strand=strand,
    )


def _layout(infos, **kwargs):
    return layout_cut_sites(
        infos,
        line_start=kwargs.pop("line_start", 0),
        line_end=kwargs.pop("line_end", 50),
        sequence_length=kwargs.pop("sequence_length", 100),
        char_width=kwargs.pop("char_width", 10),
        **kwargs,
    )


def test_layout_is_stable_and_does_not_depend_on_qt():
    first = _info("BamHI", 20, 26, 23, search_pos=24)
    second = _info("EcoRI", 5, 11, 8, search_pos=9)
    layout_a = _layout([first, second])
    layout_b = _layout([second, first])

    assert layout_a == layout_b
    assert [placement.info.name for placement in layout_a.label_placements] == [
        "EcoRI", "BamHI"
    ]


def test_adaptive_layout_uses_at_most_two_ribbon_lanes_then_collapses():
    infos = [
        _info("EcoRI", 10, 16, 13),
        _info("BamHI", 11, 17, 14),
        _info("HindIII", 12, 18, 15),
    ]
    layout = _layout(infos)

    assert layout.recognition_lane_count == 2
    assert [(segment.info.name, segment.lane) for segment in layout.recognition_segments] == [
        ("EcoRI", 0), ("BamHI", 1)
    ]
    assert [info.name for info in layout.collapsed_recognition_infos] == ["HindIII"]


def test_expanded_layout_keeps_all_overlapping_ribbons():
    infos = [
        _info("EcoRI", 10, 16, 13),
        _info("BamHI", 11, 17, 14),
        _info("HindIII", 12, 18, 15),
    ]
    layout = _layout(infos, options=CutSiteLayoutOptions(style="expanded"))

    assert layout.recognition_lane_count == 3
    assert not layout.collapsed_recognition_infos
    assert [segment.lane for segment in layout.recognition_segments] == [0, 1, 2]


def test_cut_only_mode_keeps_markers_and_labels_without_ribbons():
    info = _info("EcoRI", 10, 16, 13)
    layout = _layout([info], options=CutSiteLayoutOptions(style="cut_only"))

    assert not layout.recognition_segments
    assert layout.marker_clusters[0].members == (info,)
    assert layout.label_placements[0].info == info


def test_same_pixel_cut_points_form_one_aggregate_marker_cluster():
    infos = [
        _info("EcoRI", 10, 16, 13, 14),
        _info("BamHI", 12, 18, 13, 15),
    ]
    layout = _layout(infos)

    assert len(layout.marker_clusters) == 1
    cluster = layout.marker_clusters[0]
    assert cluster.is_aggregate
    assert cluster.display_count == 2
    assert [info.name for info in cluster.members] == ["EcoRI", "BamHI"]


def test_separated_cut_points_remain_independent_marker_clusters():
    infos = [_info("EcoRI", 10, 16, 13), _info("BamHI", 20, 26, 23)]
    layout = _layout(infos)

    assert [cluster.anchor_bp for cluster in layout.marker_clusters] == [13, 23]
    assert all(not cluster.is_aggregate for cluster in layout.marker_clusters)


def test_label_lanes_do_not_overlap_and_report_overflow():
    infos = [_info("EcoRI", 10, 16, 12), _info("BamHI", 11, 17, 13)]
    layout = _layout(
        infos,
        label_widths={"EcoRI": 30, "BamHI": 30},
        options=CutSiteLayoutOptions(max_label_lanes=1),
    )

    assert layout.label_lane_count == 1
    assert len(layout.label_placements) == 1
    assert [info.name for info in layout.label_overflow_infos] == ["BamHI"]


@pytest.mark.parametrize(
    ("line_start", "line_end", "expected"),
    [(0, 20, (0, 2)), (90, 100, (96, 100))],
)
def test_circular_origin_spanning_recognition_range_is_split_per_visible_line(
    line_start, line_end, expected,
):
    info = _info("BsaI", 96, 102, 98, 99)
    layout = _layout([info], line_start=line_start, line_end=line_end)

    assert [(segment.start, segment.end) for segment in layout.recognition_segments] == [expected]


def test_marker_uses_fcut_and_keeps_rcut_in_source_info():
    info = _info("BsaI", 10, 16, 14, 11, strand=-1)
    layout = _layout([info])

    assert layout.marker_clusters[0].anchor_bp == 14
    assert layout.marker_clusters[0].members[0].rcut == 11
    assert layout.marker_clusters[0].members[0].strand == -1


@pytest.mark.parametrize(
    "kwargs",
    [
        {"line_start": 10, "line_end": 10},
        {"line_start": -1, "line_end": 10},
        {"sequence_length": 0},
        {"char_width": 0},
    ],
)
def test_invalid_geometry_is_rejected(kwargs):
    with pytest.raises(ValueError):
        _layout([_info("EcoRI", 10, 16, 13)], **kwargs)
