"""路线 A / A2：全量参考计算与冻结案例。"""

import json
from pathlib import Path

from sproutgene.core.project_model import DependencyState, EditOperation, MoleculeVersion, OrderedLocation, OrderedRange, SequenceProject
from sproutgene.core.project_reference import AnnotationSpec, CdsSpec, PrimerSpec, full_recompute


FIXTURE = Path(__file__).parent / "fixtures" / "route_a_a2_cases.json"


def _location(data):
    return OrderedLocation(tuple(OrderedRange(*part) for part in data["parts"]), data["strand"])


def test_frozen_reference_cases_cover_linear_cross_origin_and_reverse_strand():
    for case in json.loads(FIXTURE.read_text(encoding="utf-8")):
        version = MoleculeVersion(f"fixture:{case['id']}", case["sequence"], case["topology"])
        annotation = case["annotation"]
        cds = case["cds"]
        primer = case["primer"]
        result = full_recompute(
            version,
            annotations=[AnnotationSpec("annotation", _location(annotation), annotation["expected_sequence"])],
            cds=[CdsSpec("cds", _location(cds), expected_translation=cds["expected_translation"])],
            primers=[PrimerSpec("primer", primer["sequence"], primer["strand"], _location(primer))],
            enzyme_names=[case["enzyme"]],
        )
        assert result.annotations[0].state is DependencyState.VALID, case["id"]
        assert result.cds[0].state is DependencyState.VALID, case["id"]
        assert result.primers[0].state is DependencyState.VALID, case["id"]
        assert result.enzymes[0].state is DependencyState.VALID, case["id"]
        assert len(result.enzymes[0].search_positions) == case["expected"]["enzyme_sites"], case["id"]
        if "fcut" in case["expected"]:
            cut = result.enzymes[0].cut_sites[0]
            assert (cut.strand, cut.fcut, cut.rcut) == (
                case["expected"]["strand"], case["expected"]["fcut"], case["expected"]["rcut"],
            )


def test_reference_detects_actual_sequence_changes_without_source_mapping():
    project = SequenceProject.create("reference", "ATGAAATAGGAATTC", "linear")
    changed = project.apply(EditOperation.replace(3, 6, "CCC"))
    assert changed.accepted
    result = full_recompute(
        changed.version,
        annotations=[AnnotationSpec("annotation", OrderedLocation((OrderedRange(0, 9),), 1), "ATGAAATAG")],
        cds=[CdsSpec("cds", OrderedLocation((OrderedRange(0, 9),), 1), expected_translation="MK*")],
        primers=[PrimerSpec("primer", "ATGAAA", 1, OrderedLocation((OrderedRange(0, 6),), 1))],
        enzyme_names=["EcoRI"],
    )
    assert result.annotations[0].state is DependencyState.STALE
    assert result.cds[0].state is DependencyState.STALE
    assert result.primers[0].state is DependencyState.STALE
    assert result.enzymes[0].search_positions == (11,)


def test_reference_reports_failed_locations_and_nonunique_primer_sites():
    version = MoleculeVersion("bad", "ATGATGATG", "linear")
    result = full_recompute(
        version,
        annotations=[AnnotationSpec("bad-annotation", OrderedLocation((OrderedRange(8, 12),), 1))],
        cds=[CdsSpec("bad-cds", OrderedLocation((OrderedRange(0, 8),), 1))],
        primers=[PrimerSpec("repeated", "ATG", 1)],
        enzyme_names=["NotARealEnzyme"],
    )
    assert result.annotations[0].state is DependencyState.FAILED
    assert result.cds[0].state is DependencyState.STALE
    assert result.primers[0].state is DependencyState.STALE
    assert result.enzymes[0].state is DependencyState.FAILED


def test_reference_recomputes_a_multistep_candidate_from_its_current_sequence():
    project = SequenceProject.create("multi", "ATGAAATAGGAATTC", "linear")
    first = project.apply(EditOperation.replace(3, 6, "CCC"))
    second = first.project.apply(EditOperation.invert(0, 9))
    assert second.version.sequence == "CTAGGGCATGAATTC"

    result = full_recompute(
        second.version,
        annotations=[AnnotationSpec("annotation", OrderedLocation((OrderedRange(0, 9),), 1), "CTAGGGCAT")],
        cds=[CdsSpec("cds", OrderedLocation((OrderedRange(0, 9),), 1), expected_translation="LGH")],
        primers=[PrimerSpec("primer", "CTAGGG", 1, OrderedLocation((OrderedRange(0, 6),), 1))],
        enzyme_names=["EcoRI"],
    )
    assert all(item.state is DependencyState.VALID for item in (
        result.annotations[0], result.cds[0], result.primers[0], result.enzymes[0],
    ))
