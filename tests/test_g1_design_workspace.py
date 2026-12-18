"""G1: document truth, migration, RNA source semantics and reversible persistence."""
import json
from dataclasses import replace
from pathlib import Path

import pytest
from Bio.Seq import Seq
from PySide6.QtWidgets import QApplication

from sproutgene.core.design_workspace import (
    DesignWorkspace, FishTarget, PrimerEntity, ProbeCandidate, ProbeDesignRun,
    ProbeSet, SourceSegment, SpecificityResult,
)
from sproutgene.core.sgene_format import export_sgene, import_sgene_document
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.pcr_dialog import PCRDialog
from sproutgene.ui.fish_target_dialog import FishTargetDialog


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def _target(raw="AUGCCAUUNGAAGCUACGUAA", **kwargs):
    return FishTarget.from_input(raw, name="mature RNA", source_kind="pasted_rna",
                                 representation="rna_u", **kwargs)


def _run(target):
    start, end = 0, 8  # avoid the IUPAC N at position 8
    probe = str(Seq(target.target_sequence[start:end].replace("U", "T")).reverse_complement())
    candidate = ProbeCandidate("candidate-1", target.target_id, target.sequence_sha256,
                               start, end, probe, "fish_rules_v1", "draft_unchecked")
    specificity = SpecificityResult("candidate-1", "", "", "", "incomplete",
                                    "[]", False, False)
    return ProbeDesignRun(
        "run-1", target.target_id, target.sequence_sha256, "incomplete", "{}",
        "unavailable", "fish_rules_v1", '{"status":"background_unavailable"}',
        (candidate,), (specificity,),
        (ProbeSet("set-1", target.target_id, ("candidate-1",), "incomplete"),),
        ("background_unavailable",),
    )


def test_rna_cdna_fasta_iupac_and_source_coordinates():
    raw = ">transcript.v1\nAUGCCAUUN\nGAAGCUACGUAA\n"
    t = FishTarget.from_input(raw, name="t", source_kind="fasta_rna",
                              representation="rna_u")
    assert t.raw_input == raw
    assert t.target_sequence == "AUGCCAUUNGAAGCUACGUAA"
    assert t.target_sequence.index("N") == 8
    c = FishTarget.from_input(">c\nATGCCATTNGAAGCTACGTAA", name="c",
                              source_kind="fasta_cdna", representation="cdna_t")
    assert c.target_sequence == t.target_sequence
    with pytest.raises(ValueError, match="混用"):
        _target("AUGT")
    with pytest.raises(ValueError, match="非法"):
        _target("AUGX")
    source = (SourceSegment(20, 23, -1, "plasmid", "version-1"),
              SourceSegment(10, 13, -1, "plasmid", "version-1"))
    mapped = FishTarget.from_input("AUGCAU", name="negative", source_kind="feature_extract",
                                   representation="rna_u", source_mapping=source)
    assert mapped.source_mapping == source
    assert mapped.target_sequence == "AUGCAU"
    with pytest.raises(ValueError, match="来源映射长度"):
        FishTarget.from_input("AUGC", name="bad", source_kind="feature_extract",
                              representation="rna_u", source_mapping=source)


def test_probe_direction_and_screened_guard():
    target = _target()
    run = _run(target)
    assert run.candidates[0].probe_5to3_dna != target.target_sequence[:8].replace("U", "T")
    DesignWorkspace(fish_targets=(target,), probe_runs=(run,))
    with pytest.raises(ValueError, match="反向互补"):
        DesignWorkspace(fish_targets=(target,), probe_runs=(replace(
            run, candidates=(replace(run.candidates[0], probe_5to3_dna="AAAAAAAA"),)
        ),))
    with pytest.raises(ValueError, match="不能标记 screened"):
        replace(run.specificity_results[0], status="screened")
    with pytest.raises(ValueError, match="不能标记 screened"):
        replace(run, status="screened")


def test_independent_target_dialog_does_not_reuse_plasmid_alphabet(qapp):
    dialog = FishTargetDialog()
    dialog.name_input.setText("RNA-1")
    dialog.sequence_input.setPlainText(">rna-1\nAUGNCCA")
    dialog._accept_target()
    assert dialog.target is not None
    assert dialog.target.source_kind == "fasta_rna"
    assert dialog.target.target_sequence == "AUGNCCA"
    assert dialog.target.source_mapping == ()


def test_sgene_14_roundtrip_and_old_migration(tmp_path):
    from Bio import SeqIO
    rec = SeqIO.read("test_plasmid.gb", "genbank")
    target = _target()
    primer = PrimerEntity("primer-1", "F", str(rec.seq[5:25]), 5, 25, 1, "v1")
    workspace = DesignWorkspace((primer,), (target,), (_run(target),))
    path = tmp_path / "design.sgene"
    export_sgene(rec, path, design_workspace=workspace)
    loaded, project, loaded_workspace = import_sgene_document(path)
    assert str(loaded.seq) == str(rec.seq)
    assert project is None
    assert loaded_workspace == workspace

    data = json.loads(path.read_text())
    assert data["version"] == "1.4"
    data["version"] = "1.3"
    old_13 = tmp_path / "old-13.sgene"
    old_13.write_text(json.dumps(data))
    assert import_sgene_document(old_13)[2] == workspace
    data["version"] = "1.2"
    del data["design_workspace"]
    legacy = tmp_path / "legacy.sgene"
    legacy.write_text(json.dumps(data))
    assert import_sgene_document(legacy)[2] == DesignWorkspace()
    data["design_workspace"] = {"schema_version": 99}
    legacy.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="不支持 design_workspace"):
        import_sgene_document(legacy)


def test_primer_and_probe_document_undo_save_reopen(qapp, tmp_path):
    window = MainWindow()
    reopened = MainWindow()
    try:
        assert window._open_file("test_plasmid.gb")
        seq = str(window._record.seq)
        dialog = PCRDialog(template_seq=seq)
        dialog._primer_f_input.setText(seq[100:120])
        dialog._primer_r_input.setText(str(Seq(seq[300:320]).reverse_complement()))
        dialog._run()
        window._apply_dialog_backfill(dialog, "PCR 模拟")
        assert len(window._design_workspace.primers) == 2
        assert window._is_modified()
        target = _target()
        window.add_fish_target(target)
        window.add_probe_run(_run(target))
        assert len(window._design_workspace.probe_runs) == 1
        window._on_undo()
        assert len(window._design_workspace.probe_runs) == 0
        window._on_redo()
        assert len(window._design_workspace.probe_runs) == 1
        path = tmp_path / "complete.sgene"
        assert window._save_to_path(str(path))
        assert not window._is_modified()
        assert reopened._open_file(str(path))
        assert reopened._design_workspace == window._design_workspace
        assert len(reopened._seq_view._primers) == 2
        assert len(reopened._record.features) == len(window._record.features)
        assert reopened._record.annotations["topology"] == window._record.annotations["topology"]
        reopened._on_undo()
        assert not reopened._undo_action.isEnabled()  # history is per session
        assert not reopened._save_to_path(str(tmp_path / "lossy.gb"))
        assert not reopened._is_modified()
        assert reopened._current_file == str(path)
    finally:
        window.close()
        reopened.close()


def test_sequence_edit_marks_project_bound_objects_stale_and_undo_restores(qapp):
    w = MainWindow()
    try:
        assert w._open_file("test_plasmid.gb")
        seq = str(w._record.seq)
        source = (SourceSegment(100, 106, 1, w._project_state.project_id,
                                w._project_state.current.version_id),)
        target = FishTarget.from_input(seq[100:106].replace("T", "U"), name="extract",
                                       source_kind="selection_extract", representation="rna_u",
                                       source_mapping=source)
        w.add_fish_target(target)
        w.add_probe_run(_run_for_short_target(target))
        assert w._replace_sequence_range(0, 3, "CCC" if seq[:3] != "CCC" else "AAA")
        assert w._design_workspace.probe_runs[0].status == "stale"
        w._on_undo()
        assert w._design_workspace.probe_runs[0].status == "incomplete"
    finally:
        w.close()


def _run_for_short_target(target):
    probe = str(Seq(target.target_sequence.replace("U", "T")).reverse_complement())
    candidate = ProbeCandidate("short", target.target_id, target.sequence_sha256,
                               0, len(target.target_sequence), probe, "v1", "draft_unchecked")
    return ProbeDesignRun("short-run", target.target_id, target.sequence_sha256,
                          "incomplete", "{}", "unavailable", "v1", "{}",
                          (candidate,), (), (), ())
