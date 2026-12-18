"""G1 closure: carrier-free documents, source extraction and object management."""
import json
from dataclasses import replace

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from PySide6.QtWidgets import QApplication, QDialog, QFileDialog, QMessageBox, QInputDialog

from sproutgene.core.design_workspace import DesignWorkspace, FishTarget, ProbeDesignRun
from sproutgene.core.fish_sources import target_from_feature, target_from_selection
from sproutgene.core.sgene_format import import_sgene_document
from sproutgene.ui.main_window import MainWindow
from sproutgene.ui.pcr_dialog import PCRDialog


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def _rna(name="target"):
    return FishTarget.from_input("AUGCCAUUGAAGCUACGUAA", name=name,
                                 source_kind="pasted_rna", representation="rna_u")


def _run(target):
    return ProbeDesignRun("run-1", target.target_id, target.sequence_sha256,
                          "incomplete", "{}", "unavailable", "v1", "{}",
                          (), (), (), ("background_unavailable",))


def test_no_carrier_workspace_save_reopen_dirty_undo(qapp, tmp_path, monkeypatch):
    w, reopened = MainWindow(), MainWindow()
    try:
        assert w._on_new_fish_workspace()
        assert w._record is None and w._fish_workspace_mode
        assert not w._tab_widget.isTabEnabled(1)
        target = _rna()
        w.add_fish_target(target)
        w.add_probe_run(_run(target))
        assert w._is_modified()
        assert w._design_panel.tree.topLevelItem(1).childCount() == 1
        w._on_undo()
        assert not w._design_workspace.probe_runs
        w._on_redo()
        assert w._design_workspace.probe_runs
        path = tmp_path / "rna-only.sgene"
        monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(path), "SproutGene项目 (*.sgene)"))
        assert w._on_save()
        assert not w._is_modified()
        document = json.loads(path.read_text())
        assert document["version"] == "1.4"
        assert document["document_kind"] == "fish_workspace"
        assert document["sequence"] is None
        rec, project, loaded = import_sgene_document(path)
        assert rec is None and project is None and loaded == w._design_workspace
        assert reopened._open_file(str(path))
        assert reopened._record is None and reopened._design_workspace == loaded
        assert reopened._fish_workspace_mode
        monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: QMessageBox.StandardButton.Ok)
        assert not reopened._save_to_path(str(tmp_path / "lossy.gb"))
        assert reopened._current_file == str(path)
    finally:
        w.close()
        reopened.close()


def test_empty_no_carrier_workspace_can_be_saved(qapp, tmp_path):
    w = MainWindow()
    try:
        assert w._on_new_fish_workspace()
        path = tmp_path / "empty-fish.sgene"
        assert w._save_to_path(str(path))
        assert import_sgene_document(path)[2] == DesignWorkspace()
    finally:
        w.close()


def test_source_extraction_preserves_reverse_and_ordered_segments():
    sequence = "ACGTACGTTTAAACCCGGGTTTAAACCC"
    selected = target_from_selection(
        sequence, start0=3, end0=12, strand=-1,
        source_id="plasmid", source_version="p:4", name="minus",
    )
    assert selected.target_sequence == str(Seq(sequence[3:12]).reverse_complement()).replace("T", "U")
    assert [(s.start0, s.end0, s.strand) for s in selected.source_mapping] == [(3, 12, -1)]
    # Construct parts in ascending genomic order; extraction must reorder for the
    # biological negative-strand transcript.
    location = CompoundLocation([
        FeatureLocation(2, 6, strand=-1),
        FeatureLocation(15, 20, strand=-1),
    ])
    feature = SeqFeature(location, type="mRNA")
    result = target_from_feature(sequence, feature,
                                 source_id="plasmid", source_version="p:4", name="splice")
    expected = (str(Seq(sequence[15:20]).reverse_complement()) +
                str(Seq(sequence[2:6]).reverse_complement())).replace("T", "U")
    assert result.target_sequence == expected
    assert [(s.start0, s.end0) for s in result.source_mapping] == [(15, 20), (2, 6)]
    assert result.transcript_type == "unverified_mRNA"
    with pytest.raises(ValueError, match="跨原点"):
        target_from_selection(sequence, start0=25, end0=35, strand=1,
                              source_id="p", source_version="v", name="bad")


def test_ui_selection_and_feature_extraction_entry(qapp, monkeypatch):
    w = MainWindow()
    try:
        assert w._open_file("test_plasmid.gb")
        seen = []
        monkeypatch.setattr(w, "_confirm_extracted_target", seen.append)
        monkeypatch.setattr(QInputDialog, "getItem", lambda *a, **k: ("负链（−）", True))
        w._seq_view.set_selection(20, 32)
        w._on_fish_target_from_selection()
        assert seen and seen[-1].source_mapping[0].strand == -1
        assert seen[-1].source_mapping[0].source_version == w._project_state.current.version_id

        feature = next(f for f in w._record.features if f.location.strand in (-1, 1))
        w._set_selected_feature(feature)
        w._on_fish_target_from_feature()
        assert seen[-1].source_kind == "feature_extract"
        assert seen[-1].source_mapping
    finally:
        w.close()


def test_object_edit_delete_undo_and_persistence(qapp, monkeypatch, tmp_path):
    w = MainWindow()
    try:
        assert w._on_new_fish_workspace()
        target = _rna()
        w.add_fish_target(target)
        w.add_probe_run(_run(target))
        from sproutgene.ui.fish_target_dialog import FishTargetDialog

        def edit_target(dialog):
            dialog.name_input.setText("renamed")
            dialog.accession_input.setText("NM_000001.2")
            dialog._accept_target()
            return QDialog.DialogCode.Accepted

        monkeypatch.setattr(FishTargetDialog, "exec", edit_target)
        w._on_edit_design_object("target", target.target_id)
        assert w._design_workspace.fish_targets[0].name == "renamed"
        assert w._design_workspace.probe_runs[0].status == "stale"
        w._on_undo()
        assert w._design_workspace.fish_targets[0].name == "target"
        assert w._design_workspace.probe_runs[0].status == "incomplete"
        w._on_redo()
        monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.Yes)
        w._on_delete_design_object("target", target.target_id)
        assert not w._design_workspace.fish_targets
        assert not w._design_workspace.probe_runs
        w._on_undo()
        assert w._design_workspace.fish_targets[0].name == "renamed"
        path = tmp_path / "managed.sgene"
        assert w._save_to_path(str(path))
        assert import_sgene_document(path)[2] == w._design_workspace
    finally:
        w.close()


def test_primer_edit_marks_binding_stale_and_can_undo(qapp, monkeypatch):
    w = MainWindow()
    try:
        assert w._open_file("test_plasmid.gb")
        seq = str(w._record.seq)
        dialog = PCRDialog(template_seq=seq)
        dialog._primer_f_input.setText(seq[100:120])
        dialog._primer_r_input.setText(str(Seq(seq[300:320]).reverse_complement()))
        dialog._run()
        w._apply_dialog_backfill(dialog, "PCR 模拟")
        primer = w._design_workspace.primers[0]
        from sproutgene.ui.design_objects_panel import PrimerEditDialog

        def edit_primer(editor):
            first = "A" if editor.sequence_input.text()[0] != "A" else "C"
            editor.sequence_input.setText(first + editor.sequence_input.text()[1:])
            return QDialog.DialogCode.Accepted

        monkeypatch.setattr(PrimerEditDialog, "exec", edit_primer)
        w._on_edit_design_object("primer", primer.primer_id)
        assert w._design_workspace.primers[0].status == "stale"
        w._on_undo()
        assert w._design_workspace.primers[0] == primer
    finally:
        w.close()
