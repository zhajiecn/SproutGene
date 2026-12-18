"""F4 design review, saved-set export and UI/document provenance gates."""
from dataclasses import replace
from dataclasses import asdict
import csv
import json
import random
import threading
import time

import pytest
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from PySide6.QtWidgets import QFileDialog, QMessageBox
from PySide6.QtCore import Qt

from sproutgene.core.design_workspace import DesignWorkspace, FishTarget
from sproutgene.core.fish_candidates import FishDesignRules, FishHybridizationConditions, generate_candidates
from sproutgene.core.fish_export import (prepare_f4_run, render_selected_export,
                                        render_unchecked_draft, selected_probe_rows)
from sproutgene.core.fish_selection import SelectionRules, select_probe_set
from sproutgene.core.fish_sources import (source_mapping_matches_sequence, target_from_feature,
                                          target_from_selection, target_window_to_source)
from sproutgene.core.fish_specificity import ProbeQuery, ScreeningHit, ScreeningReport
from sproutgene.core.sgene_format import export_sgene, import_sgene_document
from sproutgene.ui.fish_design_dialog import FishDesignDialog, FishDesignWorker, evenly_sample, parse_ui_regions
from sproutgene.ui.main_window import MainWindow


def _result():
    rng = random.Random(926)
    sequence = "".join(rng.choice("ACGU") for _ in range(180))
    target = FishTarget.from_input(sequence, name="F4 fixture", source_kind="pasted_rna",
                                   representation="rna_u", transcript_id="target.1", accession_version="target.1")
    f1 = generate_candidates(target, FishDesignRules(gc_min_percent=0, gc_max_percent=100,
                                                      max_homopolymer_nt=30))
    f1 = replace(f1, windows=tuple(w for w in f1.windows if w.start0 in (0, 18, 25, 43, 66, 90, 116, 150)))
    queries = [ProbeQuery(w.candidate_id, w.target_window_rna, w.start0, "target.1") for w in f1.windows]
    hits = tuple(ScreeningHit(w.candidate_id, "target.1", "gene", w.start0, w.end0, "+", "full_exact",
                              20, 0, 20, True, True, "expected_target", True) for w in f1.windows)
    f2 = ScreeningReport("screened", None, "fixture", "a" * 64, "BLAST+fixture", "offtarget_rules_v0",
                         {"all_required_complete": True},
                         {w.candidate_id: "no_rule_hit" for w in f1.windows}, hits, {}, (), True, False,
                         {"schema_version": "fish_f2_inputs_v1", "queries": [asdict(q) for q in queries],
                          "allowed_target_ids": ["target.1"]})
    selection = select_probe_set(f1, [f2], SelectionRules(target_count=4, minimum_count=2,
                                  pair_reject_at_nt=None, self_reject_at_nt=None,
                                  hairpin_reject_at_nt=None))
    return target, f1, f2, selection


def test_interval_inputs_and_reproducible_screen_sample():
    assert parse_ui_regions("1-20, 22-25", 30) == ((0, 20), (21, 25))
    with pytest.raises(ValueError):
        parse_ui_regions("0-20", 30)
    with pytest.raises(ValueError):
        parse_ui_regions("1-31", 30)
    assert evenly_sample(tuple(range(10)), 3) == (0, 4, 9)
    assert evenly_sample(tuple(range(3)), 0) == (0, 1, 2)


def test_export_exact_saved_members_direction_and_stale_gate():
    target, f1, f2, selection = _result()
    run = prepare_f4_run(target, f1, [f2], selection, label_name="Cy3", label_position="3prime")
    rows = selected_probe_rows(target, run)
    assert tuple(row["candidate_id"] for row in rows) == run.probe_sets[0].candidate_ids
    for row in rows:
        interval = target.target_sequence[row["target_start1"] - 1:row["target_end1"]]
        ordered = row["antisense_dna_5to3"]
        assert ordered.translate(str.maketrans("ACGT", "TGCA"))[::-1] == interval.replace("U", "T")
        assert row["label_name"] == "Cy3" and row["label_position"] == "3prime"
        assert row["design_status"] == "incomplete" and row["experimental_status"] == "not_tested"
    fasta = render_selected_export(target, run, "fasta")
    assert fasta.count(">") == len(rows)
    assert all(row["antisense_dna_5to3"] in fasta for row in rows)
    assert len(list(csv.DictReader(render_selected_export(target, run, "csv").splitlines()))) == len(rows)
    assert len(list(csv.DictReader(render_selected_export(target, run, "tsv").splitlines(), delimiter="\t"))) == len(rows)
    payload = json.loads(render_selected_export(target, run, "json"))
    assert payload["selected_candidate_ids"] == list(run.probe_sets[0].candidate_ids)
    assert payload["full_f1_and_f2_rule_hits_included"] and not payload["raw_blast_alignments_included"]
    assert len(payload["run"]["candidates"]) >= len(rows)
    with pytest.raises(ValueError, match="失效"):
        render_selected_export(target, replace(run, status="stale"), "csv")
    with pytest.raises(ValueError, match="不匹配"):
        render_selected_export(replace(target, target_id="other"), run, "csv")


def test_unchecked_draft_is_explicitly_not_screened():
    target, f1, _, _ = _result()
    output = render_unchecked_draft(target, f1, "csv")
    rows = list(csv.DictReader(output.splitlines()))
    assert rows and all(row["background_status"] == "not_screened" for row in rows)
    assert all(row["design_status"] == "draft_unchecked" for row in rows)


def test_worker_reuses_version_matched_f2_and_rejects_wrong_background(tmp_path):
    target, _, f2, _ = _result()
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"background_id": f2.background_id,
                                    "fasta_sha256": f2.background_sha256,
                                    "index_version": f2.index_version}))
    source = tmp_path / "f2.json"
    source.write_text(json.dumps(f2.to_dict()))
    def run_once(expected_id="target.1"):
        worker = FishDesignWorker(
            target, FishDesignRules(gc_min_percent=0, gc_max_percent=100, max_homopolymer_nt=30),
            FishHybridizationConditions(),
            SelectionRules(target_count=4, minimum_count=2, pair_reject_at_nt=None,
                           self_reject_at_nt=None, hairpin_reject_at_nt=None),
            manifest_path=str(manifest), allowed_ids=("target.1",), expected_id=expected_id,
            imported_f2_paths=(str(source),),
        )
        result, failures = [], []
        worker.result_ready.connect(lambda *args: result.append(args))
        worker.failed.connect(failures.append)
        worker.run()
        return result, failures
    result, failures = run_once()
    assert not failures and len(result) == 1
    assert result[0][2].selected_ids
    result, failures = run_once("other.1")
    assert not result and failures and "预期转录本 ID" in failures[0]
    manifest.write_text(json.dumps({"background_id": f2.background_id,
                                    "fasta_sha256": "b" * 64,
                                    "index_version": f2.index_version}))
    result, failures = run_once()
    assert not result and failures and "哈希不符" in failures[0]


def test_background_worker_cancels_without_publishing_partial_results(stable_qapplication, monkeypatch):
    target, _, _, _ = _result()
    screening_started = threading.Event()

    def blocked_screen(*args, cancellation_token, **kwargs):
        screening_started.set()
        while True:
            cancellation_token.raise_if_cancelled()
            time.sleep(0.001)

    monkeypatch.setattr("sproutgene.ui.fish_design_dialog.screen_probes", blocked_screen)
    worker = FishDesignWorker(target, FishDesignRules(), FishHybridizationConditions(), SelectionRules(),
                              manifest_path="unused-manifest", expected_id="target.1",
                              allowed_ids=("target.1",), screen_limit=1)
    results, cancelled = [], []
    worker.result_ready.connect(lambda *args: results.append(args))
    worker.cancelled.connect(lambda: cancelled.append(True))
    worker.start()
    assert screening_started.wait(2)
    worker.cancel()
    assert worker.wait(2000)
    stable_qapplication.processEvents()
    assert cancelled == [True] and not results


def test_source_interval_mapping_forward_reverse_and_splice_boundary():
    sequence = "ACGT" * 30
    forward = target_from_selection(sequence, start0=10, end0=50, strand=1,
                                    source_id="doc", source_version="v1", name="plus")
    reverse = target_from_selection(sequence, start0=10, end0=50, strand=-1,
                                    source_id="doc", source_version="v1", name="minus")
    assert target_window_to_source(forward, 5, 25)[:2] == (15, 35)
    assert target_window_to_source(reverse, 5, 25)[:2] == (25, 45)
    assert source_mapping_matches_sequence(reverse, sequence, "v1")
    assert not source_mapping_matches_sequence(reverse, sequence, "v2")
    feature = SeqFeature(CompoundLocation([FeatureLocation(5, 25, strand=1),
                                           FeatureLocation(45, 65, strand=1)]), type="exon")
    spliced = target_from_feature(sequence, feature, source_id="doc", source_version="v1", name="spliced")
    assert target_window_to_source(spliced, 15, 30) is None
    with pytest.raises(ValueError):
        target_window_to_source(spliced, 0, 41)


def test_source_track_link_survives_project_save_as(stable_qapplication, tmp_path):
    first, reopened = MainWindow(), MainWindow()
    try:
        assert first._open_file("test_plasmid.gb")
        target = target_from_selection(str(first._record.seq), start0=20, end0=50, strand=1,
                                       source_id=first._project_state.project_id,
                                       source_version=first._project_state.current.version_id,
                                       name="mapped RNA")
        first.add_fish_target(target)
        project_path = tmp_path / "mapped.sgene"
        assert first._save_to_path(str(project_path))
        first._focus_fish_source_region(target, 5, 25)
        assert first._seq_view._selection == (25, 45)
        assert reopened._open_file(str(project_path))
        reopened._focus_fish_source_region(reopened._design_workspace.fish_targets[0], 5, 25)
        assert reopened._seq_view._selection == (25, 45)
    finally:
        first.close()
        reopened.close()


def test_ui_save_reopen_review_and_export(stable_qapplication, tmp_path, monkeypatch):
    target, f1, f2, selection = _result()
    first, reopened = MainWindow(), MainWindow()
    try:
        assert first._on_new_fish_workspace()
        first.add_fish_target(target)
        first._on_fish_design(target.target_id)
        dialog = first._fish_design_dialog
        assert dialog.expected_edit.text() == target.transcript_id
        dialog._target_at_run = target
        dialog._accept_results(dialog._generation, f1, [f2], selection)
        assert dialog.table.rowCount() == len(selection.selected_ids)
        dialog.label_edit.setText("Cy3")
        dialog.save_run()
        assert len(first._design_workspace.probe_runs) == 1
        assert dialog._export_buttons["csv"].isEnabled()
        path = tmp_path / "fish.sgene"
        assert first._save_to_path(str(path))
        dialog.close()
        assert reopened._open_file(str(path))
        saved = reopened._design_workspace.probe_runs[0]
        assert saved.probe_sets[0].candidate_ids == selection.selected_ids
        reopened._on_review_fish_run(saved.run_id)
        review = reopened._fish_design_dialog
        assert review.table.rowCount() == len(selection.selected_ids)
        assert review.track.target_length == len(target.target_sequence)
        assert review._export_buttons["csv"].isEnabled()
        export_path = tmp_path / "selected.csv"
        monkeypatch.setattr(QFileDialog, "getSaveFileName",
                            lambda *a, **k: (str(export_path), "CSV (*.csv)"))
        review.export("csv")
        assert len(list(csv.DictReader(export_path.read_text().splitlines()))) == len(selection.selected_ids)
        assert import_sgene_document(path)[2] == reopened._design_workspace
        review.close()
    finally:
        first.close()
        reopened.close()


def test_discard_stale_worker_result_after_parameter_or_document_change(stable_qapplication):
    target, f1, f2, selection = _result()
    context = [1]
    dialog = FishDesignDialog([target], current_context=lambda: context[0])
    try:
        old = dialog._generation
        dialog._target_at_run = target
        dialog._invalidate()
        dialog._accept_results(old, f1, [f2], selection)
        assert dialog.f1 is None and dialog.selection is None
        context[0] = 2
        dialog._accept_results(dialog._generation, f1, [f2], selection)
        assert dialog.f1 is None and dialog.selection is None
    finally:
        dialog.close()


def test_packaged_style_missing_blastn_is_rejected_before_screening(stable_qapplication, tmp_path):
    target, _, _, _ = _result()
    dialog = FishDesignDialog([target], current_context=lambda: 1)
    try:
        manifest = tmp_path / "manifest.json"
        manifest.write_text("{}")
        dialog.manifest_edit.setText(str(manifest))
        dialog.blast_edit.setText("/missing/blastn")
        with pytest.raises(ValueError, match="BLAST"):
            dialog._inputs()
        executable = tmp_path / "blastn"
        executable.write_text("#!/bin/sh\nexit 0\n")
        executable.chmod(0o755)
        dialog.blast_edit.setText(str(executable))
        assert dialog._inputs()[-1] == str(executable)
    finally:
        dialog.close()


def test_document_switch_closes_old_review_and_opens_current_run(stable_qapplication, tmp_path):
    fixtures = []
    for index in (1, 2):
        target, f1, f2, selection = _result()
        run = prepare_f4_run(target, f1, [f2], selection, label_name=f"Label {index}")
        path = tmp_path / f"document{index}.sgene"
        export_sgene(None, str(path), design_workspace=DesignWorkspace(
            fish_targets=(target,), probe_runs=(run,)))
        fixtures.append((path, target, run))
    first, second = fixtures
    window = MainWindow()
    try:
        assert window._open_file(str(first[0]))
        window._on_review_fish_run(first[2].run_id)
        old = window._fish_design_dialog
        assert old.isVisible() and old._export_buttons["csv"].isEnabled()

        assert window._open_file(str(second[0]))
        assert window._fish_design_dialog is None
        assert not old.isVisible() and not old._context_valid()
        assert not old._export_buttons["csv"].isEnabled()

        window._on_review_fish_run(second[2].run_id)
        current = window._fish_design_dialog
        assert current is not old and current.isVisible()
        assert current._saved_run.run_id == second[2].run_id
        assert current._target_at_run.target_id == second[1].target_id
        assert current.label_edit.text() == "Label 2"
        assert current._export_buttons["csv"].isEnabled()
        current.close()
    finally:
        window.close()


@pytest.mark.parametrize("failure", ["unreadable", "reopen"])
def test_failed_or_duplicate_open_keeps_current_design_window(stable_qapplication, tmp_path, monkeypatch, failure):
    target, f1, f2, selection = _result()
    run = prepare_f4_run(target, f1, [f2], selection)
    path = tmp_path / "document.sgene"
    export_sgene(None, str(path), design_workspace=DesignWorkspace(
        fish_targets=(target,), probe_runs=(run,)))
    window = MainWindow()
    try:
        assert window._open_file(str(path))
        window._on_review_fish_run(run.run_id)
        old = window._fish_design_dialog
        if failure == "unreadable":
            monkeypatch.setattr(QMessageBox, "warning", lambda *args: None)
            opened = window._open_file(str(tmp_path / "missing.sgene"))
        else:
            monkeypatch.setattr(window, "_confirm_discard_changes", lambda: False)
            opened = window._open_file(str(path))
        assert opened is (failure == "reopen")
        assert window._fish_design_dialog is old
        assert old.isVisible() and old._context_valid()
        assert old._export_buttons["csv"].isEnabled()
        old.close()
    finally:
        window.close()


def test_table_model_reset_precedes_filter_and_invalidation_row_removal(stable_qapplication):
    target, f1, f2, selection = _result()
    dialog = FishDesignDialog([target], current_context=lambda: 1)
    try:
        dialog._target_at_run = target
        dialog._accept_results(dialog._generation, f1, [f2], selection)
        dialog._filter.setCurrentIndex(2)
        assert dialog.table.rowCount() > len(selection.selected_ids)
        dialog.table.selectRow(dialog.table.rowCount() - 1)
        events = []
        model = dialog.table.model()
        model.modelReset.connect(lambda: events.append("reset"))
        model.rowsAboutToBeRemoved.connect(lambda *args: events.append("remove"))

        dialog._filter.setCurrentIndex(0)
        assert events.index("reset") < events.index("remove")
        assert dialog.table.rowCount() == len(selection.selected_ids)
        assert dialog._current_candidate_id() == selection.selected_ids[0]

        events.clear()
        dialog.length_spin.setValue(21)
        assert events.index("reset") < events.index("remove")
        assert dialog.table.rowCount() == 0
        assert dialog._current_candidate_id() is None
        assert dialog.selection is None and dialog.f1 is None
    finally:
        dialog.close()


def test_repeated_table_filter_selection_and_same_size_replacement(stable_qapplication):
    target, f1, f2, selection = _result()
    dialog = FishDesignDialog([target], current_context=lambda: 1)
    windows = {window.candidate_id: window for window in f1.windows}
    focused = []
    dialog.target_region_activated.connect(lambda *args: focused.append(args))
    try:
        dialog._target_at_run = target
        dialog._accept_results(dialog._generation, f1, [f2], selection)
        for mode in (2, 0, 1, 0) * 5:
            dialog._filter.setCurrentIndex(mode)
            expected_ids = (list(selection.selected_ids) if mode == 0
                            else [window.candidate_id for window in f1.windows])
            assert [dialog.table.item(row, 0).data(Qt.ItemDataRole.UserRole)
                    for row in range(dialog.table.rowCount())] == expected_ids
            assert all(dialog.table.item(row, column) is not None
                       for row in range(dialog.table.rowCount()) for column in range(8))
            chosen = selection.selected_ids[-1]
            dialog._focus_candidate(chosen)
            assert dialog._current_candidate_id() == chosen
            assert dialog.track.active_id == chosen
            assert windows[chosen].target_window_rna in dialog._details.toPlainText()
            assert focused[-1] == (target, windows[chosen].start0, windows[chosen].end0)
            stable_qapplication.processEvents()

        resets = []
        dialog.table.model().modelReset.connect(lambda: resets.append(True))
        dialog.label_edit.setText("Cy5")
        assert resets == [True]
        assert dialog.table.rowCount() == len(selection.selected_ids)
        assert all(dialog.table.item(row, 7).text() == "Cy5"
                   for row in range(dialog.table.rowCount()))
        assert dialog._current_candidate_id() == selection.selected_ids[0]
    finally:
        dialog.close()
