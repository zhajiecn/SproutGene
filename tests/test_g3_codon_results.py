"""Whole-molecule codon candidates, source audits and independent projects."""
from copy import deepcopy
import hashlib
import time

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from PySide6.QtWidgets import QFileDialog

from sproutgene.core.codon_results import (
    CodonParameters, PROVENANCE_KEY, product_document, provenance_summary,
    save_product, simulate_codon_results,
)
from sproutgene.core.sgene_format import export_sgene, import_sgene_document
from sproutgene.core.tasks import CancellationToken, TaskCancelled
from sproutgene.ui.codon_result_dialog import CodonResultDialog


CODING = "ATGCGACGATTCTAA"


def source_record(*, strand=1, compound=False):
    if strand == 1 and not compound:
        sequence = "GGG" + CODING + "CCCGGG"
        location = FeatureLocation(3, 18, strand=1)
    elif not compound:
        sequence = "GGG" + str(Seq(CODING).reverse_complement()) + "CCCGGG"
        location = FeatureLocation(3, 18, strand=-1)
    else:
        positions = list(range(20, 29))[::-1] + list(range(3, 9))[::-1]
        bases = list("A" * 32)
        for pos, base in zip(positions, CODING):
            bases[pos] = str(Seq(base).complement())
        sequence = "".join(bases)
        location = CompoundLocation([
            FeatureLocation(20, 29, strand=-1), FeatureLocation(3, 9, strand=-1)])
    feature = SeqFeature(location, type="CDS", qualifiers={
        "label": ["中文反向 CDS" if strand == -1 else "目标 CDS"],
        "codon_start": ["1"], "transl_table": ["1"], "translation": ["MRRF"],
    })
    untouched = SeqFeature(FeatureLocation(len(sequence)-3, len(sequence)),
                           type="promoter", qualifiers={"label": ["远端保留"]})
    overlapping = SeqFeature(FeatureLocation(7, 12), type="misc_feature",
                             qualifiers={"label": ["重叠待审"]})
    return SeqRecord(Seq(sequence), id="codon_source", name="中文密码子来源",
                     features=[feature, untouched, overlapping],
                     annotations={"topology": "circular", "molecule_type": "DNA"})


@pytest.mark.parametrize("strand,compound", [(1, False), (-1, False), (-1, True)])
def test_full_molecule_projection_keeps_protein_and_topology(strand, compound):
    record = source_record(strand=strand, compound=compound)
    report = simulate_codon_results(record, 0)
    assert report["products"]
    assert report["source"]["protein"] == "MRRF*"
    for row in report["products"]:
        assert row["protein"] == "MRRF*"
        assert len(row["sequence"]) == len(record)
        assert row["coding_sequence"].startswith("ATG") and row["coding_sequence"].endswith("TAA")
        assert row["changed_codons"] == len(row["substitutions"])
        feature = record.features[0]
        assert str(feature.extract(Seq(row["sequence"]))) == row["coding_sequence"]
        assert all(row["sequence"][i] == str(record.seq)[i]
                   for i in range(len(record)) if i not in set(feature.location))
        rec, project, _ = product_document(report, report["products"].index(row))
        assert project.current.topology == "circular"
        assert "一致" in provenance_summary(rec)


def test_candidates_comparable_reproducible_and_frequency_evidence():
    record = source_record()
    params = CodonParameters("Human", 3, 17)
    first = simulate_codon_results(record, 0, params)
    second = simulate_codon_results(record, 0, params)
    assert first["products"] == second["products"]
    assert first["products"][0]["strategy"] == "optimal"
    assert 1 <= len(first["products"]) <= 4
    assert len({row["coding_sequence"] for row in first["products"]}) == len(first["products"])
    assert first["baseline"]["relative_frequency_index"] <= first["products"][0]["relative_frequency_index"]
    assert first["usage_metadata"]["source_url"].startswith("https://ftp.ncbi.nlm.nih.gov/genomes/all/")
    assert len(first["usage_dataset_sha256"]) == 64
    assert all(item["before_per_thousand"] and item["after_per_thousand"]
               for row in first["products"] for item in row["substitutions"])


def test_gc_constraint_empty_result_and_no_candidate_save(tmp_path):
    report = simulate_codon_results(source_record(), 0, CodonParameters(gc_min=100, gc_max=100))
    assert not report["products"] and "没有" in report["message"]
    assert all("GC" in item["reason"] for item in report["rejected"])
    with pytest.raises(ValueError, match="候选"):
        save_product(report, 0, tmp_path / "none.sgene")
    assert not (tmp_path / "none.sgene").exists()


@pytest.mark.parametrize("qualifier,value,message", [
    ("codon_start", ["2"], "codon_start"),
    ("transl_table", ["11"], "transl_table"),
    ("translation", ["BAD"], "translation"),
    ("transl_except", ["x"], "特殊翻译"),
])
def test_unsupported_cds_rules_fail_explicitly(qualifier, value, message):
    record = source_record()
    record.features[0].qualifiers[qualifier] = value
    with pytest.raises(ValueError, match=message):
        simulate_codon_results(record, 0)


def test_ambiguous_and_internal_stop_cds_fail():
    record = source_record()
    bases = list(str(record.seq))
    bases[6] = "N"
    record.seq = Seq("".join(bases))
    with pytest.raises(ValueError, match="不确定"):
        simulate_codon_results(record, 0)
    record = source_record()
    bases = list(str(record.seq))
    bases[6:9] = list("TGA")
    record.seq = Seq("".join(bases))
    with pytest.raises(ValueError, match="内部终止"):
        simulate_codon_results(record, 0)


def test_annotations_only_safe_features_migrate():
    report = simulate_codon_results(source_record(), 0, CodonParameters(weighted_variants=0))
    row = report["products"][0]
    assert [item["type"] for item in row["features"]] == ["CDS", "promoter"]
    assert row["annotation_audit"][0]["status"] == "preserved"
    assert row["annotation_audit"][1]["status"] == "preserved"
    assert row["annotation_audit"][2]["status"] == "omitted"
    assert "overlaps_changed_bases" in row["annotation_audit"][2]["reason"]


def test_save_reopen_edit_history_and_source_protection(tmp_path):
    source = source_record(strand=-1)
    source_path = tmp_path / "source.sgene"
    export_sgene(source, str(source_path))
    source_bytes = source_path.read_bytes()
    report = simulate_codon_results(source, 0, source_file=str(source_path))
    assert len(report["products"]) > 1
    selected = 1
    path = tmp_path / "selected.sgene"
    saved = save_product(report, selected, path)
    opened, project, _ = import_sgene_document(str(path))
    assert str(opened.seq) == report["products"][selected]["sequence"]
    assert opened.annotations[PROVENANCE_KEY]["selected_index0"] == selected
    assert project.current.topology == "circular"
    assert len(opened.features) == 2
    assert "一致" in provenance_summary(opened)
    assert source_path.read_bytes() == source_bytes
    with pytest.raises(ValueError, match="来源"):
        save_product(report, selected, source_path)
    with pytest.raises(ValueError, match="已存在"):
        save_product(report, selected, path)
    assert source_path.read_bytes() == source_bytes
    edited = deepcopy(opened)
    edited.seq = Seq("C" + str(edited.seq)[1:])
    assert "历史推导" in provenance_summary(edited)
    relabeled = deepcopy(opened)
    relabeled.features[0].qualifiers["label"] = ["人工改名"]
    assert "历史推导" in provenance_summary(relabeled)
    tampered = deepcopy(opened)
    tampered.annotations[PROVENANCE_KEY]["product"]["coding_sequence"] = "ATG"
    assert "无效" in provenance_summary(tampered)
    tampered_source = deepcopy(opened)
    tampered_source.annotations[PROVENANCE_KEY]["source"]["source_file"] = "falsified.sgene"
    assert "无效" in provenance_summary(tampered_source)
    source_path.write_bytes(source_bytes + b" ")
    with pytest.raises(ValueError, match="来源文件已变化"):
        save_product(report, selected, tmp_path / "stale.sgene")
    assert not (tmp_path / "stale.sgene").exists()
    assert saved.annotations[PROVENANCE_KEY]["selected_index0"] == selected


def test_pre_cancelled_work_does_not_write(tmp_path):
    token = CancellationToken()
    token.cancel()
    with pytest.raises(TaskCancelled):
        simulate_codon_results(source_record(), 0, cancellation_token=token)
    assert not list(tmp_path.iterdir())


def test_dialog_selection_invalidation_cancel_and_save(stable_qapplication, tmp_path, monkeypatch):
    dialog = CodonResultDialog(source_record())
    dialog._run()
    until = time.monotonic() + 5
    while not dialog._report and dialog._worker.isRunning() and time.monotonic() < until:
        stable_qapplication.processEvents()
        time.sleep(.01)
    stable_qapplication.processEvents()
    assert dialog._report and len(dialog._report["products"]) > 1
    assert dialog._save_button.isEnabled()
    dialog._products.setCurrentIndex(dialog._model.index(1))
    assert "候选 2/" in dialog._detail.toPlainText()
    assert "完整优化后分子" in dialog._detail.toPlainText()
    assert dialog._circle_map.scene() is not None
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **kw: ("", ""))
    dialog._save(False)
    assert not list(tmp_path.iterdir())
    dialog._species.setCurrentIndex(1)
    assert dialog._report is None and not dialog._save_button.isEnabled()
    dialog._run()
    until = time.monotonic() + 5
    while not dialog._report and dialog._worker.isRunning() and time.monotonic() < until:
        stable_qapplication.processEvents()
        time.sleep(.01)
    stable_qapplication.processEvents()
    assert dialog._report
    out = tmp_path / "candidate.sgene"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **kw: (str(out), ""))
    dialog._source_valid = lambda: False
    dialog._save(False)
    assert not out.exists()
    dialog._source_valid = lambda: True
    dialog._save(False)
    assert out.exists()
    assert "一致" in provenance_summary(import_sgene_document(str(out))[0])
    dialog.reject()


def test_dialog_cancel_drops_late_work(stable_qapplication, monkeypatch):
    import sproutgene.ui.codon_result_dialog as module

    def slow(*args, cancellation_token, **kwargs):
        until = time.monotonic() + 2
        while time.monotonic() < until:
            cancellation_token.raise_if_cancelled()
            time.sleep(.01)
        return simulate_codon_results(*args, cancellation_token=cancellation_token, **kwargs)

    monkeypatch.setattr(module, "simulate_codon_results", slow)
    dialog = CodonResultDialog(source_record())
    dialog._run()
    assert dialog._worker.isRunning()
    dialog.cancel()
    until = time.monotonic() + 5
    while dialog._worker.isRunning() and time.monotonic() < until:
        stable_qapplication.processEvents()
        time.sleep(.01)
    stable_qapplication.processEvents()
    assert dialog._report is None and not dialog._save_button.isEnabled()
    assert "取消" in dialog._status.text()
    dialog.reject()


def test_dialog_failure_and_close_while_running(stable_qapplication, monkeypatch):
    invalid = source_record()
    invalid.features[0].qualifiers["transl_table"] = ["11"]
    dialog = CodonResultDialog(invalid)
    dialog._run()
    until = time.monotonic() + 5
    while dialog._worker.isRunning() and time.monotonic() < until:
        stable_qapplication.processEvents()
        time.sleep(.01)
    stable_qapplication.processEvents()
    assert "transl_table" in dialog._status.text()
    assert not dialog._save_button.isEnabled()
    dialog.reject()

    import sproutgene.ui.codon_result_dialog as module

    def slow(*args, cancellation_token, **kwargs):
        until = time.monotonic() + 2
        while time.monotonic() < until:
            cancellation_token.raise_if_cancelled()
            time.sleep(.01)
        return simulate_codon_results(*args, cancellation_token=cancellation_token, **kwargs)

    monkeypatch.setattr(module, "simulate_codon_results", slow)
    dialog = CodonResultDialog(source_record())
    dialog._run()
    dialog.reject()
    until = time.monotonic() + 5
    while dialog._worker.isRunning() and time.monotonic() < until:
        stable_qapplication.processEvents()
        time.sleep(.01)
    stable_qapplication.processEvents()
    assert dialog._closing and dialog._report is None


def test_main_window_saved_result_reopens_for_edit_and_analysis(stable_qapplication, tmp_path):
    from sproutgene.ui.main_window import MainWindow
    path = tmp_path / "optimized.sgene"
    save_product(simulate_codon_results(source_record(), 0), 0, path)
    window = MainWindow()
    assert window._open_file(str(path))
    assert "密码子优化来源" in window._info_view.toPlainText()
    assert window._sequence_search_action.isEnabled()
    old = str(window._record.seq)
    assert window._replace_sequence_range(0, 1, "C")
    assert "历史推导" in window._info_view.toPlainText()
    window._undo_stack.undo()
    assert str(window._record.seq) == old
    window.close()


def test_schema2_saved_full_table_is_independent_of_default_and_source_file(tmp_path, monkeypatch):
    import sproutgene.core.codon_results as module
    import sproutgene.core.codon_optimization as optimization
    from sproutgene.core.codon_optimization import SENSE_CODONS
    source = source_record(strand=-1)
    source_path = tmp_path/'source.sgene'
    export_sgene(source,str(source_path))
    report = simulate_codon_results(source,0,CodonParameters('Human',3,17),source_file=str(source_path))
    assert report['schema'] == 2
    snapshot = deepcopy(report['usage_snapshot'])
    assert set(snapshot['frequencies']) == SENSE_CODONS
    assert snapshot['snapshot_sha256'] == module._snapshot_hash(snapshot)
    output = tmp_path/'saved.sgene'
    save_product(report,0,output)
    source_path.unlink()
    def unavailable(*args,**kwargs):
        raise AssertionError('Historical validation must not load the default table')
    monkeypatch.setattr(module,'_make_usage_snapshot',unavailable)
    monkeypatch.setattr(optimization,'_usage_dataset',unavailable)
    opened,_,_ = import_sgene_document(str(output))
    assert opened.annotations[PROVENANCE_KEY]['usage_snapshot'] == snapshot
    assert '按已保存频率表核验' in provenance_summary(opened)
    # Mutable reports cannot retroactively edit a saved project snapshot.
    report['usage_snapshot']['frequencies']['CGA'] = 10000
    assert opened.annotations[PROVENANCE_KEY]['usage_snapshot'] == snapshot


@pytest.mark.parametrize('kind',['frequency','metadata_alias','unit_alias','rehashed_frequency'])
def test_schema2_snapshot_and_candidate_tampering_are_rejected(kind):
    import sproutgene.core.codon_results as module
    report = simulate_codon_results(source_record(),0,CodonParameters('Human',0,17))
    rec,_,_ = product_document(report,0)
    data = rec.annotations[PROVENANCE_KEY]
    if kind in ('frequency','rehashed_frequency'):
        data['usage_snapshot']['frequencies']['CGA'] = 10000
        if kind == 'rehashed_frequency':
            data['usage_snapshot']['snapshot_sha256'] = module._snapshot_hash(data['usage_snapshot'])
    elif kind == 'metadata_alias':
        data['usage_metadata']['taxonomy_id'] = '83333'
    else:
        data['usage_unit'] = 'per_thousand_sense_codons'
    assert '无效' in provenance_summary(rec)


def _legacy_schema1_document():
    """Use synthetic historical metadata to exercise the schema 1 reader."""
    import sproutgene.core.codon_results as module
    usage = module._make_usage_snapshot('Human')
    usage['source'] = {'name': 'Synthetic archival table'}
    usage['dataset_id'] = 'synthetic-legacy-test'
    usage['dataset_sha256'] = hashlib.sha256(b'synthetic-legacy-test').hexdigest()
    usage['snapshot_sha256'] = module._snapshot_hash(usage)
    report = simulate_codon_results(source_record(),0,CodonParameters('Human',3,17),_usage_snapshot=usage)
    rec,_,_ = product_document(report,0)
    data = rec.annotations[PROVENANCE_KEY]
    data['schema'] = 1
    del data['usage_snapshot']
    del data['usage_unit']
    return rec


def test_schema1_legacy_record_preserves_old_identity_and_reports_missing_table(tmp_path, monkeypatch):
    import sproutgene.core.codon_results as module
    import sproutgene.core.codon_optimization as optimization
    rec = _legacy_schema1_document()
    prior = deepcopy(rec.annotations[PROVENANCE_KEY])
    path = tmp_path/'historical.sgene'
    export_sgene(rec,str(path))
    def unavailable(*args,**kwargs):
        raise AssertionError('Legacy structural validation must not use a replacement table')
    monkeypatch.setattr(module,'_make_usage_snapshot',unavailable)
    monkeypatch.setattr(optimization,'_usage_dataset',unavailable)
    opened,_,_ = import_sgene_document(str(path))
    assert opened.annotations[PROVENANCE_KEY] == prior
    summary = provenance_summary(opened)
    assert '已核验序列、蛋白及注释审计' in summary
    assert '未保存完整频率表' in summary and '无法完整重算' in summary
    assert '按已保存频率表核验' not in summary and '完整优化记录与当前序列一致' not in summary
    assert prior['usage_source']['name'] == 'Synthetic archival table'
    assert prior['usage_dataset_sha256'] == hashlib.sha256(b'synthetic-legacy-test').hexdigest()


@pytest.mark.parametrize('field',['coding_sequence','protein','changed_bases','annotation_audit'])
def test_schema1_structural_audit_still_rejects_invalid_records(field):
    rec = _legacy_schema1_document()
    product = rec.annotations[PROVENANCE_KEY]['product']
    product[field] = {'coding_sequence':'ATG','protein':'M','changed_bases':0,'annotation_audit':[]}[field]
    assert '无效' in provenance_summary(rec)
