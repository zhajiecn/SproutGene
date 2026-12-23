"""Known-sequence and independent oracle validation of exhaustive PCR documents."""
from copy import deepcopy
from dataclasses import replace,asdict
import json
import random
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation,CompoundLocation,BeforePosition
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QFileDialog,QDialog,QMessageBox,QApplication

from sproutgene.core.pcr_results import (
    PCRTemplate,PCRParameters,PrimerBinding,normalize_dna,simulate_pcr,product_document,
    save_product,provenance_summary,PROVENANCE_KEY,MODEL,
)
from sproutgene.core.sgene_format import import_sgene_document,export_sgene
from sproutgene.core.tasks import CancellationToken,TaskCancelled
from sproutgene.core.project_model import SequenceProject
from sproutgene.ui.pcr_dialog import PCRDialog
from sproutgene.ui.main_window import MainWindow


def rc(seq):return str(Seq(seq).reverse_complement())


def fixture_record(circular=False):
    rng=random.Random(9130)
    seq=''.join(rng.choice('ACGT') for _ in range(800))
    rec=SeqRecord(Seq(seq),id='G3_PCR_FIXTURE',name='PCR 合成验收模板',
                  annotations={'molecule_type':'DNA','topology':'circular' if circular else 'linear'})
    rec.features=[
        SeqFeature(FeatureLocation(130,220,strand=1),type='CDS',qualifiers={'label':['完整 CDS'],'codon_start':['1'],'transl_table':['1'],'note':['keep me']}),
        SeqFeature(FeatureLocation(230,270,strand=-1),type='misc_feature',qualifiers={'label':['负链中文注释']}),
        SeqFeature(FeatureLocation(80,135,strand=1),type='promoter',qualifiers={'label':['边界注释，不能静默裁切']}),
        SeqFeature(FeatureLocation(BeforePosition(160),180,strand=1),type='misc_feature',qualifiers={'label':['模糊注释']}),
        SeqFeature(FeatureLocation(180,195,strand=1),type='CDS',qualifiers={'label':['特殊翻译'],'transl_except':['(pos:181..183,aa:Sec)']}),
        SeqFeature(CompoundLocation([FeatureLocation(785,800,strand=1),FeatureLocation(0,20,strand=1)]),type='misc_feature',qualifiers={'label':['跨原点正向']}),
        SeqFeature(CompoundLocation([FeatureLocation(0,20,strand=-1),FeatureLocation(785,800,strand=-1)]),type='misc_feature',qualifiers={'label':['跨原点负向']}),
    ]
    return rec


def simple_report(tails=False):
    rec=fixture_record();seq=str(rec.seq)
    ft=('GGA' if seq[99]!='A' else 'GGC') if tails else ''
    rt=('AGG' if seq[320]!='C' else 'AGA') if tails else ''
    template=PCRTemplate.from_record(rec,source_file='/synthetic/template.sgene',
                    project=SequenceProject.create('source',seq,'linear'))
    return rec,simulate_pcr(template,ft+seq[100:120],rt+rc(seq[300:320])),ft,rt


def oracle(template,primers,k):
    """Slow exhaustive footprint search independent of seed/find enumeration."""
    seq=template.sequence;n=len(seq);sites={}
    for name,primer in zip(('F','R'),primers):
        for direction in (1,-1):
            for start in range(n):
                for size in range(k,min(len(primer),n)+1):
                    if template.topology=='linear' and start+size>n:continue
                    fragment=''.join(seq[(start+j)%n] for j in range(size))
                    if (fragment if direction==1 else rc(fragment))!=primer[-size:]:continue
                    anchor=(start+size)%n if direction==1 else start
                    key=name,direction,anchor
                    if key not in sites or sites[key][3]<size:
                        sites[key]=(name,direction,start,size,primer[:-size],primer)
    products=[]
    for left in sites.values():
        if left[1]!=1:continue
        for right in sites.values():
            if right[1]!=-1:continue
            gap=right[2]-left[2]-left[3]
            if template.topology=='circular':gap%=n
            if gap<0:continue
            span=left[3]+gap+right[3]
            if template.topology=='circular' and span>n:continue
            covered=''.join(seq[(left[2]+j)%n] for j in range(span))
            products.append((left[0],left[2],left[3],right[0],right[2],right[3],left[4]+covered+rc(right[4])))
    return sorted(products)


@pytest.mark.parametrize('circular',[False,True])
@pytest.mark.parametrize('seed',range(4))
def test_exhaustive_enumeration_matches_independent_oracle(circular,seed):
    rng=random.Random(seed)
    seq=''.join(rng.choice('ACGT') for _ in range(80))
    seq=seq[:40]+seq[5:22]+seq[57:]
    template=PCRTemplate(seq,'circular' if circular else 'linear')
    primers=('GGC'+seq[5:22], 'CCA'+rc(seq[55:72]))
    report=simulate_pcr(template,*primers,PCRParameters(10))
    actual=sorted((p.forward.input_name,p.forward.start0,p.forward.length,p.reverse.input_name,
                   p.reverse.start0,p.reverse.length,p.sequence) for p in report.products)
    assert actual==oracle(template,primers,10)


@pytest.mark.parametrize('tails',[False,True])
def test_complete_sequence_and_pydna_single_product(tails):
    rec,report,ft,rt=simple_report(tails)
    assert len(report.products)==1
    product=report.products[0]
    assert product.sequence==ft+str(rec.seq[100:320])+rc(rt)
    assert product.forward.length==product.reverse.length==20
    assert product.forward.tail_5prime==ft and product.reverse.tail_5prime==rt
    from pydna.amplify import pcr
    from pydna.dseqrecord import Dseqrecord
    expected=pcr(*report.primers,Dseqrecord(str(rec.seq)),limit=13)
    assert str(expected.seq).upper()==product.sequence


def test_circular_origin_product_and_binding_origin():
    rec=fixture_record(True);seq=str(rec.seq)
    template=PCRTemplate.from_record(rec)
    report=simulate_pcr(template,seq[750:770],rc(seq[40:60]))
    assert len(report.products)==1
    assert report.products[0].sequence==seq[750:]+seq[:60]
    assert not simulate_pcr(replace(template,topology='linear'),*report.primers).products
    crossing=simulate_pcr(template,seq[790:]+seq[:10],rc(seq[40:60]))
    assert crossing.products[0].forward.intervals(len(seq))==((790,800),(0,10))
    assert crossing.products[0].sequence==seq[790:]+seq[:60]


def test_multiple_swapped_and_same_input_products():
    rec=fixture_record();seq=str(rec.seq)
    repeated=seq[:400]+seq[100:320]+seq[620:]
    report=simulate_pcr(PCRTemplate(repeated),seq[100:120],rc(seq[300:320]))
    assert len(report.products)==3
    assert len({p.sequence for p in report.products})<3  # same sequences, distinct provenance
    assert len({p.product_id for p in report.products})==3
    swapped=simulate_pcr(PCRTemplate(rc(seq)),seq[100:120],rc(seq[300:320]))
    assert swapped.products[0].forward.input_name=='R'
    assert swapped.products[0].reverse.input_name=='F'
    pal='ACGTACGTACGTACGT'
    self_pair=simulate_pcr(PCRTemplate(pal+'TTAA'*10+pal),'ACGTACGTACGTACGT','GGGGGGGGGGGGG')
    assert any(p.forward.input_name==p.reverse.input_name=='F' for p in self_pair.products)


def test_overlapping_anchors_are_not_lost_and_no_product_reasons():
    report=simulate_pcr(PCRTemplate('A'*24+'CGCG'),'A'*15,'C'*15)
    plus=[b for b in report.bindings if b.input_name=='F' and b.direction==1]
    assert len(plus)==12  # every minimum 13-mer endpoint, including overlaps
    assert not report.products and '正向结合位点' in report.message


@pytest.mark.parametrize('params',[
    PCRParameters(max_products=1),PCRParameters(max_binding_sites=1),
    PCRParameters(max_template_length=5),PCRParameters(max_total_product_bases=5),
])
def test_resource_failures_do_not_return_truncated_results(params):
    with pytest.raises(ValueError,match='上限'):
        simulate_pcr(PCRTemplate('ACGT'*20),'ACGT'*5,'ACGT'*5,params)


@pytest.mark.parametrize('bad',['','ACGUN','ACGTN','>one\nACGT\n>two\nACGT'])
def test_invalid_input_rejected(bad):
    with pytest.raises(ValueError):normalize_dna(bad)


def test_cancelled_core_never_delivers_partial_report():
    token=CancellationToken();token.cancel()
    with pytest.raises(TaskCancelled):simulate_pcr(PCRTemplate('ACGT'*20),'ACGT'*5,'ACGT'*5,cancellation_token=token)


def test_annotation_audit_tail_shift_and_source_immutability(tmp_path):
    rec,report,ft,rt=simple_report(True);original=deepcopy(rec)
    product,project,workspace=product_document(report,0)
    audit=product.annotations[PROVENANCE_KEY]['annotation_audit']
    assert [a['status'] for a in audit[:2]]==['preserved','preserved']
    assert audit[2]['reason']=='partially_covered_not_copied'
    assert audit[3]['reason']=='unsupported_or_fuzzy_location'
    assert audit[4]['reason']=='coordinate_dependent_translation_qualifier'
    for original_feature,migrated in zip(rec.features[:2],product.features[:2]):
        assert str(original_feature.extract(rec.seq))==str(migrated.extract(product.seq))
        assert migrated.qualifiers==original_feature.qualifiers
        assert int(migrated.location.start)==int(original_feature.location.start)-100+len(ft)
    assert product.features[1].location.strand==-1
    assert rec.seq==original.seq and rec.features==original.features
    assert product.annotations['topology']=='linear'
    assert len(workspace.primers)==2
    assert workspace.primers[0].start0==len(ft) and workspace.primers[0].end0==len(ft)+20
    assert workspace.primers[0].source_version==project.current.version_id
    path=tmp_path/'完整产物.sgene';save_product(report,0,str(path))
    restored,newproject,objects=import_sgene_document(str(path))
    assert restored.seq==product.seq and restored.features==product.features
    assert restored.annotations[PROVENANCE_KEY]['model']==MODEL
    assert newproject.current.topology=='linear' and len(objects.primers)==2
    assert '序列一致' in provenance_summary(restored)
    restored.seq=Seq('T'+str(restored.seq)[1:])
    assert '已编辑' in provenance_summary(restored)
    corrupt=deepcopy(product);corrupt.annotations[PROVENANCE_KEY]['template']['sequence_sha256']='wrong'
    assert '无效' in provenance_summary(corrupt)


def test_origin_positive_and_negative_feature_preservation():
    rec=fixture_record(True);seq=str(rec.seq)
    report=simulate_pcr(PCRTemplate.from_record(rec),seq[750:770],rc(seq[40:60]))
    product,_,_=product_document(report,0)
    for original in rec.features[5:]:
        matched=next(f for f in product.features if f.qualifiers.get('label')==original.qualifiers['label'])
        assert str(matched.extract(product.seq))==str(original.extract(rec.seq))
        assert matched.location.strand==original.location.strand


@pytest.mark.parametrize('mutation', ['coordinate','index','parameters'])
def test_provenance_rejects_inconsistent_derivation_even_when_hashes_match(mutation):
    _,report,_,_=simple_report(True)
    rec,_,_=product_document(report,0)
    data=rec.annotations[PROVENANCE_KEY]
    if mutation=='coordinate':data['product']['forward']['start0']+=1
    elif mutation=='index':data['selected_index0']=data['candidate_count']
    else:data['parameters']['min_anneal']=60
    assert '无效' in provenance_summary(rec)


@pytest.fixture
def dialog():
    rec,report,_,_=simple_report()
    d=PCRDialog(template_record=rec,source_file='/synthetic/template.sgene')
    d._primer_f_input.setText(report.primers[0]);d._primer_r_input.setText(report.primers[1])
    yield d
    d.close();d.deleteLater()


def test_ui_full_sequence_map_input_invalidation_and_no_product(dialog):
    dialog._run();assert dialog._save_button.isEnabled()
    sequence=dialog._report.products[0].sequence
    assert sequence in dialog._result_view.toPlainText().replace('\n','')
    assert len(dialog._map._record.seq)==len(sequence)
    assert dialog._model.rowCount()==1
    dialog._min_anneal.setValue(14)
    assert dialog._report is None and not dialog._save_button.isEnabled() and dialog.backfill_result() is None
    dialog._primer_f_input.setText('C'*20);dialog._primer_r_input.setText('C'*20)
    dialog._run();assert not dialog._report.products and not dialog._save_button.isEnabled()


def test_ui_save_cancel_failed_overwrite_guard_and_roundtrip(dialog,tmp_path,monkeypatch):
    dialog._run()
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:('', ''))
    dialog._save(False);assert dialog._report is not None
    assert not list(tmp_path.iterdir())
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:(str(tmp_path/'missing'/'product.sgene'),''))
    dialog._save(False);assert '保存失败' in dialog._status.text()
    warned=[];monkeypatch.setattr(QMessageBox,'warning',lambda *a:warned.append(a[1]))
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:('/synthetic/template.sgene',''))
    dialog._save(False);assert warned
    path=tmp_path/'product.sgene'
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:(str(path),''))
    dialog._save(False);assert path.exists() and dialog._open_product_path is None
    rec,_,_=import_sgene_document(str(path));assert 'PCR 来源' in provenance_summary(rec)
    dialog._save(True);assert dialog._open_product_path==str(path)


def test_modified_template_detaches_source_and_backfill(dialog):
    old=dialog._template_input.toPlainText()
    dialog._template_input.setPlainText(('A' if old[0]!='A' else 'T')+old[1:])
    dialog._run();assert dialog._report.template.source_file==''
    assert dialog._report.template.features_json=='[]'
    assert dialog.backfill_result() is None


def test_multilist_selection_changes_exact_saved_product(tmp_path,monkeypatch):
    rec=fixture_record();seq=str(rec.seq)
    repeat=seq[:400]+seq[100:320]+seq[620:]
    d=PCRDialog(template_seq=repeat)
    d._primer_f_input.setText(seq[100:120]);d._primer_r_input.setText(rc(seq[300:320]));d._run()
    assert d._model.rowCount()==3
    d._products.setCurrentIndex(d._model.index(1))
    expected=d._report.products[1].sequence
    path=tmp_path/'chosen.sgene';monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:(str(path),''))
    d._save(False)
    rec,_,_=import_sgene_document(str(path));assert str(rec.seq)==expected
    assert rec.annotations[PROVENANCE_KEY]['selected_index0']==1
    d.close();d.deleteLater()


def wait_worker(d,timeout=3):
    import time
    deadline=time.monotonic()+timeout
    while d._worker is not None and d._worker.isRunning() and time.monotonic()<deadline:
        QApplication.processEvents();time.sleep(.005)
    QApplication.processEvents()
    assert not d._worker.isRunning()


def test_background_run_and_cooperative_cancel_close(dialog,monkeypatch):
    dialog._start();wait_worker(dialog)
    assert dialog._report is not None and dialog._save_button.isEnabled()
    import sproutgene.ui.pcr_dialog as module
    def slow(*args):
        import time
        token=args[-1]
        while True:
            time.sleep(.002);token.raise_if_cancelled()
    monkeypatch.setattr(module,'simulate_pcr',slow)
    dialog._start();assert dialog._worker.isRunning()
    dialog.cancel();wait_worker(dialog)
    assert dialog._report is None and not dialog._save_button.isEnabled()
    dialog._start();dialog.reject();assert dialog._closing
    wait_worker(dialog)
    assert dialog.result()==QDialog.DialogCode.Rejected


def test_main_dialog_cancel_does_not_backfill_and_product_open_keeps_dirty_source(tmp_path,monkeypatch):
    rec=fixture_record();source=tmp_path/'source.sgene';export_sgene(rec,str(source))
    w=MainWindow();assert w._open_file(str(source));original=deepcopy(w._record)
    def cancelled(d):
        d._primer_f_input.setText(str(rec.seq[100:120]));d._primer_r_input.setText(rc(str(rec.seq[300:320])))
        d._run();return QDialog.DialogCode.Rejected
    dialog = w._on_pcr()
    dialog.done(cancelled(dialog))
    assert w._record.features==original.features and not w._is_modified()
    path=tmp_path/'saved.sgene'
    def saved(d):
        d._primer_f_input.setText(str(rec.seq[100:120]));d._primer_r_input.setText(rc(str(rec.seq[300:320])))
        d._run();save_product(d._report,0,str(path));d._open_product_path=str(path)
        return QDialog.DialogCode.Accepted
    def open_saved():
        dialog = w._on_pcr()
        dialog.done(saved(dialog))
    w._saved_sequence='different';assert w._is_modified()
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**kw:QMessageBox.StandardButton.Cancel)
    open_saved()
    assert w._current_file==str(path) and not w._is_modified() and path.exists()
    assert len(w._sessions)==2
    w._document_tabs.setCurrentIndex(0)
    assert w._current_file==str(source) and w._is_modified()
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**kw:QMessageBox.StandardButton.Discard)
    open_saved();assert w._current_file==str(path) and not w._is_modified()
    assert 'PCR 来源' in w._info_view.toPlainText()
    assert w._record.annotations['topology']=='linear'
    assert w._sequence_search_action.isEnabled()
    assert len(w._design_workspace.primers)==2
    w.close();w.deleteLater()
