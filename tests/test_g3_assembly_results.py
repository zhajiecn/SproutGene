"""Scientific geometry, provenance, lifecycle and actual document regressions."""
from dataclasses import replace
import json
from pathlib import Path
import threading
import time
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation,CompoundLocation,BeforePosition
from Bio.Restriction import EcoRI,BamHI,PstI
from PySide6.QtWidgets import QApplication,QFileDialog,QDialog
from sproutgene.core.assembly_results import *
from sproutgene.core.assembly_job import run_isolated
from sproutgene.core.enzymes import digest_sequence
from sproutgene.core.sgene_format import import_sgene
from sproutgene.core.tasks import CancellationToken,TaskCancelled
from sproutgene.ui.assembly_result_dialog import AssemblyResultDialog,FragmentEndsDialog

A='TTAAGAAGGAGATATACCGGATCC';B='ACCTCGAGTAATGAGTTAACTTAAG'

@pytest.fixture(scope='module')
def app():return QApplication.instance() or QApplication([])

def params(**kw):return AssemblyParameters(all_orders=False,allow_reverse=False,**kw)
def source(sequence,features=(),topology='linear'):
    rec=SeqRecord(Seq(sequence),id='origin',name='中文来源',features=list(features),annotations={'topology':topology})
    return rec

def digest(rec,enzymes):
    cuts=[(str(e),list(e.search(rec.seq,linear=rec.annotations['topology']=='linear'))) for e in enzymes]
    fragments=digest_sequence(str(rec.seq),len(rec),rec.annotations['topology']=='circular',cuts).fragments
    return [fragment_from_record(rec,i+1,digest_fragment=f) for i,f in enumerate(fragments)]

def wait(app,condition,seconds=5):
    deadline=time.monotonic()+seconds
    while time.monotonic()<deadline:
        app.processEvents()
        if condition():return
        time.sleep(.01)
    assert condition()

@pytest.mark.parametrize('topology',['linear','circular'])
def test_blunt_complete_sequence_and_junction_number(topology):
    r=simulate_assembly([manual_fragment('AACCGT',1),manual_fragment('TGCAGG',2)],params(topology=topology))
    p=r['products'][0];assert p['sequence']=='AACCGTTGCAGG';assert p['topology']==topology
    assert len(p['junctions'])==(2 if topology=='circular' else 1)

@pytest.mark.parametrize('enzyme',[EcoRI,PstI])
@pytest.mark.parametrize('topology',['linear','circular'])
def test_actual_5prime_and_3prime_digest_geometry(enzyme,topology):
    seq='ACCGT'+str(enzyme.site)+'CCGTATGC';rec=source(seq,topology=topology);fragments=digest(rec,[enzyme])
    report=simulate_assembly(fragments,params(topology=topology));p=report['products'][0]
    assert len(p['sequence'])==len(seq)
    assert p['sequence'] in seq*2
    assert p['watson']==p['sequence'];assert p['ovhg']==0

@pytest.mark.parametrize('kind,sequence,left,right,expected',[("5'",'ACGTTGC','', 'AATT','ACGTTGCAATTGCGT'),("3'",'ACGTAATT','', 'AATT','ACGTAATTGCGT')])
def test_sticky_linear_join_keeps_physical_strands(kind,sequence,left,right,expected):
    a=manual_fragment(sequence,1,right_type=kind,right=right)
    b=manual_fragment('AATTGCGT' if kind=="5'" else 'GCGT',2,left_type=kind,left='AATT')
    r=simulate_assembly([a,b],params(topology='linear'));assert r['products'][0]['sequence']==expected

def test_polarity_conflict_is_not_compatible():
    a=manual_fragment('ACGT',1,right_type="5'",right='AATT')
    b=manual_fragment('GCGT',2,left_type="3'",left='AATT')
    r=simulate_assembly([a,b],params(topology='linear'));assert not r['products'];assert '极性' in r['message']

def test_reverse_fragment_preserves_feature_orientation():
    rec=source('GCATCC', [SeqFeature(FeatureLocation(0,4,strand=1),type='CDS',qualifiers={'label':['中文 CDS']})])
    b=replace(fragment_from_record(rec,2),fragment_id='F2')
    a=manual_fragment('ACGT',1)
    r=simulate_assembly([a,b],AssemblyParameters(topology='linear',all_orders=False,allow_reverse=True))
    index=next(i for i,p in enumerate(r['products']) if p['route']==[{'fragment_id':'F1','direction':1,'retained':'complete double strand'},{'fragment_id':'F2','direction':-1,'retained':'complete double strand'}])
    p,_,_=product_document(r,index)
    assert str(p.seq)=='ACGTGGATGC';assert p.features[0].location.strand==-1
    assert str(p.features[0].extract(p.seq))=='GCAT'

def test_circular_digest_roundtrip_origin_and_chinese_annotations():
    seq='AAAAAGAATTCAAAACCCCGGGGAAAAGGATCCGGGGTTTT'
    rec=source(seq,[SeqFeature(FeatureLocation(12,20,strand=-1),type='CDS',qualifiers={'label':['中文']}),
             SeqFeature(CompoundLocation([FeatureLocation(33,len(seq),strand=1),FeatureLocation(0,4,strand=1)]),type='misc_feature')],topology='circular')
    r=simulate_assembly(digest(rec,[EcoRI,BamHI]),params());p,_,_=product_document(r,0)
    assert len(p)==len(rec);assert len(p.features)==2
    assert sorted(str(f.extract(p.seq)) for f in p.features)==sorted(str(f.extract(rec.seq)) for f in rec.features)

def test_partial_fuzzy_special_qualifiers_not_faked():
    seq=A+'C'*25+B
    rec=source(seq,[SeqFeature(FeatureLocation(0,len(seq),strand=1),type='CDS'),
            SeqFeature(FeatureLocation(BeforePosition(1),4),type='misc_feature'),
            SeqFeature(FeatureLocation(3,9),type='CDS',qualifiers={'transl_except':['(pos:4..6,aa:Sec)']})],topology='circular')
    r=simulate_assembly([fragment_from_record(rec),manual_fragment(A+'T'*30+B,2)],params(mode='gibson'))
    assert r['products'];assert not r['products'][0]['features']
    assert all(a['status']=='omitted' for a in r['products'][0]['annotation_audit'])

@pytest.mark.parametrize('topology',['linear','circular'])
def test_gibson_result_topology_and_no_implicit_circularization(topology):
    rec=source(A+B,topology=topology);frags=[fragment_from_record(rec),manual_fragment(A+'T'*30+B,2)]
    r=simulate_assembly(frags,params(mode='gibson'))
    assert bool(r['products'])==(topology=='circular')
    if r['products']:
        p=r['products'][0];assert len(p['sequence'])==79;assert p['junctions'][0]['overlap_sequence']==A
        assert all('retained_sequence' in f for f in p['route'])

def test_gibson_linear_overlap_deduplicated_once():
    f=[manual_fragment('GCGT'+A,1),manual_fragment(A+'CCAT',2)]
    r=simulate_assembly(f,params(mode='gibson',topology='linear'));assert len(r['products'])==1
    assert r['products'][0]['sequence']=='GCGT'+A+'CCAT'

def test_repeated_homology_all_schemes_and_unique_sources():
    f=[manual_fragment(A+'C'*12+B+'G'*12+A+B,1,topology='circular'),manual_fragment(A+'T'*30+B,2)]
    r=simulate_assembly(f,params(mode='gibson'));assert len(r['products'])==4
    assert sorted(len(p['sequence']) for p in r['products'])==[79,91,140,152]
    assert all({s['fragment_id'] for s in p['route']}=={'F1','F2'} for p in r['products'])

def test_all_orders_and_circle_symmetry():
    f=[manual_fragment(s,i+1) for i,s in enumerate(('ACG','GTT','CCA'))]
    r=simulate_assembly(f,AssemblyParameters(allow_reverse=False));assert len(r['products'])==2
    assert len(simulate_assembly(f,params())['products'])==1

@pytest.mark.parametrize('change',[{'max_schemes':1},{'max_product_bases':1},{'max_fragments':1},{'max_input_bases':1}])
def test_resource_limits_reject_partial_results(change):
    with pytest.raises(ValueError):simulate_assembly([manual_fragment('ACGT',1),manual_fragment('GCAT',2)],AssemblyParameters(topology='linear',**change))

@pytest.mark.parametrize('sequence',['','ACGN','ACGU','>name\nACGT'])
def test_invalid_inputs(sequence):
    with pytest.raises(ValueError):manual_fragment(sequence)

def test_cancel_and_worker_failure(tmp_path):
    t=CancellationToken();t.cancel()
    with pytest.raises(TaskCancelled):simulate_assembly([manual_fragment('ACGT')],cancellation_token=t)
    with pytest.raises(TaskCancelled):run_isolated([manual_fragment('ACGT')],params(mode='gibson'),t)
    with pytest.raises(ValueError,match='至少两个'):run_isolated([manual_fragment('ACGT')],params(mode='gibson'))
    with pytest.raises(ValueError,match='上限'):run_isolated([manual_fragment(A,1),manual_fragment(B,2)],params(mode='gibson'),timeout=0)

def test_cancel_isolated_process_during_graph_start():
    t=CancellationToken();timer=threading.Timer(.04,t.cancel);timer.start();started=time.monotonic()
    try:
        with pytest.raises(TaskCancelled):run_isolated([manual_fragment(A,1),manual_fragment(B,2)],params(mode='gibson'),t)
    finally:timer.cancel()
    assert time.monotonic()-started<2

def test_real_saved_document_reopens_independently_and_preserves_ends(tmp_path):
    f=manual_fragment('AATTACGC',1,left_type="5'",left='AATT')
    r=simulate_assembly([f],params(topology='linear'));path=tmp_path/'sticky.sgene';rec=save_product(r,0,path)
    opened=import_sgene(path);assert str(opened.seq)==str(rec.seq);assert opened.annotations==rec.annotations
    assert '一致' in provenance_summary(opened)
    f2=fragment_from_record(opened);assert f2.watson==f.watson and f2.crick==f.crick
    opened.seq=Seq('C'+str(opened.seq));assert '历史' in provenance_summary(opened)

def test_cannot_overwrite_source(tmp_path):
    path=tmp_path/'origin.sgene';path.write_text('keep')
    f=fragment_from_record(source('ACGT'),source_file=str(path))
    r=simulate_assembly([f],params(topology='linear'))
    with pytest.raises(ValueError,match='来源'):save_product(r,0,path)
    assert path.read_text()=='keep'

def test_ui_all_schemes_selection_sequence_and_map(app):
    d=AssemblyResultDialog(mode='gibson',fragment_sources=[{'label':'circular','sequence':A+'C'*12+B+'G'*12+A+B,'topology':'circular'}])
    d._source_list.item(0).setSelected(True);d._append_selected_sources()
    d._seq_input.setPlainText(d._seq_input.toPlainText()+'\n\n'+A+'T'*30+B);d._run()
    assert d._model.rowCount()==4;assert d._save_button.isEnabled()
    d._products.setCurrentIndex(d._model.index(3));assert d._selected_index==3
    assert d._report['products'][3]['sequence'] in d._result_view.toPlainText().replace('\n','')
    assert d._map.currentIndex()==1
    d._topology.setCurrentIndex(1);assert d._report is None;assert not d._save_button.isEnabled();d.reject()

def test_edit_import_detaches_annotations_permanently(app):
    f=fragment_from_record(source('ACGT',[SeqFeature(FeatureLocation(0,3),type='CDS')]))
    d=AssemblyResultDialog(fragment_sources=[{'label':'source','sequence':'ACGT','snapshot':asdict(f)}]);d._source_list.item(0).setSelected(True);d._append_selected_sources()
    assert d._fragments()[0].features_json!='[]'
    d._seq_input.setPlainText('ACGA');d._seq_input.setPlainText('ACGT');assert d._fragments()[0].features_json=='[]';d.reject()

def test_ui_save_cancel_failure_and_actual_reopen(app,tmp_path,monkeypatch):
    d=AssemblyResultDialog(mode='ligation');d._seq_input.setPlainText('ACGT\n\nGGCC');d._topology.setCurrentIndex(1);d._run()
    report=d._report;monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:('',''));d._save(True)
    assert d._report is report and d._open_product_path is None
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:(str(tmp_path/'missing'/'x.sgene'),''));d._save(False)
    assert '失败' in d._status.text()
    path=tmp_path/'product.sgene';monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *a:(str(path),''));d._save(True)
    assert d._open_product_path==str(path);assert '一致' in provenance_summary(import_sgene(path))

def test_ui_worker_delivery_close_and_cancel(app):
    d=AssemblyResultDialog(mode='gibson');d._seq_input.setPlainText('GCGT'+A+'\n\n'+A+'CCAT');d._topology.setCurrentIndex(1);d._start()
    wait(app, lambda: d._worker._ui_completed and not d._worker.isRunning());assert d._report and d._save_button.isEnabled();d.reject()
    d=AssemblyResultDialog(mode='gibson');d._seq_input.setPlainText(A+'\n\n'+B);d._start();d.reject()
    wait(app, lambda: d._worker._ui_completed and not d._worker.isRunning());assert d._report is None;assert d._closing;assert not d._save_button.isEnabled()

def test_ends_editor_validation_and_cancel(app):
    f=manual_fragment('ACGT');d=FragmentEndsDialog(f);d.types[0].setCurrentText("5'");d.tails[0].setText('GG');d._accept()
    assert d.error.text();assert d.fragment is f;d.reject()

def test_history_validation_rejects_forged_route():
    r=simulate_assembly([manual_fragment('ACGT',1),manual_fragment('GGCC',2)],params(topology='linear'))
    rec,_,_=product_document(r,0);rec.annotations[PROVENANCE_KEY]['product']['route'][1]['direction']=-1
    assert '无效' in provenance_summary(rec)

def test_gibson_history_verifies_overlaps_and_detects_tampering():
    r=simulate_assembly([manual_fragment('GGCC'+A,1),manual_fragment(A+'CCGG',2)],params(mode='gibson',topology='linear'))
    rec,_,_=product_document(r,0);assert '一致' in provenance_summary(rec)
    rec.annotations[PROVENANCE_KEY]['product']['junctions'][0]['overlap_sequence']='A'*len(A)
    assert '无效' in provenance_summary(rec)

def test_reverse_unstranded_full_feature_is_retained():
    f=fragment_from_record(source('GCCAT',[SeqFeature(FeatureLocation(0,4),type='misc_feature')]))
    r=simulate_assembly([f],AssemblyParameters(topology='linear',all_orders=False,allow_reverse=True))
    p=next(p for p in r['products'] if p['route'][0]['direction']==-1)
    assert len(p['features'])==1;assert p['annotation_audit'][0]['status']=='preserved'

def test_main_enzyme_button_routes_selected_fragments(app,monkeypatch):
    from sproutgene.ui.main_window import MainWindow
    w=MainWindow();rec=source('AAAAGAATTCCCCCGGATCCGGGG',topology='circular')
    fragments=digest_sequence(str(rec.seq),len(rec),True,[(str(e),list(e.search(rec.seq,linear=False))) for e in (EcoRI,BamHI)]).fragments
    w._record=rec;w._enzyme_panel._fragments=fragments
    captured=[];monkeypatch.setattr(w,'_show_assembly',lambda mode,sources,auto:captured.append((mode,sources,auto)))
    w._on_ligation(fragments)
    mode,sources,auto=captured[0];assert mode=='ligation' and auto and len(sources)==2
    assert all('snapshot' in s for s in sources)
    assert all(AssemblyFragment(**s['snapshot']).dseq().five_prime_end()[0]=="5'" for s in sources);w.close()

def test_source_version_change_and_stale_delivery_blocked(app):
    d=AssemblyResultDialog(mode='ligation',fragment_sources=[{'label':'source','sequence':'ACGT'}]);d._source_list.item(0).setSelected(True);d._append_selected_sources()
    d._source_valid=lambda:False;d._run();assert d._report is None;assert '源项目' in d._result_view.toPlainText();d.reject()

def test_main_reopen_edit_search_undo_and_save(app,tmp_path):
    from sproutgene.ui.main_window import MainWindow
    from sproutgene.core.sgene_format import export_sgene
    rec=source('GGCC'+A,[SeqFeature(FeatureLocation(1,4,strand=-1),type='misc_feature',qualifiers={'label':['反向']})])
    r=simulate_assembly([fragment_from_record(rec),manual_fragment(A+'CCGG',2)],params(mode='gibson',topology='linear'))
    path=tmp_path/'assembled.sgene';save_product(r,0,path)
    w=MainWindow();assert w._open_file(str(path));assert 'gibson 来源' in w._info_view.toPlainText()
    assert not w._is_modified() and w._sequence_search_action.isEnabled()
    before=str(w._record.seq);assert w._replace_sequence_range(0,1,'A');assert w._is_modified()
    assert '历史' in w._info_view.toPlainText();w._undo_stack.undo();assert str(w._record.seq)==before
    assert '一致' in provenance_summary(w._record)
    export_sgene(w._record,str(tmp_path/'again.sgene'),project=w._project_state,design_workspace=w._design_workspace)
    assert '一致' in provenance_summary(import_sgene(tmp_path/'again.sgene'));w.close()

def test_dirty_source_preserved_in_its_tab_when_product_opens(app,tmp_path,monkeypatch):
    from sproutgene.ui.main_window import MainWindow
    from sproutgene.core.sgene_format import export_sgene
    from PySide6.QtWidgets import QMessageBox
    original=tmp_path/'origin.sgene';export_sgene(source('ACGT'),str(original))
    w=MainWindow();assert w._open_file(str(original));w._replace_sequence_range(0,1,'T')
    product=tmp_path/'product.sgene'
    def saved(dialog):
        r=simulate_assembly([manual_fragment('AACCGG')],params(topology='linear'));save_product(r,0,product)
        dialog._open_product_path=str(product);return QDialog.DialogCode.Accepted
    def open_saved():
        dialog = w._on_gibson()
        dialog.done(saved(dialog))
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**kw:QMessageBox.StandardButton.Cancel)
    open_saved()
    assert w._current_file==str(product) and not w._is_modified() and product.exists()
    assert len(w._sessions)==2
    w._document_tabs.setCurrentIndex(0)
    assert w._current_file==str(original) and w._is_modified()
    monkeypatch.setattr(QMessageBox,'question',lambda *a,**kw:QMessageBox.StandardButton.Discard)
    open_saved();assert w._current_file==str(product) and not w._is_modified();w.close()

@pytest.mark.parametrize('kind',["5'","3'"])
def test_reopened_sticky_product_redigestion_preserves_outer_ends(kind,tmp_path):
    w='AATTACGTGGATCCACGT' if kind=="5'" else 'ACGTGGATCCACGT'
    f=manual_fragment(w,left_type=kind,left='AATT',right_type="5'",right='AGCT')
    r=simulate_assembly([f],params(topology='linear'));path=tmp_path/'physical.sgene';save_product(r,0,path)
    reopened=import_sgene(path);parts=digest(reopened,[BamHI]);joined=simulate_assembly(parts,params(topology='linear'))['products'][0]
    assert joined['watson']==f.watson and joined['crick']==f.crick and joined['ovhg']==f.ovhg
