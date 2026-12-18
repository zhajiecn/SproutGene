"""C2–C4 independent path/state, compact archive and resource acceptance."""
from copy import deepcopy
from dataclasses import replace
import itertools,json,random,threading,time,zlib
from pathlib import Path
import pytest
from sproutgene.core.sanger_consensus_models import (MappingParameters,MappingLimits,ReferenceSnapshot,MappingRun,ConsensusValidationError,CompactCandidate,VALIDATION_CHECK)
from sproutgene.core.sanger_reference_mapping import (_Budget,_matrix,_matrix_storage,map_reads,map_reads_capacity,capacity_limits)
from sproutgene.core.sanger_alignment_scores import (CheckpointOptions,ScoreGuard,ScoreStatistics,DenseScoreAccess,CheckpointScoreAccess,ScoreStorageError)
from sproutgene.core.sanger_spooled_scores import SpooledScoreAccess
from sproutgene.core.sanger_consensus import build_consensus,ConsensusRun,make_read_decision
from sproutgene.core.tasks import CancellationToken,TaskCancelled
from scripts.g5_consensus_capacity_baseline import text_read,load_cases,request
from scripts.g5_consensus_mapping_oracle import exhaustive_fitting
FROZEN=json.loads((Path(__file__).parent/'fixtures/g5_consensus_mapping/affine_cases.json').read_text())

def signatures(run):
 return {(c.reference_start_lifted0,c.reference_span,c.strand,''.join(col.operation for col in c.columns)):c.score for p in run.placements for c in p.candidates}

@pytest.mark.parametrize('backend',[CheckpointScoreAccess,SpooledScoreAccess])
@pytest.mark.parametrize('interval',[1,2,31,32,33,64])
@pytest.mark.parametrize('shape',['integer','fractional','large'])
@pytest.mark.parametrize('strand',[1,-1])
def test_native_all_states_and_tail(backend,interval,shape,strand):
 rng=random.Random(123);ref=''.join(rng.choice('ACGTN') for _ in range(71));q=ref[:15]+ref[25:]+'ACN'
 p=MappingParameters()
 if shape=='fractional':p=replace(p,match=1.25,mismatch=-1.75,gap_open=-2.5,gap_extend=-.5)
 if shape=='large':p=replace(p,match=1000000)
 lim=MappingLimits();budget=_Budget(lim,CancellationToken(),None);s=ScoreStatistics();opts=CheckpointOptions(interval=interval,native=True,cache_blocks=2)
 code,_=_matrix_storage(len(q),len(ref),p);native=backend(ref,q,p,strand,code,ScoreGuard(opts,budget,s));arrays,w=_matrix(ref,q,p,_Budget(lim,CancellationToken(),None));dense=DenseScoreAccess(strand,arrays,w)
 try:
  for i in range(len(q)+1):
   for j in range(len(ref)+1):
    for state in (0,1,2):assert native.get(strand,state,i,j)==dense.get(strand,state,i,j)
  assert native.endpoint_upper()==dense.endpoint_upper()
 finally:native.close();dense.close()
 assert s.resident_score_bytes==s.resident_spool_bytes==0
 assert s.scan_updates==3*len(ref)*len(q)
 if backend is SpooledScoreAccess:assert s.recompute_updates==0

@pytest.mark.parametrize('case',FROZEN['cases'],ids=lambda c:c['id'])
def test_compact_all_frozen_paths_against_independent_exhaustive(case):
 p=MappingParameters(**FROZEN['parameters']);ref=ReferenceSnapshot.create(case['reference'],topology=case['topology']);read=text_read(case['query'],case['id'])
 result=map_reads_capacity(ref,[read],parameters=p)
 assert result.complete,result.reason
 assert signatures(result)==exhaustive_fitting(case['reference'],case['query'],case['topology'],p.to_dict())
 wire=result.to_dict();assert MappingRun.from_dict(wire)==result
 assert 'columns' not in json.dumps(wire['placements'])

@pytest.mark.parametrize('ref,query,topology',[( ''.join(r),''.join(q),t) for r in itertools.product('ACN',repeat=3) for q in itertools.product('ACN',repeat=2) for t in ('linear','circular')])
def test_native_compact_486_small_spaces(ref,query,topology):
 p=MappingParameters(**FROZEN['parameters']);run=map_reads_capacity(ReferenceSnapshot.create(ref,topology=topology),[text_read(query,'tiny')],parameters=p)
 assert run.complete,run.reason
 assert signatures(run)==exhaustive_fitting(ref,query,topology,p.to_dict())

@pytest.mark.parametrize('case',[c for c in load_cases() if c['kind']=='text' and c['expected_status']=='completed'],ids=lambda c:c['id'])
def test_all_frozen_capacity_groups_and_legacy_roundtrip(case):
 ref,reads,p,lim=request(case);old=map_reads(ref,reads,parameters=p,limits=lim);new=map_reads_capacity(ref,reads,parameters=p,limits=replace(capacity_limits(),max_candidates=min(lim.max_candidates,4096)))
 assert old.complete and new.complete,(old.reason,new.reason)
 assert signatures(new)==signatures(old)
 assert MappingRun.from_dict(old.to_dict())==old
 assert MappingRun.from_dict(new.to_dict())==new
 assert [list(c.columns) for p in new.placements for c in p.candidates] and all(isinstance(c,CompactCandidate) for p in new.placements for c in p.candidates) if any(p.candidates for p in new.placements) else True

@pytest.mark.parametrize('defect',['count','group','digest','version','missing','operation','score','binding','truth_type'])
def test_corruption_rejected_even_if_collection_hash_recomputed(defect):
 ref=ReferenceSnapshot.create('ACGTACGT');read=text_read('ACGT','corrupt');p=MappingParameters(min_aligned_bases=3,min_identity=.5,near_score_delta=0)
 run=map_reads_capacity(ref,[read],parameters=p);v=deepcopy(run.to_dict());c=v['placements'][0]['candidates'][0]
 if defect=='count':v['candidate_sets'][0]['path_count']+=1
 elif defect=='group':v['candidate_sets'][0]['group_count']+=1
 elif defect=='digest':v['candidate_sets'][0]['sha256']='0'*64
 elif defect=='version':v['schema_version']=99
 elif defect=='missing':v['placements'][0]['candidates'].pop()
 elif defect=='operation':c['cigar']='4X';c['matches']=0;c['mismatches']=4
 elif defect=='score':c['score']+=2
 elif defect=='binding':c['read_id']=ref.project_id
 else:v['candidate_sets'][0]['search_complete']=1
 if defect in ('operation','score','binding'):v['candidate_sets']=MappingRun._sets(v['placements'])
 with pytest.raises((ConsensusValidationError,ValueError,KeyError)):MappingRun.from_dict(v)

@pytest.mark.parametrize('stage',['matrix','traceback'])
def test_cancel_native_scan_or_path_discards_pages(stage):
 token=CancellationToken();ref=ReferenceSnapshot.create('ACGT'*40,topology='circular');p=MappingParameters(min_aligned_bases=4,min_identity=.5)
 def progress(_,where,fraction):
  if where==stage:token.cancel()
 s=ScoreStatistics();run=map_reads_capacity(ref,[text_read('ACGT'*10,'cancel')],parameters=p,cancellation=token,progress=progress,statistics=s)
 assert not run.complete and run.status=='cancelled' and not run.can_continue
 assert not any(x.candidates for x in run.placements)
 assert s.resident_score_bytes==s.resident_spool_bytes==0

@pytest.mark.parametrize('limits',[replace(capacity_limits(),max_candidates=1),replace(capacity_limits(),max_traceback_nodes=1),replace(capacity_limits(),max_frontier_nodes=1),replace(capacity_limits(),max_matrix_bytes=1),replace(capacity_limits(),max_direction_cells=1),replace(capacity_limits(),max_total_cells=1),replace(capacity_limits(),max_evidence_bytes=1),replace(capacity_limits(),read_timeout_seconds=.000001)])
def test_limits_preserve_incomplete_gate(limits):
 run=map_reads_capacity(ReferenceSnapshot.create('ACGT'*10),[text_read('ACGTACGT','limits')],parameters=MappingParameters(min_aligned_bases=4),limits=limits)
 assert not run.complete and run.status in ('resource_limited','timed_out')
 assert not build_consensus(run).can_save


def test_selected_path_is_self_contained_and_legacy_decision_not_guessed():
 ref=ReferenceSnapshot.create('ACGTACGT');read=text_read('ACGT','persist');p=MappingParameters(min_aligned_bases=4,near_score_delta=0)
 old=map_reads(ref,[read],parameters=p);new=map_reads_capacity(ref,[read],parameters=p);assert new.placements[0].status=='ambiguous'
 assert {c.candidate_id for c in old.placements[0].candidates}.isdisjoint({c.candidate_id for c in new.placements[0].candidates})
 d=make_read_decision(new,read.read_id,new.placements[0].candidates[-1].candidate_id,'explicit path reason')
 run=build_consensus(new,decisions=[d]);assert run.can_save and ConsensusRun.from_dict(run.to_dict())==run
 assert run.product.sequence.count('N')==4
 bad=make_read_decision(old,read.read_id,old.placements[0].candidates[0].candidate_id,'old decision')
 with pytest.raises(ConsensusValidationError):build_consensus(new,decisions=[bad])


def test_spool_corruption_and_owned_file_cleanup():
 ref='ACGTTGCATAGC'*5;q=ref[:35];p=MappingParameters();s=ScoreStatistics();budget=_Budget(MappingLimits(),CancellationToken(),None)
 access=SpooledScoreAccess(ref,q,p,1,'f',ScoreGuard(CheckpointOptions(interval=8,native=True),budget,s))
 access._spool.seek(access._index[0,0][2]);access._spool.write(b'X')
 with pytest.raises((ScoreStorageError,zlib.error)):access.get(1,0,2,3)
 access.close();assert access._spool.closed and s.resident_score_bytes==s.resident_spool_bytes==0


def test_archive_validation_cooperative_cancel():
 ref=ReferenceSnapshot.create('ACGT'*8);p=MappingParameters(min_aligned_bases=4,near_score_delta=0);run=map_reads_capacity(ref,[text_read('ACGT','verify')],parameters=p);token=CancellationToken();token.cancel();ctx=VALIDATION_CHECK.set(token.raise_if_cancelled)
 try:
  with pytest.raises(TaskCancelled):MappingRun.from_dict(run.to_dict())
 finally:VALIDATION_CHECK.reset(ctx)

@pytest.mark.parametrize('interval',[2,31,32,33])
@pytest.mark.parametrize('fractional',[False,True])
def test_tile_column_boundaries_and_random_access(interval,fractional):
 rng=random.Random(72);ref=''.join(rng.choice('ACGTN') for _ in range(530));query=ref[235:270]+ref[273:299]
 p=MappingParameters() if not fractional else MappingParameters(match=1.5,gap_open=-3.25,gap_extend=-.75)
 stats=ScoreStatistics();budget=_Budget(capacity_limits(),CancellationToken(),None);options=CheckpointOptions(interval=interval,native=True,cache_blocks=3)
 code,_=_matrix_storage(len(query),len(ref),p);access=SpooledScoreAccess(ref,query,p,-1,code,ScoreGuard(options,budget,stats));arrays,width=_matrix(ref,query,p,_Budget(MappingLimits(),CancellationToken(),None))
 try:
  coords=[(i,j) for i in range(len(query)+1) for j in [0,1,254,255,256,257,510,511,512,513,529,530]];rng.shuffle(coords)
  for i,j in coords:
   for state in (0,1,2):assert access.get(-1,state,i,j)==arrays[state][i*width+j]
 finally:access.close()
 assert stats.resident_score_bytes==stats.resident_spool_bytes==0

@pytest.mark.parametrize('delta',[0,3,4,4.5])
def test_deterministic_corridor_preserves_every_near_path(delta):
 rng=random.Random(17);prefix=''.join(rng.choice('ACGT') for _ in range(95));ref=prefix+'AAAACGTTGAC';query=prefix+'AAACGTTGAC'
 p=MappingParameters(min_aligned_bases=50,near_score_delta=delta)
 a=map_reads(ReferenceSnapshot.create(ref),[text_read(query,'jump')],parameters=p)
 b=map_reads_capacity(a.reference,a.reads,parameters=p)
 assert a.complete and b.complete and signatures(a)==signatures(b)
