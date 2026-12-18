"""Frozen double-stranded ligation/Gibson schemes and independent documents.

Pure core; Gibson's non-cooperative graph engine is isolated by assembly_job.
"""
from __future__ import annotations
from copy import deepcopy
from dataclasses import asdict,dataclass
from datetime import datetime,timezone
from hashlib import sha256
from itertools import permutations,product
from math import factorial,prod
import json
from uuid import uuid4

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import ExactPosition,CompoundLocation,FeatureLocation
from Bio import Restriction
from pydna.dseq import Dseq
from sproutgene.core.sgene_format import _serialize_feature,_deserialize_feature,export_sgene
from sproutgene.core.project_model import SequenceProject
from sproutgene.core.design_workspace import DesignWorkspace
from sproutgene.core.tasks import CancellationToken

MODEL='sproutgene.double_strand_assembly.v1'
PROVENANCE_KEY='sproutgene_assembly_result'
TAG='_sproutgene_assembly_origin'


def dna(raw):
    sequence=''.join(raw.split()).upper()
    if not sequence or set(sequence)-set('ACGT'):
        raise ValueError('片段只接受非空 A/T/C/G DNA；不推测 N 或单链未定义末端')
    return sequence


def rc(sequence):return str(Seq(sequence).reverse_complement())


@dataclass(frozen=True)
class AssemblyParameters:
    mode:str='ligation'
    topology:str='circular'
    min_overlap:int=20
    all_orders:bool=True
    allow_reverse:bool=True
    enzyme_name:str='BsaI'
    max_fragments:int=6
    max_input_bases:int=50_000
    max_schemes:int=500
    max_product_bases:int=5_000_000

    def __post_init__(self):
        if self.mode not in ('ligation','gibson','golden_gate') or self.topology not in ('linear','circular'):
            raise ValueError('不支持的组装方式或拓扑')
        if self.mode=='golden_gate' and self.enzyme_name not in ('BsaI','BbsI','BsmBI'):
            raise ValueError('仅支持 BsaI、BbsI、BsmBI 的完整酶切模型')
        if type(self.min_overlap) is not int or not 10<=self.min_overlap<=50:
            raise ValueError('最短同源区须为 10–50 bp')
        if type(self.all_orders) is not bool or type(self.allow_reverse) is not bool:
            raise ValueError('方向与顺序参数须为布尔值')
        if any(type(getattr(self,k)) is not int or getattr(self,k)<=0 for k in ('max_fragments','max_input_bases','max_schemes','max_product_bases')):
            raise ValueError('资源上限须为正整数')


@dataclass(frozen=True)
class AssemblyFragment:
    fragment_id:str
    name:str
    watson:str
    crick:str
    ovhg:int=0
    topology:str='linear'
    source_json:str='{}'
    features_json:str='[]'
    audit_json:str='[]'

    def __post_init__(self):
        if self.watson!=dna(self.watson) or self.crick!=dna(self.crick):raise ValueError('双链序列须已规范化')
        if self.topology not in ('linear','circular') or type(self.ovhg) is not int:raise ValueError('片段拓扑或端部偏移无效')
        if self.topology=='circular' and (self.ovhg or len(self.watson)!=len(self.crick)):
            raise ValueError('环状片段须完整闭合双链，无外部突出端')
        d=self.dseq()
        a,b=d.five_prime_end(),d.three_prime_end()
        if any(e[0]=='single' for e in (a,b)):raise ValueError('需要有共同双链区的 DNA 片段')
        # Validate all overlapping positions rather than trusting Dseq's constructor.
        complement=rc(self.crick)
        for i,c in enumerate(self.watson):
            j=i+self.ovhg
            if 0<=j<len(complement) and complement[j]!=c:raise ValueError('Watson / Crick 共同双链区不互补')
        if not isinstance(json.loads(self.source_json),dict) or not isinstance(json.loads(self.features_json),list):raise ValueError('来源/注释快照无效')

    def dseq(self):return Dseq(self.watson,self.crick,self.ovhg,circular=self.topology=='circular')
    @property
    def sequence(self):return str(self.dseq()).upper()


def manual_fragment(sequence,index=1,name='',left_type='blunt',left='',right_type='blunt',right='',topology='linear'):
    """Input is Watson 5'->3'; protruding strands also use their own 5'->3'."""
    w=dna(sequence);left=left.upper();right=right.upper()
    for kind,tail in ((left_type,left),(right_type,right)):
        if kind not in ('blunt',"5'","3'") or (kind=='blunt' and tail) or (kind!='blunt' and (not tail or tail!=dna(tail))):
            raise ValueError('平端不填突出序列；黏性末端须填写突出链 5′→3′ ATCG 序列')
    if topology=='circular' and (left_type!='blunt' or right_type!='blunt'):raise ValueError('环状片段没有外端')
    l=len(left) if left_type=="5'" else 0;r=len(right) if right_type=="3'" else 0
    if l+r>=len(w) or l and not w.startswith(left) or r and not w.endswith(right):
        raise ValueError('左 5′ / 右 3′ 突出序列须位于输入顶链对应端，并保留共同双链区')
    c=(right if right_type=="5'" else '')+rc(w[l:len(w)-r if r else len(w)])+(left if left_type=="3'" else '')
    ovhg=-l if l else len(left) if left_type=="3'" else 0
    return AssemblyFragment(f'F{index}',name or f'片段 {index}',w,c,ovhg,topology,
               json.dumps({'kind':'manual','input_watson':w,'ends_convention':'protruding strand 5to3'},ensure_ascii=False))


def _safe_features(record):
    safe=[];audit=[]
    for i,f in enumerate(record.features):
        parts=getattr(f.location,'parts',());reason=''
        if not parts or any(type(p.start) is not ExactPosition or type(p.end) is not ExactPosition or p.ref or p.ref_db
                             or not 0<=int(p.start)<int(p.end)<=len(record) for p in parts):reason='unsupported_or_fuzzy_location'
        elif isinstance(f.location,CompoundLocation) and f.location.operator!='join':reason='unsupported_location_operator'
        elif any(k in f.qualifiers for k in ('transl_except','ribosomal_slippage')):reason='coordinate_dependent_translation_qualifier'
        key=str(i)
        audit.append({'source_feature_index':i,'type':f.type,'key':key,'reason':reason,
                      'expected_sequence':str(f.extract(Seq(str(record.seq)))) if not reason else '',
                      'strandless':bool(parts) and all(p.strand is None for p in parts)})
        if not reason:
            copy=deepcopy(f);copy.qualifiers[TAG]=[key];safe.append(copy)
    return safe,audit


def fragment_from_record(record,index=1,*,source_file='',project=None,digest_fragment=None):
    from pydna.dseqrecord import Dseqrecord
    features,audit=_safe_features(record)
    parent=Dseqrecord(SeqRecord(Seq(dna(str(record.seq))),features=features),circular=record.annotations.get('topology')=='circular')
    source={'kind':'record' if digest_fragment is None else 'digest','name':record.name,'record_id':record.id,
            'file':source_file or '', 'project_id':project.project_id if project else '',
            'version_id':project.current.version_id if project else '',
            'sequence':str(record.seq).upper(),'topology':'circular' if parent.circular else 'linear',
            'features':[_serialize_feature(f,i) for i,f in enumerate(record.features)]}
    name=record.name or f'片段 {index}'
    previous=record.annotations.get(PROVENANCE_KEY)
    if previous and provenance_summary(record).endswith('实验状态 not_tested。'):
        physical=previous['product']
        parent=Dseqrecord(Dseq(physical['watson'],physical['crick'],physical['ovhg'],circular=physical['topology']=='circular'),features=features)
        source['physical']={k:physical[k] for k in ('watson','crick','ovhg','topology')}
        source['previous_assembly_identity']={k:deepcopy(previous[k]) for k in ('model','created_utc','sequence_sha256','selected_index0','candidate_count')}
    if digest_fragment is not None:
        frag=digest_fragment;n=len(parent)
        enzymes=[getattr(Restriction,e) for e in (frag.left_enzyme,frag.right_enzyme) if e and hasattr(Restriction,e)]
        cuts=parent.seq.get_cutsites(*enzymes)
        def find(position,enzyme,natural):
            if natural and not enzyme:return None
            match=[c for c in cuts if c[0][0]%n==position%n and str(c[1])==enzyme]
            if len(match)!=1:raise ValueError('酶切位置与当前来源不一致；请重新酶切后导入')
            return match[0]
        left=find(frag.start,frag.left_enzyme,not parent.circular and frag.start==0)
        right=find(frag.end,frag.right_enzyme,not parent.circular and frag.end==n)
        original=frag.full_seq
        if not original or len(original)!=frag.length or original.upper()!=(str(record.seq)*2)[frag.start:frag.start+frag.length].upper():
            raise ValueError('需要完整、与当前源项目一致的酶切片段，不能使用截断预览')
        start_w=max(parent.seq.ovhg,0);end_w=start_w+len(parent.seq.watson)
        expected_w=original.upper() if parent.circular else str(record.seq)[max(frag.start,start_w):min(frag.start+frag.length,end_w)].upper()
        parent=parent.apply_cut(left,right)
        if parent.seq.watson.upper()!=expected_w:raise ValueError('顶链切点几何不一致')
        source['digest']={'start0':frag.start,'length':frag.length,'left_enzyme':frag.left_enzyme,'right_enzyme':frag.right_enzyme,
                          'left_cut':list(left[0]) if left else None,'right_cut':list(right[0]) if right else None}
        name=f'{name} 消化片段 {index}'
        # Do not transfer cropped source annotations even if pydna carries them.
        expected={a['key']:a['expected_sequence'] for a in audit if not a['reason']}
        parent.features=[f for f in parent.features if str(f.extract(Seq(str(parent.seq)))).upper()==expected.get(f.qualifiers[TAG][0],'').upper()]
    return AssemblyFragment(f'F{index}',name,parent.seq.watson.upper(),parent.seq.crick.upper(),parent.seq.ovhg,
                            'circular' if parent.circular else 'linear',json.dumps(source,ensure_ascii=False),
                            json.dumps([_serialize_feature(f,i) for i,f in enumerate(parent.features)],ensure_ascii=False),json.dumps(audit,ensure_ascii=False))


def _record(fragment):
    from pydna.dseqrecord import Dseqrecord
    record=Dseqrecord(fragment.dseq())
    for i,data in enumerate(json.loads(fragment.features_json)):
        f=_deserialize_feature(data,i)
        f.qualifiers[TAG]=[fragment.fragment_id+':'+f.qualifiers[TAG][0]]
        record.features.append(f)
    return record


def _location(location):
    if location is None:return None
    return [{'start0':int(p.start),'end0':int(p.end),'strand':p.strand} for p in location.parts]


def _finish_product(record,fragments,route,junctions,index):
    sequence=str(record.seq).upper();kept=[];audit=[]
    for fragment in fragments:
        for origin in json.loads(fragment.audit_json):
            key=fragment.fragment_id+':'+origin['key'];matched=[f for f in record.features if f.qualifiers.get(TAG)==[key]]
            expected=origin['expected_sequence'].upper()
            direction=next((r['direction'] for r in route if r['fragment_id']==fragment.fragment_id),1)
            if origin.get('strandless') and direction==-1:expected=rc(expected)
            valid=[f for f in matched if len(f)==len(expected) and str(f.extract(Seq(sequence))).upper()==expected]
            item={'fragment_id':fragment.fragment_id,'source_feature_index':origin['source_feature_index'],'type':origin['type'],
                  'status':'preserved' if valid else 'omitted','reason':origin['reason'] or ('' if valid else 'not_fully_preserved')}
            audit.append(item)
            for f in valid:
                copy=deepcopy(f);copy.qualifiers.pop(TAG,None)
                data=_serialize_feature(copy,len(kept))
                if data not in kept:kept.append(data)
    return {'product_id':f'ASM-{index+1:04d}','sequence':sequence,'topology':'circular' if record.circular else 'linear',
            'watson':record.seq.watson.upper(),'crick':record.seq.crick.upper(),'ovhg':record.seq.ovhg,
            'left_end':list(record.seq.five_prime_end()),'right_end':list(record.seq.three_prime_end()),
            'route':route,'junctions':junctions,'features':kept,'annotation_audit':audit}


def _golden_gate_pieces(fragment,record,enzyme):
    """All fully cut-bounded pieces after complete digestion of one input.

    Linear terminal pieces retain a natural end and are not Golden Gate inserts.
    Circular molecules have no natural ends, so every digest piece is eligible.
    The indices refer to pydna's ordered, complete-digest output.
    """
    cut_sites=record.seq.get_cutsites(enzyme)
    sequence=fragment.sequence;n=len(sequence);motif=enzyme.site.upper();reverse=rc(motif)
    effective={int(c[0][0])%n for c in cut_sites}
    sites=[]
    for start in range(n):
        window=(sequence+sequence)[start:start+len(motif)] if fragment.topology=='circular' else sequence[start:start+len(motif)]
        if len(window)!=len(motif):continue
        for direction,pattern in ((1,motif),(-1,reverse)):
            if window!=pattern:continue
            top=start+(enzyme.fst5 if direction==1 else -enzyme.fst3)
            actual=top%n if fragment.topology=='circular' else top
            sites.append({'start0':start,'direction':direction,'recognition_sequence':window,
                          'top_cut0':actual,'bottom_cut0':(actual-enzyme.ovhg)%n if fragment.topology=='circular' else actual-enzyme.ovhg,
                          'effective_cut':actual in effective})
    pieces=list(record.cut(enzyme)) if cut_sites else []
    eligible=range(len(pieces)) if fragment.topology=='circular' else range(1,max(1,len(pieces)-1))
    selected=[]
    for i in eligible:
        piece=pieces[i]
        if piece.circular or piece.seq.five_prime_end()[0]=='blunt' or piece.seq.three_prime_end()[0]=='blunt':continue
        selected.append((i,piece))
    return {'fragment_id':fragment.fragment_id,'name':fragment.name,'topology':fragment.topology,
            'recognition_sites0':[s['start0'] for s in sites],'recognition_sites':sites,
            'cut_coordinates':[list(c[0]) for c in cut_sites],
            'total_digest_pieces':len(pieces),'eligible_piece_indices':[i for i,_ in selected],
            'extra_internal_sites':max(0,len(cut_sites)-2)},selected


def _simulate_golden_gate(fragments,params,records,token,add):
    if len(fragments)<2:raise ValueError('Golden Gate 需要至少两个来源分子')
    enzyme=getattr(Restriction,params.enzyme_name)
    digestions=[];options=[]
    for fragment,record in zip(fragments,records):
        token.raise_if_cancelled()
        summary,pieces=_golden_gate_pieces(fragment,record,enzyme)
        digestions.append(summary);options.append(pieces)
    if not all(options):
        return digestions
    combinations=prod(len(items) for items in options)
    orientations=(2 if params.allow_reverse else 1)**len(fragments)
    order_count=factorial(len(fragments)) if params.all_orders else 1
    if combinations>128 or combinations*orientations*order_count>100_000:
        raise ValueError('完整酶切产生过多片段/方向组合；没有交付截断方案，请减少位点或限定顺序与方向')
    seen=set()
    for choice in product(*options):
        token.raise_if_cancelled()
        choices=[record for _,record in choice]
        orders=permutations(range(len(choices))) if params.all_orders else [tuple(range(len(choices)))]
        for order in orders:
            for directions in product((1,-1) if params.allow_reverse else (1,),repeat=len(choices)):
                token.raise_if_cancelled();route=tuple((i,d) for i,d in zip(order,directions))
                if params.topology=='circular' and params.all_orders and (order[0]!=0 or directions[0]!=1):continue
                if params.topology=='circular' and not params.all_orders and params.allow_reverse:
                    inverse=tuple((i,-d) for i,d in reversed(route))
                    canon=min([route[j:]+route[:j] for j in range(len(route))]+[inverse[j:]+inverse[:j] for j in range(len(route))])
                    identity=tuple(i for i,_ in choice),canon
                    if identity in seen:continue
                    seen.add(identity)
                oriented=[choices[i] if d==1 else choices[i].reverse_complement() for i,d in route]
                joined=oriented[0];junctions=[]
                try:
                    for i,part in enumerate(oriented[1:],1):
                        junctions.append({'left':fragments[route[i-1][0]].fragment_id,'right':fragments[route[i][0]].fragment_id,
                                          'right_end':list(joined.seq.three_prime_end()),'left_end':list(part.seq.five_prime_end())})
                        joined=joined+part
                    if params.topology=='circular':
                        junctions.append({'left':fragments[route[-1][0]].fragment_id,'right':fragments[route[0][0]].fragment_id,
                                          'right_end':list(joined.seq.three_prime_end()),'left_end':list(joined.seq.five_prime_end())})
                        joined=joined.looped()
                except (TypeError,ValueError):continue
                # Recognition sites regenerated by a junction or retained inside
                # the product are cut again under the selected enzyme.
                if joined.seq.get_cutsites(enzyme):continue
                route_rows=[]
                for i,d in route:
                    piece_index,piece=choice[i]
                    route_rows.append({'fragment_id':fragments[i].fragment_id,'direction':d,'cut_piece_index':piece_index,
                                       'cut_piece_sequence':str(piece.seq).upper(),
                                       'cut_piece_watson':piece.seq.watson.upper(),'cut_piece_crick':piece.seq.crick.upper(),
                                       'cut_piece_ovhg':piece.seq.ovhg,'retained':'complete Type IIS cut-bounded piece'})
                add(joined,route_rows,junctions)
    return digestions


def simulate_assembly(fragments,parameters=None,cancellation_token=None):
    params=parameters or AssemblyParameters();token=cancellation_token or CancellationToken();token.raise_if_cancelled()
    if not fragments or len(fragments)>params.max_fragments:raise ValueError(f'请选择 1–{params.max_fragments} 个完整片段')
    if len({f.fragment_id for f in fragments})!=len(fragments):raise ValueError('片段编号不能重复')
    if sum(len(f.sequence) for f in fragments)>params.max_input_bases:raise ValueError('输入超过 50,000 bp 上限；没有交付部分结果')
    records=[_record(f) for f in fragments];rows=[];total=0
    def add(record,route,junctions):
        nonlocal total
        total+=len(record)
        if len(rows)>=params.max_schemes or total>params.max_product_bases:raise ValueError('方案数量或总长度超过资源上限；没有交付截断结果，请缩小输入或限定顺序')
        rows.append(_finish_product(record,fragments,route,junctions,len(rows)))
    digestion=[]
    if params.mode=='golden_gate':
        digestion=_simulate_golden_gate(fragments,params,records,token,add)
    elif params.mode=='ligation':
        if any(r.circular for r in records):raise ValueError('连接输入须为线性片段；请先酶切打开环状分子')
        n=len(records);orders=permutations(range(n)) if params.all_orders else [tuple(range(n))]
        seen=set()
        for order in orders:
            for directions in product((1,-1) if params.allow_reverse else (1,),repeat=n):
                token.raise_if_cancelled();route=tuple((i,d) for i,d in zip(order,directions))
                if params.topology=='circular' and params.all_orders:
                    # Anchor fragment 0 forward removes rotations and overall RC, not alternate orders.
                    if order[0]!=0 or directions[0]!=1:continue
                elif params.topology=='circular' and params.allow_reverse:
                    inverse=tuple((i,-d) for i,d in reversed(route))
                    canon=min([route[j:]+route[:j] for j in range(n)]+[inverse[j:]+inverse[:j] for j in range(n)])
                    if canon in seen:continue
                    seen.add(canon)
                oriented=[records[i] if d==1 else records[i].reverse_complement() for i,d in route]
                joined=oriented[0];junctions=[]
                try:
                    for i,part in enumerate(oriented[1:],1):
                        junctions.append({'left':fragments[route[i-1][0]].fragment_id,'right':fragments[route[i][0]].fragment_id,
                                          'right_end':list(joined.seq.three_prime_end()),'left_end':list(part.seq.five_prime_end())})
                        joined=joined+part
                    if params.topology=='circular':
                        junctions.append({'left':fragments[route[-1][0]].fragment_id,'right':fragments[route[0][0]].fragment_id,
                                          'right_end':list(joined.seq.three_prime_end()),'left_end':list(joined.seq.five_prime_end())})
                        joined=joined.looped()
                except (TypeError,ValueError):continue
                add(joined,[{'fragment_id':fragments[i].fragment_id,'direction':d,'retained':'complete double strand'} for i,d in route],junctions)
    else:
        if len(records)<2:raise ValueError('Gibson 需要至少两个片段')
        from pydna.assembly2 import Assembly,assemble,extract_subfragment
        engine=Assembly(records,limit=params.min_overlap,use_fragment_order=not params.all_orders,use_all_fragments=True)
        paths=(engine.get_circular_assemblies if params.topology=='circular' else engine.get_linear_assemblies)(max_assemblies=params.max_schemes)
        for path in paths:
            token.raise_if_cancelled()
            if not params.allow_reverse and any(u<0 or v<0 for u,v,_,_ in path):continue
            assembled=assemble(records,path);route=[]
            # Signed graph nodes retain distinct identities even for identical inputs.
            nodes=[path[0][0]]+[edge[1] for edge in path]
            if params.topology=='circular':nodes=nodes[:-1]
            for node,part in zip(nodes,assembled.source.input):
                route.append({'fragment_id':fragments[abs(node)-1].fragment_id,'direction':1 if node>0 else -1,
                              'left_overlap_location':_location(part.left_location),'right_overlap_location':_location(part.right_location),
                              'retained_sequence':str(extract_subfragment(records[abs(node)-1] if node>0 else records[abs(node)-1].reverse_complement(),part.left_location,part.right_location).seq).upper()})
            junctions=[{'left':fragments[abs(u)-1].fragment_id,'right':fragments[abs(v)-1].fragment_id,
                        'left_direction':1 if u>0 else -1,'right_direction':1 if v>0 else -1,
                        'left_location':_location(lu),'right_location':_location(lv),
                        'overlap_sequence':str(lu.extract(records[abs(u)-1] if u>0 else records[abs(u)-1].reverse_complement()).seq).upper()} for u,v,lu,lv in path]
            add(assembled,route,junctions)
    import pydna
    if rows:
        message=f'成功：得到 {len(rows)} 个可行方案；'+('不同片段顺序、方向、酶切片段或重复末端可能产生多个方案，请逐项核对。' if len(rows)>1 else '这是序列预测，实验有效性尚未验证。')
    elif params.mode=='ligation':message='未得到产物：末端极性或互补序列不兼容，请核对片段方向与闭环接点。'
    elif params.mode=='gibson':message='未得到产物：没有满足最短精确同源区、输入拓扑、方向及全部片段参与条件的路径。请核对同源臂及载体是否已线性化。'
    else:
        missing=[d['name'] for d in digestion if not d['eligible_piece_indices']]
        reason=(f"{', '.join(missing)} 没有两端均来自该酶切点的片段；" if missing else '')
        message=(f'未得到产物：{params.enzyme_name} 完全酶切后，'+reason+
                 '可用片段的突出端可能不兼容，或产物保留/重建了该酶识别位点而会再次切开。请检查位点方向、内部位点及产物拓扑。')
    return {'schema':1,'model':MODEL,'mode':params.mode,'parameters':asdict(params),'fragments':[asdict(f) for f in fragments],
            'products':rows,'digestion':digestion,'message':message,'pydna_version':pydna.__version__}


def product_document(report,index):
    if report.get('model')!=MODEL or type(index) is not int or not 0<=index<len(report['products']):raise ValueError('请选择有效组装方案')
    p=deepcopy(report['products'][index]);provenance={k:deepcopy(report[k]) for k in ('schema','model','mode','parameters','fragments','pydna_version')}
    if report['mode']=='golden_gate':provenance['digestion']=deepcopy(report['digestion'])
    provenance.update({'product':p,'candidate_count':len(report['products']),'selected_index0':index,
                       'created_utc':datetime.now(timezone.utc).isoformat(),'sequence_sha256':sha256(p['sequence'].encode()).hexdigest(),'experimental_status':'not_tested'})
    rec=SeqRecord(Seq(p['sequence']),id=p['product_id'],name=p['product_id'],description=f"{report['mode']} predicted assembly; model={MODEL}",
                  annotations={'molecule_type':'DNA','topology':p['topology'],PROVENANCE_KEY:provenance})
    rec.features=[_deserialize_feature(f,i) for i,f in enumerate(p['features'])]
    project=SequenceProject.create(f"{p['product_id']}-{uuid4().hex}",p['sequence'],p['topology'])
    return rec,project,DesignWorkspace()


def save_product(report,index,filepath):
    from pathlib import Path
    target=Path(filepath).resolve()
    for f in report['fragments']:
        source=json.loads(f['source_json']).get('file')
        if source and target==Path(source).resolve():raise ValueError('产物必须保存为独立项目，不能覆盖来源文件')
    rec,project,workspace=product_document(report,index)
    export_sgene(rec,filepath,project=project,design_workspace=workspace)
    return rec


def _reconstruct_selected(fragments,params,p):
    by_id={f.fragment_id:i for i,f in enumerate(fragments)}
    route=p['route']
    if len(by_id)!=len(fragments) or len(route)!=len(fragments) or {r['fragment_id'] for r in route}!=set(by_id):raise ValueError('invalid route')
    if any(type(r['direction']) is not int or r['direction'] not in (1,-1) or not params.allow_reverse and r['direction']!=1 for r in route):raise ValueError('invalid direction')
    records=[_record(f) for f in fragments]
    if not params.all_orders and [by_id[r['fragment_id']] for r in route]!=list(range(len(fragments))):raise ValueError('invalid order')
    if params.mode=='golden_gate':
        enzyme=getattr(Restriction,params.enzyme_name)
        if len(fragments)<2:raise ValueError('invalid Golden Gate inputs')
        chosen={}
        for i,(fragment,record) in enumerate(zip(fragments,records)):
            _,pieces=_golden_gate_pieces(fragment,record,enzyme)
            piece_map=dict(pieces)
            item=next(r for r in route if r['fragment_id']==fragment.fragment_id)
            index=item['cut_piece_index']
            if type(index) is not int or index not in piece_map:raise ValueError('invalid cut piece')
            piece=piece_map[index]
            if (str(piece.seq).upper()!=item['cut_piece_sequence'] or piece.seq.watson.upper()!=item['cut_piece_watson']
                    or piece.seq.crick.upper()!=item['cut_piece_crick'] or piece.seq.ovhg!=item['cut_piece_ovhg']):
                raise ValueError('cut geometry mismatch')
            chosen[i]=piece
        oriented=[chosen[by_id[r['fragment_id']]] if r['direction']==1 else chosen[by_id[r['fragment_id']]].reverse_complement() for r in route]
        result=oriented[0]
        for part in oriented[1:]:result=result+part
        if params.topology=='circular':result=result.looped()
        if result.seq.get_cutsites(enzyme):raise ValueError('recognition site retained')
        expected=[]
        for i in range(len(oriented) if params.topology=='circular' else len(oriented)-1):
            j=(i+1)%len(oriented)
            expected.append({'left':route[i]['fragment_id'],'right':route[j]['fragment_id'],
                             'right_end':list(oriented[i].seq.three_prime_end()),'left_end':list(oriented[j].seq.five_prime_end())})
        if p['junctions']!=expected:raise ValueError('end evidence mismatch')
        return result
    if params.mode=='ligation':
        if any(f.topology!='linear' for f in fragments):raise ValueError('circular ligation input')
        oriented=[records[by_id[r['fragment_id']]] if r['direction']==1 else records[by_id[r['fragment_id']]].reverse_complement() for r in route]
        result=oriented[0]
        for part in oriented[1:]:result=result+part
        if params.topology=='circular':result=result.looped()
        expected_junctions=[]
        count=len(oriented) if params.topology=='circular' else len(oriented)-1
        for i in range(count):
            j=(i+1)%len(oriented)
            expected_junctions.append({'left':route[i]['fragment_id'],'right':route[j]['fragment_id'],
              'right_end':list(oriented[i].seq.three_prime_end()),'left_end':list(oriented[j].seq.five_prime_end())})
        if p['junctions']!=expected_junctions:raise ValueError('end evidence mismatch')
        return result
    from pydna.assembly2 import assemble,Assembly
    def location(parts):
        rows=[FeatureLocation(q['start0'],q['end0'],q.get('strand')) for q in parts]
        return rows[0] if len(rows)==1 else CompoundLocation(rows)
    edges=[]
    for j in p['junctions']:
        u=(by_id[j['left']]+1)*j['left_direction'];v=(by_id[j['right']]+1)*j['right_direction']
        lu,lv=location(j['left_location']),location(j['right_location'])
        seq_u=records[abs(u)-1] if u>0 else records[abs(u)-1].reverse_complement()
        if len(lu)<params.min_overlap or len(lu)!=len(lv) or str(lu.extract(seq_u).seq).upper()!=j['overlap_sequence']:raise ValueError('overlap mismatch')
        edges.append((u,v,lu,lv))
    nodes=[edges[0][0]]+[e[1] for e in edges]
    if params.topology=='circular':nodes=nodes[:-1]
    if nodes!=[(by_id[r['fragment_id']]+1)*r['direction'] for r in route]:raise ValueError('route mismatch')
    if not Assembly.assembly_is_valid(records,tuple(edges),params.topology=='circular',True):raise ValueError('invalid assembly')
    return assemble(records,tuple(edges))


def provenance_summary(rec):
    data=rec.annotations.get(PROVENANCE_KEY)
    if data is None:return ''
    try:
        if data['model']!=MODEL or data['schema']!=1:raise ValueError()
        params=AssemblyParameters(**data['parameters']);p=data['product'];count=data['candidate_count'];index=data['selected_index0']
        physical=Dseq(p['watson'],p['crick'],p['ovhg'],circular=p['topology']=='circular')
        if (str(physical).upper()!=p['sequence'] or sha256(p['sequence'].encode()).hexdigest()!=data['sequence_sha256']
                or p['topology']!=params.topology or not 0<=index<count<=params.max_schemes):raise ValueError()
        fragments=[AssemblyFragment(**f) for f in data['fragments']]
        if not fragments or len(fragments)>params.max_fragments or sum(len(f.sequence) for f in fragments)>params.max_input_bases:raise ValueError()
        if params.mode=='golden_gate':
            enzyme=getattr(Restriction,params.enzyme_name)
            expected=[_golden_gate_pieces(f,_record(f),enzyme)[0] for f in fragments]
            if data.get('digestion')!=expected:raise ValueError('digest evidence mismatch')
        predicted=_reconstruct_selected(fragments,params,p)
        if str(predicted.seq).upper()!=p['sequence'] or predicted.seq.watson.upper()!=p['watson'] or predicted.seq.crick.upper()!=p['crick'] or predicted.seq.ovhg!=p['ovhg']:raise ValueError()
        historical=str(rec.seq)!=p['sequence'] or rec.annotations.get('topology')!=p['topology']
        return (f"{data['mode']} 来源：{len(fragments)} 个片段；方案 {index+1}/{count}；产物 {p['topology']}。\n"
                + ' → '.join(f"{r['fragment_id']} {'正向' if r['direction']==1 else '反向'}" for r in p['route'])+'\n'
                + ('当前序列/拓扑已编辑；组装记录属于历史推导。' if historical else '完整组装记录与当前序列一致；实验状态 not_tested。'))
    except (KeyError,TypeError,ValueError,AttributeError,IndexError,StopIteration):return '组装来源记录版本不支持或无效，未解释为当前推导结果。'
