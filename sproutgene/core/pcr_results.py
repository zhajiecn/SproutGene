"""Topology-aware, exhaustive exact 3'-suffix PCR model and independent documents.

Coordinates are 0-based half-open; circular intervals carry length separately.
The model enumerates every inward pair of binding sites of the supplied primers,
including swapped roles and same-input pairs, within one template traversal.
It predicts sequence possibilities, never PCR yield or laboratory success.
"""
from __future__ import annotations
from copy import deepcopy
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from hashlib import sha256
import json
from uuid import uuid4

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import CompoundLocation, ExactPosition, FeatureLocation, SeqFeature

from sproutgene.core.design_workspace import DesignWorkspace, PrimerEntity
from sproutgene.core.project_model import SequenceProject
from sproutgene.core.sgene_format import _serialize_feature, _deserialize_feature, export_sgene
from sproutgene.core.tasks import CancellationToken

MODEL = 'sproutgene.exact_3prime_pcr.v1'
PROVENANCE_KEY = 'sproutgene_pcr_result'


def normalize_dna(raw):
    if not isinstance(raw, str):
        raise ValueError('序列必须是文本')
    lines = raw.strip().splitlines()
    if lines and lines[0].lstrip().startswith('>'):
        lines = lines[1:]
    seq = ''.join(''.join(lines).split()).upper()
    if not seq or set(seq) - set('ACGT'):
        raise ValueError('PCR 首版只接受单条非空 A/T/C/G DNA；不处理 U、N、错配或多条 FASTA')
    return seq


@dataclass(frozen=True)
class PCRParameters:
    min_anneal: int = 13
    max_products: int = 2000
    max_binding_sites: int = 4000
    max_template_length: int = 2_000_000
    max_total_product_bases: int = 20_000_000

    def __post_init__(self):
        if type(self.min_anneal) is not int or not 10 <= self.min_anneal <= 60:
            raise ValueError('最短连续 3′ 配对长度必须为 10–60 nt')
        for key in ('max_products','max_binding_sites','max_template_length','max_total_product_bases'):
            if type(getattr(self,key)) is not int or getattr(self,key) <= 0:
                raise ValueError('资源上限必须为正整数')


@dataclass(frozen=True)
class PCRTemplate:
    sequence: str
    topology: str = 'linear'
    name: str = '粘贴模板'
    record_id: str = 'pasted_template'
    source_file: str = ''
    project_id: str = ''
    version_id: str = ''
    features_json: str = '[]'

    def __post_init__(self):
        if self.sequence != normalize_dna(self.sequence):
            raise ValueError('模板序列必须已规范化')
        if self.topology not in ('linear','circular'):
            raise ValueError('模板拓扑必须为 linear 或 circular')
        if not isinstance(json.loads(self.features_json),list):
            raise ValueError('模板注释快照必须为数组')

    @classmethod
    def from_record(cls, rec, *, source_file='', project=None):
        return cls(normalize_dna(str(rec.seq)), rec.annotations.get('topology','linear'),
                   rec.name, rec.id, source_file or '', project.project_id if project else '',
                   project.current.version_id if project else '',
                   json.dumps([_serialize_feature(f,i) for i,f in enumerate(rec.features)],ensure_ascii=False))


@dataclass(frozen=True)
class PrimerBinding:
    input_name: str
    primer_sequence: str
    direction: int
    start0: int
    length: int
    tail_5prime: str

    @property
    def footprint(self):
        return self.primer_sequence[-self.length:]

    def intervals(self, template_length):
        end = self.start0 + self.length
        return ((self.start0,end),) if end <= template_length else ((self.start0,template_length),(0,end-template_length))

    def coordinate_label(self, template_length):
        return ' / '.join(f'{a+1}–{b}' for a,b in self.intervals(template_length))


@dataclass(frozen=True)
class PCRProduct:
    product_id: str
    sequence: str
    forward: PrimerBinding
    reverse: PrimerBinding
    template_start0: int
    template_length: int


@dataclass(frozen=True)
class PCRReport:
    template: PCRTemplate
    primers: tuple[str,str]
    parameters: PCRParameters
    bindings: tuple[PrimerBinding,...]
    products: tuple[PCRProduct,...]
    message: str


def _bindings(template, primer, name, direction, params, token):
    seq, n, k = template.sequence, len(template.sequence), params.min_anneal
    if n < k:
        return []
    # Look-ahead catches anchors spanning the circular origin. Every anchor has
    # one start in [0,n), even when its upstream footprint wraps the origin.
    haystack = seq + seq[:k-1] if template.topology == 'circular' else seq
    rc = str(Seq(primer).reverse_complement())
    seed = primer[-k:] if direction == 1 else rc[:k]
    rows=[];offset=0
    while True:
        token.raise_if_cancelled()
        pos = haystack.find(seed,offset)
        if pos < 0 or pos >= n:
            break
        offset=pos+1  # retain overlapping anchors
        size=k
        while size < min(len(primer),n):
            if direction == 1:
                index=pos+k-size-1
                if template.topology == 'linear' and index < 0:
                    break
                match=seq[index%n] == primer[-size-1]
            else:
                index=pos+size
                if template.topology == 'linear' and index >= n:
                    break
                match=seq[index%n] == rc[size]
            if not match:
                break
            size+=1
        start=(pos+k-size)%n if direction==1 else pos
        rows.append(PrimerBinding(name,primer,direction,start,size,primer[:-size]))
        if len(rows)>params.max_binding_sites:
            raise ValueError('结合位点超过资源上限；本次未交付部分结果，请提高配对长度或缩小模板')
    return rows


def simulate_pcr(template, forward, reverse, parameters=None, cancellation_token=None):
    params=parameters or PCRParameters();token=cancellation_token or CancellationToken()
    token.raise_if_cancelled()
    primers=(normalize_dna(forward),normalize_dna(reverse))
    if any(len(p)<params.min_anneal or len(p)>1000 for p in primers):
        raise ValueError('每条引物须达到最短配对长度，且不超过 1000 nt')
    n=len(template.sequence)
    if n>params.max_template_length:
        raise ValueError(f'模板超过 {params.max_template_length:,} bp 的资源上限')
    sites=[]
    for name,primer in zip(('F','R'),primers):
        for direction in (1,-1):
            sites.extend(_bindings(template,primer,name,direction,params,token))
            if len(sites)>params.max_binding_sites:
                raise ValueError('结合位点超过资源上限；未交付部分结果')
    sites.sort(key=lambda b:(b.direction,b.start0,b.input_name,b.length))
    pairs=[];total=0
    for left in (b for b in sites if b.direction==1):
        for right in (b for b in sites if b.direction==-1):
            token.raise_if_cancelled()
            gap=right.start0-left.start0-left.length
            if template.topology=='circular':
                gap%=n
            elif gap<0:
                continue
            span=left.length+gap+right.length
            if template.topology=='circular' and span>n:
                continue
            size=span+len(left.tail_5prime)+len(right.tail_5prime)
            total+=size
            pairs.append((left,right,span))
            if len(pairs)>params.max_products or total>params.max_total_product_bases:
                raise ValueError('产物数量或总长度超过资源上限；未交付截断结果。请提高配对长度或缩小模板')
    products=[]
    doubled=template.sequence*2 if template.topology=='circular' else template.sequence
    for index,(left,right,span) in enumerate(pairs):
        token.raise_if_cancelled()
        covered=doubled[left.start0:left.start0+span]
        seq=left.tail_5prime+covered+str(Seq(right.tail_5prime).reverse_complement())
        products.append(PCRProduct(f'PCR-{index+1:04d}',seq,left,right,left.start0,span))
    plus=sum(s.direction==1 for s in sites);minus=len(sites)-plus
    if not products:
        message=(f'未得到产物：正向结合位点 {plus}，反向结合位点 {minus}。'
                 '请检查方向、连续 3′ 配对长度及引物位置；不满足向内延伸/一次模板遍历条件时不会生成产物。')
    elif len(products)>1:
        message=f'共 {len(products)} 个可能产物，来自全部向内结合位点组合；请逐项核对，不代表实验中各产物的丰度。'
    else:
        message='得到 1 个可能产物；仅表示当前精确配对模型下的序列预测。'
    return PCRReport(template,primers,params,tuple(sites),tuple(products),message)


def product_segments(template, product):
    n=len(template.sequence);start=product.template_start0;span=product.template_length
    first=min(span,n-start);offset=len(product.forward.tail_5prime)
    result=[{'source_start0':start,'source_end0':start+first,'product_start0':offset,'product_end0':offset+first}]
    if first<span:
        result.append({'source_start0':0,'source_end0':span-first,'product_start0':offset+first,'product_end0':offset+span})
    return result


def _mapped_annotations(report, product):
    template=report.template;segments=product_segments(template,product)
    kept=[];audit=[]
    for index,data in enumerate(json.loads(template.features_json)):
        feature=_deserialize_feature(data,index);location=feature.location;parts=getattr(location,'parts',())
        reason=''
        if not parts or any(type(p.start) is not ExactPosition or type(p.end) is not ExactPosition
                            or p.ref or p.ref_db or not 0<=int(p.start)<int(p.end)<=len(template.sequence) for p in parts):
            reason='unsupported_or_fuzzy_location'
        elif isinstance(location,CompoundLocation) and location.operator!='join':
            reason='unsupported_location_operator'
        elif any(key in feature.qualifiers for key in ('transl_except','ribosomal_slippage')):
            reason='coordinate_dependent_translation_qualifier'
        mapped=[];overlap=0
        if not reason:
            for part in parts:
                intersections=[]
                for segment in segments:
                    a=max(int(part.start),segment['source_start0']);b=min(int(part.end),segment['source_end0'])
                    if a<b:
                        overlap+=b-a
                        shift=segment['product_start0']-segment['source_start0']
                        intersections.append((a,FeatureLocation(a+shift,b+shift,strand=part.strand)))
                intersections.sort(key=lambda item:item[0],reverse=part.strand==-1)
                mapped.extend(part for _,part in intersections)
            if overlap==0:
                reason='outside_product'
            elif overlap!=len(feature):
                reason='partially_covered_not_copied'
        if not reason:
            migrated=deepcopy(feature)
            migrated.location=mapped[0] if len(mapped)==1 else CompoundLocation(mapped,operator='join')
            if str(migrated.extract(Seq(product.sequence)))!=str(feature.extract(Seq(template.sequence))):
                reason='extracted_sequence_not_preserved'
            else:
                kept.append(migrated)
        audit.append({'source_feature_index':index,'type':feature.type,'status':'omitted' if reason else 'preserved',
                      'reason':reason})
    return kept,audit


def product_document(report, product_index):
    if type(product_index) is not int or not 0<=product_index<len(report.products):
        raise ValueError('请选择有效 PCR 产物')
    product=report.products[product_index];features,audit=_mapped_annotations(report,product)
    forward,reverse=product.forward,product.reverse;n=len(product.sequence)
    bindings=[(forward,len(forward.tail_5prime),len(forward.primer_sequence)),
              (reverse,n-len(reverse.primer_sequence),n-len(reverse.tail_5prime))]
    for binding,a,b in bindings:
        features.append(SeqFeature(FeatureLocation(a,b,strand=binding.direction),type='primer_bind',
                        qualifiers={'label':[f'{binding.input_name} 引物结合区'],
                                    'sequence_5to3':[binding.primer_sequence],
                                    'tail_5prime':[binding.tail_5prime]}))
    source=asdict(report.template)
    source['features']=json.loads(source.pop('features_json'))
    source['sequence_sha256']=sha256(report.template.sequence.encode()).hexdigest()
    provenance={'schema':1,'model':MODEL,'created_utc':datetime.now(timezone.utc).isoformat(),
                'template':source,'primers_5to3':list(report.primers),'parameters':asdict(report.parameters),
                'candidate_count':len(report.products),'selected_index0':product_index,
                'product':asdict(product),'sequence_sha256':sha256(product.sequence.encode()).hexdigest(),
                'source_segments':product_segments(report.template,product),'annotation_audit':audit,
                'experimental_status':'not_tested',
                'limits':'ATCG only; exact contiguous 3-prime match; no mismatch, yield, temperature, or multicycle prediction'}
    rec=SeqRecord(Seq(product.sequence),id=product.product_id,name=product.product_id,
                  description=f'PCR predicted product from {report.template.name}; model={MODEL}',
                  annotations={'molecule_type':'DNA','topology':'linear',PROVENANCE_KEY:provenance})
    rec.features=features
    project=SequenceProject.create(f'{product.product_id}-{uuid4().hex}',product.sequence,'linear')
    entities=tuple(PrimerEntity(uuid4().hex,f'{binding.input_name} PCR 引物',binding.primer_sequence,a,b,
                                binding.direction,project.current.version_id) for binding,a,b in bindings)
    return rec,project,DesignWorkspace(primers=entities)


def save_product(report, product_index, filepath):
    rec,project,workspace=product_document(report,product_index)
    export_sgene(rec,filepath,project=project,design_workspace=workspace)
    return rec


def backfill_product(report, index):
    """Legacy template annotation backfill; circular binding footprints are deferred."""
    product=report.products[index];n=len(report.template.sequence)
    if any(b.start0+b.length>n for b in (product.forward,product.reverse)):
        return None
    primers=[{'name':f'{b.input_name}: {b.primer_sequence[:12]}','sequence':b.primer_sequence,
              'start':b.start0,'end':b.start0+b.length,'direction':b.direction}
             for b in (product.forward,product.reverse)]
    parts=[FeatureLocation(s['source_start0'],s['source_end0'],strand=1) for s in product_segments(report.template,product)]
    location=parts[0] if len(parts)==1 else CompoundLocation(parts,operator='join')
    features=[SeqFeature(location,type='misc_feature',qualifiers={'label':f'PCR产物 ({len(product.sequence):,} bp)'})]
    return primers,features


def provenance_summary(rec):
    data=rec.annotations.get(PROVENANCE_KEY)
    if data is None:
        return ''
    if not isinstance(data,dict) or data.get('schema')!=1 or data.get('model')!=MODEL:
        return 'PCR 来源记录版本不支持或无效；未将其解释为当前计算结果。'
    try:
        source=data['template'];product=data['product']
        params=PCRParameters(**data['parameters'])
        template=PCRTemplate(source['sequence'],source['topology'])
        n=len(template.sequence)
        count,index=data['candidate_count'],data['selected_index0']
        if (type(count) is not int or not 1<=count<=params.max_products
                or type(index) is not int or not 0<=index<count or n>params.max_template_length):
            raise ValueError('candidate identity')
        primers=data['primers_5to3']
        if len(primers)!=2 or any(p!=normalize_dna(p) or not params.min_anneal<=len(p)<=1000 for p in primers):
            raise ValueError('primer sequence')
        bindings=[]
        for key,direction in (('forward',1),('reverse',-1)):
            binding=PrimerBinding(**product[key]);start,size=binding.start0,binding.length
            if (binding.input_name not in ('F','R') or binding.direction!=direction
                    or binding.primer_sequence!=primers[0 if binding.input_name=='F' else 1]
                    or type(start) is not int or type(size) is not int or not 0<=start<n
                    or not params.min_anneal<=size<=min(n,len(binding.primer_sequence))
                    or binding.tail_5prime!=binding.primer_sequence[:-size]
                    or template.topology=='linear' and start+size>n):
                raise ValueError('binding coordinates')
            fragment=(template.sequence*2)[start:start+size]
            if (fragment if direction==1 else str(Seq(fragment).reverse_complement()))!=binding.footprint:
                raise ValueError('binding footprint')
            bindings.append(binding)
        left,right=bindings
        gap=right.start0-left.start0-left.length
        if template.topology=='circular':gap%=n
        span=left.length+gap+right.length
        if gap<0 or template.topology=='circular' and span>n:
            raise ValueError('product geometry')
        selected=PCRProduct(product['product_id'],product['sequence'],left,right,
                            product['template_start0'],product['template_length'])
        expected=left.tail_5prime+(template.sequence*2)[left.start0:left.start0+span]+str(Seq(right.tail_5prime).reverse_complement())
        if (selected.product_id!=f'PCR-{index+1:04d}' or selected.template_start0!=left.start0
                or selected.template_length!=span or selected.sequence!=expected
                or data['source_segments']!=product_segments(template,selected)):
            raise ValueError('derived sequence or mapping')
        if sha256(source['sequence'].encode()).hexdigest()!=source['sequence_sha256']:
            raise ValueError('template hash')
        if sha256(product['sequence'].encode()).hexdigest()!=data['sequence_sha256']:
            raise ValueError('product hash')
        historical=str(rec.seq)!=product['sequence']
        return (f"PCR 来源：{source['name']}；模板 {len(source['sequence']):,} bp / {source['topology']}；"
                f"产物 {data['selected_index0']+1}/{data['candidate_count']}；最短 3′ 配对 {data['parameters']['min_anneal']} nt。\n"
                f"来源项目/版本：{source['project_id'] or '粘贴模板'} / {source['version_id'] or '无载体版本'}\n"
                + ('当前序列已编辑；以下记录是原始 PCR 推导历史，不能视为当前结合位点。' if historical else '保存的完整 PCR 推导记录与当前序列一致；实验状态 not_tested。'))
    except (KeyError,TypeError,AttributeError,ValueError):
        return 'PCR 来源记录结构、坐标或哈希无效；未将其解释为可信计算结果。'
