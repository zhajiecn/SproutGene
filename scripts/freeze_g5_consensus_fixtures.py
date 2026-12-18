"""Deterministic synthetic contract fixtures; no production consensus implementation.

Existing files must match exactly. Never regenerate expected values from an engine.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import struct
from uuid import NAMESPACE_URL, uuid5

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / 'tests/fixtures/g5_consensus'


def digest(value):
    return hashlib.sha256(value).hexdigest()


def stable_id(name):
    return str(uuid5(NAMESPACE_URL, 'sproutgene:g5-consensus-contract-v1:' + name))


def freeze(name, value):
    data = value if isinstance(value, bytes) else (json.dumps(value, ensure_ascii=False, indent=2) + '\n').encode()
    path = FIXTURES / name
    if path.exists() and path.read_bytes() != data:
        raise ValueError(f'Frozen fixture differs: {path}; record a contract revision instead of overwriting')
    if not path.exists():
        path.write_bytes(data)
    return digest(data)


def abif(sequence, qualities, *, trace=True):
    """Small structurally valid ABIF, handwritten binary layout, synthetic signals."""
    count = len(sequence) * 3 + 2
    channels = {base: [2] * count for base in 'ACGT'}
    peaks = [2 + 3 * i for i in range(len(sequence))]
    for base, peak in zip(sequence, peaks):
        channels[base][peak] = 100
    entries = [(b'PBAS', 2, 2, 1, len(sequence), sequence.encode()),
               (b'SMPL', 1, 19, 1, 15, b'synthetic-read\0')]
    if qualities is not None:
        entries.append((b'PCON', 2, 2, 1, len(qualities), bytes(qualities)))
    if trace:
        entries += [(b'FWO_', 1, 2, 1, 4, b'GATC'),
                    (b'PLOC', 2, 4, 2, len(peaks), struct.pack('>' + 'h' * len(peaks), *peaks))]
        entries += [(b'DATA', i, 4, 2, count, struct.pack('>' + 'h' * count, *channels[base]))
                    for i, base in enumerate('GATC', 9)]
    offset = 34 + len(entries) * 28
    directory, payload = bytearray(), bytearray()
    for tag, number, code, size, n, data in entries:
        if len(data) <= 4:
            data_offset = int.from_bytes(data.ljust(4, b'\0'), 'big')
        else:
            data_offset = offset + len(payload)
            payload.extend(data)
        directory.extend(struct.pack('>4sI2H4I', tag, number, code, size, n, len(data), data_offset, 0))
    header = b'ABIF' + struct.pack('>H4sI2H3I', 101, b'tdir', 1, 1023, 28,
                                   len(entries), len(directory), 34) + struct.pack('>I', 0)
    return header + directory + payload, peaks, channels


def evidence(base, quality=30, strand=1, source='r1', mixed=False):
    return dict(source_id=source, base=base, quality=quality, strand=strand, mixed=mixed)


def main():
    FIXTURES.mkdir(parents=True, exist_ok=True)
    hashes = {}
    reference = 'ATGCCAGTTCGA'
    reads = []
    for name, seq, qualities, strand, start in [
        ('forward', 'ATGCCAGT', [31, 32, 33, 34, 35, 36, 37, 38], 1, 0),
        ('reverse', 'TCGAACTG', [41, 42, 43, 44, 45, 46, 47, 48], -1, 4),
    ]:
        data, peaks, channels = abif(seq, qualities)
        filename = name + '_synthetic.ab1'
        hashes[filename] = freeze(filename, data)
        reads.append(dict(read_id=stable_id(name), revision=1, sample=name, source_kind='ab1',
            source_id=stable_id('source-' + name), filename=filename, file_sha256=digest(data),
            raw_sequence=seq, sequence_sha256=digest(seq.encode()), phred=qualities,
            quality_status='available', trim={'start0': 0, 'end0': len(seq), 'method': 'manual', 'revision': 1},
            trace={'status': 'complete', 'peak_locations': peaks, 'channels': channels,
                   'base_order': 'GATC', 'tag_family': 'PBAS2/PCON2/PLOC2/DATA9-12', 'synthetic': True},
            warnings=[], expected_placement={'start0': start, 'reference_span': len(seq), 'strand': strand}))
    for name, qualities, trace in [('missing_quality_synthetic.ab1', None, True),
                                    ('missing_trace_synthetic.ab1', [30] * 8, False)]:
        data, _, _ = abif('ATGCCAGT', qualities, trace=trace)
        hashes[name] = freeze(name, data)
    hashes['reads_plain.fasta'] = freeze('reads_plain.fasta', b'>plain_forward\nATGCCAGT\n>plain_reverse\nTCGAACTG\n')
    hashes['reads_example.json'] = freeze('reads_example.json', {'contract_version': 1, 'reference': reference, 'reads': reads})

    placements = [
        dict(id='P01_forward', reference=reference, read='ATGCCA', topology='linear', expected=[[0, 6, 1]]),
        dict(id='P02_reverse', reference=reference, read='TCGAAC', topology='linear', expected=[[6, 6, -1]]),
        dict(id='P03_repeat', reference='ATGCCATGCC', read='ATGCC', topology='linear', expected=[[0, 5, 1], [5, 5, 1]]),
        dict(id='P04_palindrome', reference='TGAATTCC', read='GAATTC', topology='linear', expected=[[1, 6, 1], [1, 6, -1]]),
        dict(id='P05_origin_forward', reference=reference, read='GAATGC', topology='circular', expected=[[10, 6, 1]]),
        dict(id='P06_origin_reverse', reference=reference, read='GCATTC', topology='circular', expected=[[10, 6, -1]]),
        dict(id='P07_linear_no_wrap', reference=reference, read='GAATGC', topology='linear', expected=[]),
        dict(id='P08_whole_circle', reference='ATGCCA', read='ATGCCA', topology='circular', expected=[[0, 6, 1]]),
        dict(id='P09_duplicate_lap', reference='ATGCCA', read='CCAATG', topology='circular', expected=[[3, 6, 1]]),
        dict(id='P10_no_hit', reference=reference, read='GGGGGG', topology='linear', expected=[]),
    ]
    hashes['placement_cases.json'] = freeze('placement_cases.json', {'contract_version': 1,
        'scope': 'Handwritten exact-placement subcases, not complete affine or near-optimal mapper tests; short fixture override only', 'cases': placements})
    columns = [
        ('C01_uncovered', [], 'N', 'uncovered'),
        ('C02_single_high', [evidence('A')], 'A', 'single_high_quality'),
        ('C03_bidirectional', [evidence('A'), evidence('A', 35, -1, 'r2')], 'A', 'bidirectional_support'),
        ('C04_same_direction', [evidence('C'), evidence('C', 35, 1, 'r2')], 'C', 'same_direction_support'),
        ('C05_high_conflict', [evidence('A'), evidence('G', 30, -1, 'r2')], 'R', 'high_quality_conflict'),
        ('C06_no_majority_override', [evidence('C'), evidence('C', 35, -1, 'r2'), evidence('T', 20, 1, 'r3')], 'Y', 'high_quality_conflict'),
        ('C07_low_only', [evidence('A', 19)], 'N', 'low_quality_only'),
        ('C08_boundary_Q20', [evidence('G', 20)], 'G', 'single_high_quality'),
        ('C09_plain_single', [evidence('A', None)], 'A', 'quality_unknown'),
        ('C10_plain_agree', [evidence('A', None), evidence('A', None, -1, 'r2')], 'A', 'quality_unknown'),
        ('C11_plain_conflict', [evidence('A', None), evidence('C', None, -1, 'r2')], 'M', 'unresolved_quality_conflict'),
        ('C12_high_plain_conflict', [evidence('A'), evidence('C', None, -1, 'r2')], 'M', 'unresolved_quality_conflict'),
        ('C13_low_disagreement', [evidence('A'), evidence('A', 30, -1, 'r2'), evidence('C', 10, 1, 'r3')], 'A', 'bidirectional_support'),
        ('C14_duplicate_source', [evidence('A'), evidence('A', 30, -1, 'r1')], 'A', 'single_high_quality'),
        ('C15_N_not_vote', [evidence('N', 40)], 'N', 'ambiguous_only'),
        ('C16_mixed_peak', [evidence('A', 40, mixed=True)], 'N', 'mixed_peak_only'),
        ('C17_quality_zero', [evidence('G', 0)], 'N', 'low_quality_only'),
        ('C18_four_way', [evidence(b, 30, 1, 'r' + str(i)) for i, b in enumerate('ACGT')], 'N', 'high_quality_conflict'),
    ]
    hashes['column_cases.json'] = freeze('column_cases.json', {'contract_version': 1,
        'quality_cutoff': 20, 'cases': [dict(id=i, reference_base='T', observations=e,
                                             expected_base=b, expected_state=s) for i, e, b, s in columns]})
    mappings = [
        dict(id='M01_uncovered_mask', reference='ATGCCAGTTCGA', aligned_reference='ATGCCAGTTCGA',
             aligned_product='NNGCCAGTTCNN', expected_product='NNGCCAGTTCNN', expected_map=list(range(12))),
        dict(id='M02_insertion', reference='ATGCCAGT', aligned_reference='ATGC-CAGT',
             aligned_product='ATGCTCAGT', expected_product='ATGCTCAGT', expected_map=[0,1,2,3,None,4,5,6,7],
             event={'kind':'insertion','anchor0':4,'sequence':'T','flanks0':[3,4]}),
        dict(id='M03_deletion', reference='ATGCCAGT', aligned_reference='ATGCCAGT',
             aligned_product='ATGC-AGT', expected_product='ATGCAGT', expected_map=[0,1,2,3,5,6,7],
             event={'kind':'deletion','start0':4,'end0':5,'flanks0':[3,5]}),
        dict(id='M04_origin_lift', reference='ATGCCAGTTCGA', aligned_reference='GAATGC',
             aligned_product='GAATGC', expected_product='GAATGC', expected_map=[10,11,0,1,2,3],
             lifted_start0=10,scope='Cross-origin read evidence only; full product remains reference-origin projection'),
        dict(id='M05_reverse_raw_index', raw_sequence='TCGAACTG', trim0=[1,7], strand=-1,
             expected_oriented='AGTTCG', expected_raw_indices=[6,5,4,3,2,1],
             phred=[41,42,43,44,45,46,47,48], expected_oriented_phred=[47,46,45,44,43,42],
             peak_locations=[2,5,8,11,14,17,20,23], expected_peak_samples=[20,17,14,11,8,5]),
        dict(id='M06_low_ends', raw_sequence='ATGCCAGT', phred=[5,19,20,35,10,20,19,5],
             expected_trim0=[2,6], expected_kept='GCCA', expected_low_internal_raw_indices=[4]),
    ]
    hashes['mapping_cases.json'] = freeze('mapping_cases.json', {'contract_version': 1, 'cases': mappings})
    invalid = ['empty_read','rna_U','gap_in_raw','quality_length','negative_quality','boolean_quality',
               'quality_over_255','empty_trim','trim_outside','bad_hash','duplicate_read_id','unknown_schema',
               'boolean_revision','bad_peak','unequal_channels','unknown_model_field']
    hashes['invalid_read_cases.json'] = freeze('invalid_read_cases.json', {'contract_version':1, 'mutations':invalid,
        'scope':'Examples with malformed present data rejected by future typed model; valid missing data allowed explicitly'})
    events = [
        dict(id='E01_insert_bidirectional',kind='insertion',support=[evidence('T'),evidence('T',30,-1,'r2')],both_flanks_high=True,unique=True,spanning_disagreement=False,expected='auto_supported'),
        dict(id='E02_delete_bidirectional',kind='deletion',support=[evidence('-',30),evidence('-',30,-1,'r2')],both_flanks_high=True,unique=True,spanning_disagreement=False,expected='auto_supported'),
        dict(id='E03_single',kind='insertion',support=[evidence('T')],both_flanks_high=True,unique=True,spanning_disagreement=False,expected='needs_review'),
        dict(id='E04_spanning_conflict',kind='deletion',support=[evidence('-',30),evidence('-',30,-1,'r2')],both_flanks_high=True,unique=True,spanning_disagreement=True,expected='needs_review'),
        dict(id='E05_missing_flank',kind='deletion',support=[evidence('-',30),evidence('-',30,-1,'r2')],both_flanks_high=False,unique=True,spanning_disagreement=False,expected='needs_review'),
        dict(id='E06_repeat_gap',kind='insertion',support=[evidence('T'),evidence('T',30,-1,'r2')],both_flanks_high=True,unique=False,spanning_disagreement=False,expected='needs_review'),
        dict(id='E07_quality_missing',kind='insertion',support=[evidence('T',None),evidence('T',None,-1,'r2')],both_flanks_high=True,unique=True,spanning_disagreement=False,expected='needs_review'),
        dict(id='E08_duplicate_source',kind='insertion',support=[evidence('T'),evidence('T',30,-1,'r1')],both_flanks_high=True,unique=True,spanning_disagreement=False,expected='needs_review'),
    ]
    hashes['indel_cases.json'] = freeze('indel_cases.json', {'contract_version':1, 'scope':'Handwritten event decision subcases, not indel alignment engine', 'cases':events})
    scenarios = [
        ('A01_inputs','AB1、FASTA及文本的原始序列/质量/来源保持，重复文件不空增深度'),
        ('A02_missing_quality','质量缺失保持 null；普通序列不能显示高质量或双向质量支持'),
        ('A03_partial_trace','有序列无峰图仍可比对，明确 unavailable/partial；不伪造峰图'),
        ('A04_corrupt_input','非法字符、文件截断或质量/峰位置异常明确失败，原工作区不变'),
        ('A05_trim','低质量末端修剪及内部低质量过滤分开，原索引和原始数据可还原'),
        ('A06_reverse','反向互补同时反转质量和原索引映射，峰图跳转原样本位置'),
        ('A07_uniqueness','最优及近最优定位完整枚举；重复/回文方向未解决不进入投票'),
        ('A08_circle','环状跨原点映射不丢坐标，第二圈复制定位去重，不跨超过一圈'),
        ('A09_uncovered','未覆盖位置输出 N，参考碱基不作为观测或支持票'),
        ('A10_coverage','总/合格/方向深度及每列 read/source 证据一致'),
        ('A11_conflict','高质量冲突保留 IUPAC 和证据，不按多数或参考覆盖'),
        ('A12_duplicate','同来源重复导入/复制/两方向不得虚增独立支持'),
        ('A13_indels','双向锚定插入/缺失；缺失质量取真实两侧证据，不捏造 gap Phred'),
        ('A14_gap_ambiguity','重复区或无双侧锚定 indel 标待复核；未决禁止产物保存'),
        ('A15_manual_review','人工决策保存旧/新值、理由、定位及证据，不能成为自动测序确认'),
        ('A16_incomplete','取消、超时、上限、任何未完成读段显示结果不完整，禁用产物'),
        ('A17_context','参考、参数、修剪、读段、项目切换或移窗变化使旧结果失效'),
        ('A18_preview','覆盖轨道、逐读段比对、原始峰图和冲突列表可相互定位'),
        ('A19_product','独立线性 sgene：N/IUPAC/插缺长度与来源映射一致，新 ID，不改原参考'),
        ('A20_migration','只迁移可靠参考特征；变异/插缺影响 CDS 复核；引物/FISH 不盲拷贝'),
        ('A21_save_reopen','保存关闭重开后可查看历史读段/质量/峰图/参数，源文件移走仍可用'),
        ('A22_edit_stale','产物编辑/旋转/反向互补后历史证据保留，当前验证明确失效，可撤销'),
        ('A23_cancel_failure','导入/预览/另存取消及保存失败保持原项目/文件/dirty，可重试'),
        ('A24_windows','两个窗口/多个文档不串扰，正常退出恢复与任务安全关闭'),
        ('A25_limits','资源预算有界，未完成扫描不能宣称唯一定位或无命中'),
        ('A26_scientific','工程支持状态不是校准共识 Phred、变异诊断或实验验证结论'),
    ]
    hashes['acceptance_scenarios.json'] = freeze('acceptance_scenarios.json', {'contract_version':1,
        'production_consensus_implemented':False,'scenarios':[dict(id=i,expected=e,status='pending_implementation') for i,e in scenarios]})
    observations=[]
    for i,base in enumerate(reference):
        column=[]
        for r,strand,raw_index in [(reads[0],1,i),(reads[1],-1,11-i)]:
            if 0<=raw_index<8:
                column.append(dict(read_id=r['read_id'],source_id=r['source_id'],raw_index=raw_index,
                    strand=strand,base=base,raw_base=r['raw_sequence'][raw_index],
                    quality=r['phred'][raw_index],mixed=False))
        observations.append(column)
    payload = dict(format='sproutgene.sanger_consensus',schema_version=1,run_id=stable_id('example-run'),revision=1,
        reference={'project_id':'G5-consensus-reference','version_id':'G5-consensus-reference:0',
                   'sequence':reference,'sequence_sha256':digest(reference.encode()),'topology':'linear','origin0':0,
                   'features':[]},
        context={'project_id':'G5-consensus-reference','version_id':'G5-consensus-reference:0',
                 'sequence_sha256':digest(reference.encode()),'document_token':'fixture-only'},
        engine={'name':'handwritten-contract-example','version':1,'production':False},
        reads=[{k:v for k,v in r.items() if k != 'expected_placement'} for r in reads],parameters={'profile':'sanger-reference-consensus-v1','quality_cutoff':20,
            'trim_policy':'manual-example','min_aligned_bases':50,'min_identity':0.85,
            'match':2,'mismatch':-3,'gap_open':-5,'gap_extend':-1,'near_score_delta':4,
            'fixture_short_read_override':True},
        task={'status':'complete','complete':True,'requested_reads':2,'processed_reads':2,'excluded_reads':[],
              'warnings':['Synthetic short contract example; no calibrated consensus Phred']},
        placements=[{'read_id':r['read_id'],'strand':r['expected_placement']['strand'],
                     'reference_start_lifted0':r['expected_placement']['start0'],
                     'reference_span':8,'raw_index_order':list(range(8)) if i==0 else list(range(7,-1,-1)),
                     'status':'unique','cigar':'8=','candidate_count':1} for i,r in enumerate(reads)],
        columns=[{'reference0':i,'base':base,'state':'bidirectional_support' if 4<=i<8 else 'single_high_quality',
                  'depth_total':2 if 4<=i<8 else 1,'depth_high_quality':2 if 4<=i<8 else 1,
                  'depth_forward_high_quality':1 if i<8 else 0,'depth_reverse_high_quality':1 if i>=4 else 0,
                  'reference_base':base,'observations':observations[i],'review_flags':[]} for i,base in enumerate(reference)],
        events=[],manual_decisions=[],product={'sequence':reference,'sequence_sha256':digest(reference.encode()),
            'topology':'linear','reference_map':list(range(12)),'evidence_state':'historical',
            'full_bidirectional_support':False,'consensus_phred':None})
    hashes['bundle_example.json'] = freeze('bundle_example.json', payload)
    hashes['fixture_manifest.json'] = freeze('fixture_manifest.json', hashes)
    print(json.dumps({'fixture_files':len(hashes),'synthetic_only':True,'production_implementation':False},indent=2))


if __name__ == '__main__':
    main()
