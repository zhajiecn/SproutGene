"""Snapshot-based lane/band/source model for schematic DNA gel views.

A band is a length-bearing linear molecule. Equal-size molecules remain separate
records even though their marks co-migrate in the drawing. No quantity, topology
mixture, or experimental migration/intensity is inferred.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from hashlib import sha256

from sproutgene.core.pcr_results import MODEL as PCR_MODEL


@dataclass(frozen=True)
class GelSource:
    kind: str
    item_id: str
    project_id: str = ''
    version_id: str = ''
    source_file: str = ''
    conditions: tuple[str, ...] = ()


@dataclass(frozen=True)
class GelBand:
    size_bp: int
    label: str
    source: GelSource

    def __post_init__(self):
        if type(self.size_bp) is not int or not 1 <= self.size_bp <= 20_000_000:
            raise ValueError('条带长度必须是 1–20,000,000 bp 的整数')
        if not self.label.strip():
            raise ValueError('条带名称不能为空')


@dataclass(frozen=True)
class GelLane:
    label: str
    bands: tuple[GelBand, ...]
    note: str = ''

    def __post_init__(self):
        if not self.label.strip():
            raise ValueError('泳道名称不能为空')
        if not self.bands:
            raise ValueError('每个泳道至少需要一条可按长度显示的线性片段')


def manual_lane(label: str, text: str) -> GelLane:
    """Comma, whitespace or newline separated positive integer lengths."""
    import re
    values = [part for part in re.split(r'[,，;；\s]+', text.strip()) if part]
    if not values:
        raise ValueError('请输入至少一个片段长度')
    if len(values) > 500:
        raise ValueError('单个泳道最多 500 个片段')
    bands = []
    for index, value in enumerate(values, 1):
        if not value.isdecimal():
            raise ValueError(f'无效片段长度：{value}')
        size = int(value)
        bands.append(GelBand(size, f'手动片段 {index}', GelSource('manual', f'manual-{index}')))
    return GelLane(label.strip(), tuple(bands), '手动输入；未指定浓度或拓扑')


def pcr_lane(report, indices, label='PCR 产物') -> GelLane:
    chosen = tuple(indices)
    if not chosen:
        raise ValueError('PCR 没有可导入的产物')
    if len(set(chosen)) != len(chosen) or any(type(i) is not int or i < 0 or i >= len(report.products) for i in chosen):
        raise ValueError('PCR 产物索引无效或重复')
    template = report.template
    bands = []
    for index in chosen:
        product = report.products[index]
        details = (
            f'模型：{PCR_MODEL}',
            f'模板：{template.name}（{template.topology}，{len(template.sequence)} bp）',
            f'最短连续 3′ 配对：{report.parameters.min_anneal} nt',
            f'正向：{product.forward.primer_sequence} @ {product.forward.coordinate_label(len(template.sequence))}',
            f'反向：{product.reverse.primer_sequence} @ {product.reverse.coordinate_label(len(template.sequence))}',
            f'产物序列 SHA-256：{sha256(product.sequence.encode()).hexdigest()}',
        )
        source = GelSource('pcr', product.product_id, template.project_id,
                           template.version_id, template.source_file, details)
        bands.append(GelBand(len(product.sequence), product.product_id, source))
    return GelLane(label, tuple(bands), f'{len(bands)}/{len(report.products)} 个计算候选；不预测产量')


def digest_lane(fragments, indices, *, enzymes, topology, template_length,
                template_name='', project_id='', version_id='', source_file='', label='酶切片段') -> GelLane:
    """Use the computed result snapshot, never a live mutable fragment table."""
    fragments = tuple(fragments)
    chosen = tuple(indices)
    if not chosen:
        if fragments:
            raise ValueError('没有勾选可导入的酶切片段')
        if topology == 'circular' and template_length:
            raise ValueError('环状 DNA 未切开；不同拓扑迁移率不能由长度可靠推断，不生成线性条带')
        if topology != 'linear' or not template_length:
            raise ValueError('没有可导入的酶切片段；请检查选中酶和切点')
    if len(set(chosen)) != len(chosen) or any(type(i) is not int or i < 0 or i >= len(fragments) for i in chosen):
        raise ValueError('酶切片段索引无效或重复')
    enzyme_snapshot = tuple((str(name), tuple(int(pos) for pos in positions)) for name, positions in enzymes)
    conditions = (f'模板：{template_name or "当前序列"}（{topology}，{template_length} bp）',
                  '酶与切点：' + ('；'.join(f'{name}={list(positions)}' for name, positions in enzyme_snapshot) or '未记录'))
    if not chosen:
        source = GelSource('digest_uncut_linear', 'whole-linear-template', project_id,
                           version_id, source_file, conditions + ('未检出切点；线性模板保持完整',))
        return GelLane(label, (GelBand(template_length, '未切线性 DNA', source),),
                       '线性 DNA 未切；按完整长度示意')
    bands = []
    for index in chosen:
        fragment = fragments[index]
        source = GelSource('digest', f'fragment-{index+1}', project_id, version_id,
                           source_file, conditions + (
                               f'源区间：{fragment.start}–{fragment.end}（0 基半开，环状可跨原点）',
                               f'左右切点：{fragment.left_enzyme or "天然末端"}/{fragment.right_enzyme or "天然末端"}',
                           ))
        bands.append(GelBand(fragment.length, f'片段 {index+1}', source))
    return GelLane(label, tuple(bands), f'{len(bands)}/{len(fragments)} 个酶切片段；不预测上样量')


def rename_lane(lane: GelLane, label: str) -> GelLane:
    return replace(lane, label=label.strip())
