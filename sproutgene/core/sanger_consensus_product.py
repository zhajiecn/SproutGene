"""Convert a validated core preview to an independent linear SeqRecord.

This does not implement a GUI save command or a business archive loader. The
future document command must recheck its live request before invoking it.
"""
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from .sanger_consensus import ConsensusRun
from .sanger_consensus_models import require
from .sgene_format import _deserialize_feature


def product_record(run, *, context):
    require(isinstance(run,ConsensusRun) and run.can_save,'待复核或不完整结果不能生成可保存产物')
    require(run.mapping_run.is_current_context(context),'当前文档/窗口/激活上下文已失效')
    # Re-derive evidence and the product before crossing the mutable record API.
    checked=ConsensusRun.from_dict(run.to_dict())
    product=checked.product
    record=SeqRecord(Seq(product.sequence),id=product.project_id,name='Sanger consensus',
        description='保守 Sanger 共识；支持限制与人工决定见完整来源快照')
    record.annotations={'molecule_type':'DNA','topology':'linear',
                        'sproutgene_consensus':checked.to_dict()}
    record.features=[_deserialize_feature(raw,i) for i,raw in enumerate(product.to_dict()['features'])]
    states=[]; total=[]; qualified=[]
    by_event={e.event_id:e for e in checked.events}
    for position in product.mapping:
        if position.reference0 is not None:
            column=checked.columns[position.reference0]
            states.append(column.state); total.append(column.total_coverage); qualified.append(column.qualified_coverage)
        else:
            event=by_event[position.event_id]
            states.append('manual_reviewed' if event.state=='manual_accept' else 'indel_bidirectional_support')
            total.append(len({o.source_id for o in position.observations}))
            qualified.append(len({o.source_id for o in position.observations if o.eligible(checked.parameters)}))
    record.letter_annotations={'consensus_state':states,'consensus_total_coverage':total,
        'consensus_qualified_coverage':qualified,
        'consensus_reference0':[b.reference0 for b in product.mapping]}
    # Deliberately no synthetic per-base Phred, primers or FISH design workspace.
    return record
