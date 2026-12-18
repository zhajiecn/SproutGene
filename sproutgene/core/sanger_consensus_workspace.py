"""Versioned, JSON-only consensus workspace for document commands and archives."""
from dataclasses import dataclass, replace
from typing import Any

from .sanger_consensus_models import Snapshot,ReadSnapshot,MappingParameters,require,integer,bounded_json_size
from .sanger_consensus import ConsensusParameters,ConsensusRun

WORKSPACE_KEY='sproutgene_consensus_workspace'
PRODUCT_KEY='sproutgene_consensus'


@dataclass(frozen=True)
class ConsensusWorkspace(Snapshot):
    revision: int = 1
    reads: tuple[ReadSnapshot,...] = ()
    mapping_parameters: MappingParameters = MappingParameters()
    consensus_parameters: ConsensusParameters = ConsensusParameters()
    current_run: ConsensusRun | None = None
    history: tuple[ConsensusRun,...] = ()
    format: str = 'sproutgene.sanger_consensus_workspace'
    schema_version: int = 1

    def __post_init__(self):
        integer(self.revision,'workspace.revision',1)
        require(self.format=='sproutgene.sanger_consensus_workspace' and type(self.schema_version) is int and self.schema_version==1,'未知共识工作区版本')
        require(type(self.reads) is tuple and all(isinstance(r,ReadSnapshot) for r in self.reads),'工作区读段错误')
        require(len({r.read_id for r in self.reads})==len(self.reads) and len({r.source_id for r in self.reads})==len(self.reads) and
                len({r.source.dedup_key for r in self.reads})==len(self.reads),'工作区来源重复')
        require(isinstance(self.mapping_parameters,MappingParameters) and isinstance(self.consensus_parameters,ConsensusParameters),'工作区参数错误')
        require(type(self.history) is tuple and all(isinstance(r,ConsensusRun) for r in self.history),'历史运行类型错误')
        require(self.current_run is None or isinstance(self.current_run,ConsensusRun),'当前运行类型错误')
        runs=self.history+((self.current_run,) if self.current_run else ())
        require(len({r.run_id for r in runs})==len(runs),'运行历史 ID 重复')
        if self.current_run:
            r=self.current_run
            require(r.mapping_run.reads==self.reads and r.mapping_run.parameters==self.mapping_parameters and r.parameters==self.consensus_parameters,
                    '当前共识与工作区读段/参数不符')

    def changed(self, **kwargs):
        history=self.history+((self.current_run,) if self.current_run else ())
        result=replace(self,revision=self.revision+1,current_run=None,history=history,**kwargs)
        bounded_json_size(result,self.consensus_parameters.max_evidence_bytes)
        return result

    def with_run(self, run):
        require(isinstance(run,ConsensusRun),'共识结果类型错误')
        result=self.changed()
        result=replace(result,current_run=run)
        bounded_json_size(result,self.consensus_parameters.max_evidence_bytes)
        return result

    def clear_history(self):
        return replace(self,revision=self.revision+1,history=())

    @classmethod
    def from_dict(cls,value):
        result=super().from_dict(value)
        bounded_json_size(result,result.consensus_parameters.max_evidence_bytes)
        return result


def workspace_from_record(record):
    if WORKSPACE_KEY not in record.annotations:return ConsensusWorkspace()
    return ConsensusWorkspace.from_dict(record.annotations[WORKSPACE_KEY])
