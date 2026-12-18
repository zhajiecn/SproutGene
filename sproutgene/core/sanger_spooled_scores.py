"""Full-domain scores spooled in verified two-dimensional tiles.

The full affine recurrence is calculated once. Traceback reads only its tiles;
bounded LRU caching keeps nearby paths local without restricting alignment.
Temporary files are owned by one task and are never persisted as evidence.
"""
from array import array
import struct
import tempfile
import zlib
from .sanger_alignment_scores import (
    CheckpointScoreAccess,_Block,_coordinates,_record_digest,ScoreResourceExceeded,ScoreStorageError,
)


class SpooledScoreAccess(CheckpointScoreAccess):
    TILE_COLUMNS=256

    def __init__(self,*args,canonical_start_limit=None,**kwargs):
        self.canonical_start_limit=canonical_start_limit
        self._spool=tempfile.TemporaryFile(prefix='sproutgene-score-')
        self._index={};self._disk_bytes=0
        try:super().__init__(*args,**kwargs)
        except BaseException:
            self._spool.close();raise

    def _scan(self):
        n,w=self.query_length,self.width;budget=self.guard.budget;cells=(n+1)*w
        if self.canonical_start_limit is not None:
            if type(self.canonical_start_limit) is not int or not 1<=self.canonical_start_limit<w:raise ValueError('非法规范起点范围')
            self._identity=_record_digest(self._identity,self.canonical_start_limit,())
        if cells>budget.limits.max_direction_cells or budget.cells+cells>budget.limits.max_total_cells:
            raise ScoreResourceExceeded('定位逻辑单元超过容量 profile 上限')
        checkpoints=n//self.options.interval+1+(n%self.options.interval!=0)
        row_bytes=3*w*self.itemsize
        block_rows=min(n,self.options.interval)+1
        if self.stats.resident_score_bytes+checkpoints*row_bytes+(block_rows+3)*row_bytes>self.guard.byte_limit:
            raise ScoreResourceExceeded('完整评分块与检查点预计内存超过上限')
        budget.cells+=cells;self.stats.logical_cells+=cells
        self._reserve(row_bytes)
        try:
            previous=[array(self.code,[float('-inf')])*w for _ in range(3)]
            previous[0]=array(self.code,[0])*(self.canonical_start_limit or w)+array(self.code,[float('-inf')])*(w-(self.canonical_start_limit or w))
            self._snapshot(0,previous)
            for low in range(0,n,self.options.interval):
                high=min(n,low+self.options.interval);rows=high-low+1;size=rows*row_bytes
                self._reserve(size)
                try:
                    scores=[array(self.code,[float('-inf')])*(rows*w) for _ in range(3)]
                    for state in range(3):memoryview(scores[state])[:w]=previous[state]
                    for i in range(low+1,high+1):
                        prev=[memoryview(s)[(i-low-1)*w:(i-low)*w] for s in scores]
                        current=[memoryview(s)[(i-low)*w:(i-low+1)*w] for s in scores]
                        self._advance(i,prev,current,False)
                        if i%16==0 or i==n:budget.report('matrix',i/max(1,n))
                    self._reserve(w*self.itemsize)
                    try:
                        for state in range(3):previous[state][:]=array(self.code,current[state])
                    finally:self._release(w*self.itemsize)
                    del prev,current
                    self._snapshot(high,previous)
                    for col in range(0,w,self.TILE_COLUMNS):
                        budget.check();columns=min(self.TILE_COLUMNS,w-col)
                        offset=self._spool.tell();sizes=[];hashes=[]
                        tile_size=rows*columns*self.itemsize
                        allowance=2*tile_size+tile_size//1000+128
                        for state in range(3):
                            self._reserve(allowance)
                            try:
                                view=memoryview(scores[state]).cast('B')
                                raw=b''.join(view[(row*w+col)*self.itemsize:(row*w+col+columns)*self.itemsize] for row in range(rows))
                                del view
                                compressed=zlib.compress(raw,1)
                                if self.stats.resident_spool_bytes+len(compressed)>1024*1024*1024:
                                    raise ScoreResourceExceeded('临时评分 spool 超过1 GiB磁盘上限')
                                self._spool.write(compressed);sizes.append(len(compressed))
                                hashes.append(_record_digest(self._identity,(low,col),(raw,)))
                                self._disk_bytes+=len(compressed)
                                self.stats.resident_spool_bytes+=len(compressed)
                                self.stats.spool_bytes_written+=len(compressed)
                                self.stats.peak_spool_bytes=max(self.stats.peak_spool_bytes,self.stats.resident_spool_bytes)
                                del raw,compressed
                            finally:self._release(allowance)
                        self._index[low,col]=(high,columns,offset,tuple(sizes),tuple(hashes),self._identity)
                finally:
                    scores=None
                    self._release(size)
        finally:self._release(row_bytes)

    def _tile(self,low,col):
        self.guard.budget.check();key=(low,col)
        if key in self._blocks:
            self.stats.block_hits+=1;self._blocks.move_to_end(key)
            record=self._blocks[key]
            high=min(self.query_length,low+self.options.interval)
            columns=min(self.TILE_COLUMNS,self.width-col)
            if self._verified_blocks.get(key) is not record:
                if record.identity!=self._identity or record.low!=low or record.high!=high or len(record.payloads)!=3 or any(type(b) is not bytes or len(b)!=(high-low+1)*columns*self.itemsize for b in record.payloads) or _record_digest(self._identity,key,record.payloads)!=record.sha256:
                    raise ScoreStorageError('缓存评分 tile 损坏')
                self._verified_blocks[key]=record
            return record
        try:high,columns,offset,sizes,hashes,identity=self._index[key]
        except KeyError as exc:raise ScoreStorageError('临时评分 tile 缺失') from exc
        if identity!=self._identity or high!=min(self.query_length,low+self.options.interval) or columns!=min(self.TILE_COLUMNS,self.width-col):
            raise ScoreStorageError('临时评分 tile 输入或范围不符')
        expected=(high-low+1)*columns*self.itemsize;size=3*expected
        # zlib creates a bounded transient output copy in addition to raw bytes.
        while self._blocks and (len(self._blocks)>=self.options.cache_blocks or self.stats.resident_score_bytes+size+max(sizes)+expected>self.guard.byte_limit):
            old_key,old=self._blocks.popitem(last=False);self._verified_blocks.pop(old_key,None)
            self._release(sum(len(b) for b in old.payloads));self.stats.block_evictions+=1
            del old
        self._reserve(size);payloads=[]
        try:
            self._spool.seek(offset)
            for length,sha in zip(sizes,hashes):
                if not 0<length<=expected+expected//1000+128:raise ScoreStorageError('压缩评分 tile 长度非法')
                self._reserve(length+expected)
                try:
                    compressed=self._spool.read(length);decoder=zlib.decompressobj()
                    raw=decoder.decompress(compressed,expected+1)
                    if len(compressed)!=length or len(raw)!=expected or not decoder.eof or decoder.unused_data or _record_digest(identity,key,(raw,))!=sha:
                        raise ScoreStorageError('临时评分 tile 损坏或摘要不符')
                    payloads.append(raw)
                    del compressed,decoder,raw
                finally:self._release(length+expected)
            record=_Block(low,high,identity,tuple(payloads),_record_digest(identity,key,payloads))
        except BaseException:
            self._release(size);raise
        self._blocks[key]=record;self._verified_blocks[key]=record
        self.stats.spool_reads+=1;self.stats.block_builds+=1
        self.stats.peak_cached_blocks=max(self.stats.peak_cached_blocks,len(self._blocks))
        return record

    def get(self,strand,state,i,j):
        _coordinates(self,strand,state,i,j)
        if i%self.options.interval==0 or i==self.query_length:
            record=self._verify(i)
            return struct.unpack_from('='+self.code,record.payloads[state],j*self.itemsize)[0]
        low=i//self.options.interval*self.options.interval
        col=j//self.TILE_COLUMNS*self.TILE_COLUMNS
        tile=self._tile(low,col);columns=min(self.TILE_COLUMNS,self.width-col)
        return struct.unpack_from('='+self.code,tile.payloads[state],((i-low)*columns+j-col)*self.itemsize)[0]

    def close(self):
        if hasattr(self,'guard') and not getattr(self,'closed',True):
            self.stats.resident_spool_bytes-=self._disk_bytes;self._disk_bytes=0
        self._spool.close()
        super().close()
