"""Bounded isolated pydna calculation, shared by source and frozen app."""
import json
from pathlib import Path
import os
import subprocess
import sys
import tempfile
import time
import traceback
from dataclasses import asdict
from sproutgene.core.assembly_results import AssemblyFragment,AssemblyParameters,simulate_assembly
from sproutgene.core.tasks import CancellationToken


def worker_main(input_path,output_path):
    try:
        data=json.loads(Path(input_path).read_text(encoding="utf-8"))
        report=simulate_assembly([AssemblyFragment(**f) for f in data['fragments']],AssemblyParameters(**data['parameters']))
        result={'report':report}
    except Exception as exc:result={'error':str(exc) or type(exc).__name__,'diagnostic':traceback.format_exc()}
    Path(output_path).write_text(json.dumps(result,ensure_ascii=False), encoding="utf-8")


def run_isolated(fragments,parameters,token=None,*,timeout=30):
    token=token or CancellationToken();token.raise_if_cancelled()
    with tempfile.TemporaryDirectory(prefix='sproutgene-assembly-job-') as tmp:
        inp,out,log=(Path(tmp)/name for name in ('input.json','output.json','stderr.log'))
        inp.write_text(json.dumps({'fragments':[asdict(f) for f in fragments],'parameters':asdict(parameters)},ensure_ascii=False), encoding="utf-8")
        args=([sys.executable,'--assembly-worker'] if getattr(sys,'frozen',False) else [sys.executable,'-m','sproutgene.core.assembly_job'])+[str(inp),str(out)]
        with log.open('w') as stderr:
            proc=subprocess.Popen(args,stdout=stderr,stderr=stderr,env=os.environ.copy())
            deadline=time.monotonic()+timeout
            try:
                while proc.poll() is None:
                    token.raise_if_cancelled()
                    if time.monotonic()>deadline:raise ValueError('组装超过 30 秒计算上限；没有交付部分结果，请缩小输入')
                    time.sleep(.03)
                token.raise_if_cancelled()
                if proc.returncode or not out.exists():raise ValueError('组装计算进程未完成；没有生成可保存结果')
                result=json.loads(out.read_text(encoding="utf-8"))
                if 'error' in result:raise ValueError(result['error'])
                return result['report']
            finally:
                if proc.poll() is None:
                    proc.terminate()
                    try:proc.wait(timeout=1)
                    except subprocess.TimeoutExpired:proc.kill();proc.wait()


if __name__=='__main__':worker_main(*sys.argv[1:3])
