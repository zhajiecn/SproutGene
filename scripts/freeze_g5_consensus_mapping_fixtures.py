"""Freeze tiny independent exhaustive cases; never import the production mapper."""
import hashlib
import json
from pathlib import Path
import random
from scripts.g5_consensus_mapping_oracle import exhaustive_fitting

ROOT=Path(__file__).resolve().parents[1]
FIXTURES=ROOT/'tests/fixtures/g5_consensus_mapping'
PARAMETERS=dict(match=2,mismatch=-3,gap_open=-2,gap_extend=-1,ambiguous=0,near_score_delta=2,
                min_aligned_bases=1,min_identity=.5,profile='sanger-reference-consensus-v1')


def main():
    cases=[('ACGT','AGT','linear'),('AAAA','AAA','linear'),('ACAC','ACA','circular'),
           ('ATGC','NGC','linear'),('ATGC','ATGC','circular'),('AGCT','AGCT','linear'),
           ('AACG','AAG','linear'),('ACGT','AGGT','linear')]
    rng=random.Random(510042)
    for _ in range(36):
        cases.append((''.join(rng.choice('ACGT')for _ in range(rng.randint(3,5))),
                      ''.join(rng.choice('ACGTN')for _ in range(rng.randint(2,4))),
                      rng.choice(['linear','circular'])))
    results=[]
    for i,(reference,query,topology) in enumerate(cases,1):
        expected=exhaustive_fitting(reference,query,topology,PARAMETERS)
        results.append(dict(id=f'MAP{i:02}',reference=reference,query=query,topology=topology,
                            expected=[dict(start0=k[0],span=k[1],strand=k[2],operations=k[3],score=v)
                                      for k,v in sorted(expected.items())]))
    payload=dict(contract_version=1,oracle='interval/edit-path exhaustive enumeration',seed=510042,
                 synthetic_short_read_parameters=True,parameters=PARAMETERS,cases=results)
    data=(json.dumps(payload,ensure_ascii=False,indent=2)+'\n').encode()
    FIXTURES.mkdir(exist_ok=True)
    path=FIXTURES/'affine_cases.json'
    if path.exists() and path.read_bytes()!=data: raise ValueError('Frozen mapping fixture differs; revise explicitly')
    if not path.exists(): path.write_bytes(data)
    print(json.dumps({'cases':len(cases),'sha256':hashlib.sha256(data).hexdigest()}))


if __name__=='__main__': main()
