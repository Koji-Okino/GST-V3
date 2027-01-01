"""Reproduce positive two-history codebooks and the storage-64 certificate."""
import json
import resource
import sys
from pathlib import Path
from math import comb
from balanced import prefix_code
from early import hidden_families
from cells import hidden_problem
from prefix_search import search
from v37_certificate import verify_instance

resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
ROOT=Path(__file__).resolve().parent


def parameters():
    pairs={(m,c) for m in range(2,9) for c in range(6)
           if comb(c+m-1,m-1)<=250}
    pairs.update((3,c) for c in range(6,21))
    pairs.update((4,c) for c in range(6,9))
    return sorted(pairs)


def compute():
    catalog=[]
    for m,c in parameters():
        for s in (54,56):
            saved,families=hidden_families(m,c,s)
            labels,length=prefix_code(len(saved),*families)
            catalog.append(dict(m=m,cap=c,storage=s,states=len(saved),
                                family_sizes=[len(f) for f in families],
                                labels=labels,length=length))
    saved,records=hidden_problem(3,8,64)
    records=[r for r in records if len(r[0])<=32]
    answer,_,proof=search(len(saved),[r[0] for r in records])
    assert answer is None
    for node in proof.values():node.pop('parts',None)
    certificate=dict(storage=64,dimension=3,cap=8,saved=saved,
        cells=[dict(vertices=v,time=t,d=d,final=f) for v,t,d,f in records],
        proof=proof,verification=dict(nodes=726,orientations=7888,
        capacity_exclusions=7023,child_exclusions=865,nonbipartite_nodes=0))
    certificate=json.loads(json.dumps(certificate))
    assert verify_instance(certificate)==certificate['verification']
    return {'catalog.json':catalog,'obstruction_64.json':certificate}


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([],['--write-evidence']):
        raise SystemExit('Usage: python -B build_evidence.py [--write-evidence]')
    outputs=compute()
    for name,obj in outputs.items():
        data=(json.dumps(obj,indent=2)+'\n').encode()
        if sys.argv[1:]:(ROOT/name).write_bytes(data)
        else:assert (ROOT/name).read_bytes()==data,name
    print(('WROTE' if sys.argv[1:] else 'PASS'),', '.join(outputs))
    print('catalog cases:',len(outputs['catalog.json']))
    print('certificate:',outputs['obstruction_64.json']['verification'])
