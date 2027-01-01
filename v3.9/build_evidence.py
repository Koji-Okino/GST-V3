"""Regenerate exact witnesses and the storage-62 finite obstruction."""
import json
import resource
import sys
from collections import Counter,defaultdict
from pathlib import Path
from cells import hidden_problem
from prefix_search import search
from v37_certificate import verify_instance

resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
ROOT=Path(__file__).resolve().parent

def positive(cap,storage):
    saved,records=hidden_problem(3,cap,storage)
    labels,_,_=search(len(saved),[r[0] for r in records])
    assert labels is not None
    return dict(cap=cap,storage=storage,states=len(saved),cells=len(records),
                length=(len(saved)-1).bit_length(),
                labels=[labels.get(v,0) for v in range(len(saved))])

def compute():
    catalog=[positive(B,62) for B in range(8)]
    onset=positive(8,60)
    saved,records=hidden_problem(3,8,62)
    answer,_,proof=search(len(saved),[r[0] for r in records])
    assert answer is None
    for node in proof.values():node.pop('parts',None)
    certificate=dict(storage=62,dimension=3,cap=8,saved=saved,
        cells=[dict(vertices=v,time=t,d=d,final=f) for v,t,d,f in records],
        proof=proof,verification=dict(nodes=1137,orientations=29622,
          capacity_exclusions=28148,child_exclusions=1474,nonbipartite_nodes=0))
    certificate=json.loads(json.dumps(certificate))
    assert verify_instance(certificate)==certificate['verification']
    short=[r for r in records if len(r[0])<=32]
    answer,_,_=search(len(saved),[r[0] for r in short])
    assert answer is not None
    low=[answer.get(v,0) for v in range(len(saved))]
    occurrence=defaultdict(int);full=[]
    for value in low:
        full.append(value+32*occurrence[value]);occurrence[value]+=1
    assert max(occurrence.values())==3 and len(set(full))==45
    witness=dict(storage=62,cap=8,states=45,short_cells=len(short),
       low_bits=5,record_bits=7,low_labels=low,labels=full,
       multiplicities={str(k):v for k,v in sorted(Counter(Counter(low).values()).items())})
    return {'catalog.json':catalog,'onset60.json':onset,
            'obstruction62.json':certificate,'short_reads.json':witness}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([],['--write-evidence']):raise SystemExit('Use [--write-evidence]')
    for name,obj in compute().items():
        data=(json.dumps(obj,indent=2)+'\n').encode()
        if sys.argv[1:]:(ROOT/name).write_bytes(data)
        else:assert (ROOT/name).read_bytes()==data,name
        print(('WROTE' if sys.argv[1:] else 'PASS'),name,flush=True)
