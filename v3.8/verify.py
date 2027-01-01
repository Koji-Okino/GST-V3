"""Check supplied labels and the finite obstruction without constructing them.

Does not import balanced.py, early.py, prefix_search.py or build_evidence.py.
"""
import json
import resource
from pathlib import Path
from itertools import combinations_with_replacement
from collections import defaultdict,Counter
from v37_certificate import verify_instance

resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
ROOT=Path(__file__).resolve().parent


def check_code(record):
    m,B,s=record['m'],record['cap'],record['storage']
    saved=[(None,)+v for v in combinations_with_replacement(range(B+1),m-1)]
    labels=record['labels'];L=record['length'];assert len(saved)==len(labels)==record['states']
    assert L==(len(saved)-1).bit_length()
    assert len(set(labels))==len(labels) and all(0<=x<1<<L for x in labels)
    by_d=[set(),set()]
    # Every integer time, including odd times and one terminal interval.
    for d in range(min(1,(s-54)//2,B)+1):
        for t in range(s,34+22*m+2*B):
            groups=defaultdict(set)
            for i,state in enumerate(saved):
                if state[1]<d:continue
                y=(d,)+state[1:]
                final=tuple(None if 32+22*j+2*v<=t else v
                            for j,v in enumerate(y,1))
                groups[final].add(i)
            by_d[d].update(frozenset(v) for v in groups.values() if len(v)>1)
    assert [len(f) for f in by_d]==record['family_sizes']
    cells=set.union(*by_d)
    for cell in cells:
        b=(len(cell)-1).bit_length()
        assert len({labels[v]%(1<<b) for v in cell})==len(cell)
        for h in range(L+1):
            loads=Counter(labels[v]%(1<<h) for v in cell)
            assert max(loads.values()) <= (len(cell)+(1<<h)-1)//(1<<h)
    return len(cells)


def verify_all():
    catalog=json.loads((ROOT/'catalog.json').read_text())
    cells=sum(check_code(r) for r in catalog)
    cert=json.loads((ROOT/'obstruction_64.json').read_text())
    stats=verify_instance(cert)
    return dict(codebooks=len(catalog),codebook_cells=cells,certificate=stats)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    print('PASS',verify_all())
