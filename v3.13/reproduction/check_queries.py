"""Extra finite checks using the distributed catalogue and cached witness inputs."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import json,sys
from pathlib import Path
from functools import lru_cache
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import classify
from tables import witnesses,extensions,read
from family import family,violations
from verify_cover import enumerate_hits
if not __debug__:raise RuntimeError('Enable assertions')
classify.witnesses=lru_cache(None)(witnesses)
classify.extensions=lru_cache(None)(extensions)
I,rows=witnesses()
E=extensions()
D=read('evidence/deletion_index.json')
ct=Counter()
for i,a in enumerate(E):
    for mode,x in [('any',I|a),('six',(I|a)-{139})]:
        result=classify.classify(sorted(x),mode)
        assert result['catalogue_id']==i
        ct['listed']+=1
        for j,c in enumerate(sorted(x)):
            out=classify.classify(sorted(x-{c}),mode)
            assert out['status']=='compatible' and out['table']==D[i][j]
            if mode=='six':assert out['bits']==6
            ct[mode+'_positive']+=1
for ids,mode in [([1,1],'any'),([140],'any'),(list(range(38)),'six'),(list(range(39)),'any'),([],'bad')]:
    try:classify.classify(ids,mode)
    except ValueError:ct['bad_queries_rejected']+=1
    else:raise AssertionError('Bad query accepted')
# Distances from Boolean adjacency powers, simultaneously for every source.
for r in range(2,9):
    nb=[sum(1<<j for j,y in enumerate(E) if len(x-y)<=r) for x in E]
    for i,x in enumerate(E):
        seen=front=1<<i
        for level in range(1,5):
            nxt=0
            while front:
                bit=front&-front;front-=bit;nxt|=nb[bit.bit_length()-1]
            front=nxt&~seen;seen|=front
            expected=sum(1<<j for j,y in enumerate(E) if len(x-y)<=level*r)
            assert seen==expected
        assert seen.bit_count()==204
    ct['budgets_checked']+=1
# Different search path with the historical bit encoding.
other=read('discovery/history/ws.json')
assert len(other)==9
for w in other:assert violations(w['labels'],family()[1],6)==w['removed']
assert enumerate_hits([e for _,_,e in rows[21:63]]+[r['removed'] for r in other],17)[0]==set(E)
assert set(map(frozenset,read('discovery/history/uns.json')))==set(E)
print('PASS',json.dumps(dict(**ct,alternate_extensions=len(E)),sort_keys=True))
