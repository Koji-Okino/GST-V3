"""Second upper calculation by unions of failure sets and direct tuple loops."""
import sys, json, resource
from pathlib import Path
from itertools import combinations,product
from math import prod
from collections import Counter
resource.setrlimit(resource.RLIMIT_AS,(27500000000,27500000000))
if not __debug__:raise RuntimeError('Use assertions')
root=Path(__file__).resolve().parents[1]
def load(k):return json.loads((root/k).read_bytes())
p=load('parent/previous/data/profiles.json')
ref=load('data/upper.json')
gates=load('data/exclusions.json')
cells=load('parent/previous/data/records.json')
queries=list(map(set,load('parent/previous/data/tests.json')))
probes=[set(q) for q in load('parent/previous/data/local.json')['required'].values()]
req=load('parent/previous/data/local.json')['required']
v={j:frozenset(cells[j]['removed']) for j in p['possible']}
I=set.union(*(set(s) for s in v.values() if len(s)==1))
assert len(I)==21
forced=set(p['fixed_before_filter'])
options={k:{frozenset(p['groups'][k][j]) for j in p['options_used'][k]} for k in p['order']}
S={k:set().union(*es) for k,es in options.items()}

def private(q,keys):
    ok={j for j in v if not q&v[j]}
    return bool(ok) and ok<=set().union(*(S[k] for k in keys))

def choices(k):
    # A side of a two-position group lies in the neighbours of any
    # selected opposite ID. Single-position sides can use all IDs.
    es=options[k]
    if len(next(iter(es)))==1:pools=[S[k]]
    else:pools=[set().union(*(e-{j} for e in es if j in e)) for j in S[k]]
    possible=set()
    for pool in pools:
        vals={frozenset()}
        for j in sorted(pool):vals|={z|v[j] for z in vals}
        for z in vals:
            if z:possible.add(tuple(sorted(j for j in v if v[j]<=z)))
    if len(next(iter(es)))==1:
        return [(t,) for t in possible if set(t)<=S[k]]
    return [(x,y) for x,y in combinations(sorted(possible),2)
            if all(frozenset([i,j]) in es for i in x for j in y)]
def trials(k):
    if k in ('T0','T1'):
        i=23+3*int(k[1])
        return [set(req['Q'+str(j)]) for j in range(i,i+3)]
    if k=='Q4':
        q=set(req[k])
        qs=[q|{j} for j in set(range(140))-q-{113,116}]
        qs+=[t for t in queries if private(t,[k])]
        return qs+[I|{2,4,10,11,12,13,16,18,38,60,61,62,66,71,79,96,98},
                   I|{11,12,13,16,17,18,21,38,60,61,62,66,71,79,96,101,102}]
    return [set(req[k])] if k.startswith('Q') else []
def passed(k,r,qs):
    failures=[set.union(*(set(v[i]) for i in t)) for t in r]
    needs=[set(I) for _ in r]
    for q in qs:
        sol=[j for j,f in enumerate(failures) if not q&f]
        if not sol:return False
        if len(sol)==1:needs[sol[0]].update(q)
    for side,f,a in zip(r,failures,needs):
        for bad,good in gates.get(k,[]):
            if set(bad)<=f:
                gap=set(good)-a
                if not gap:return False
                if k=='Q19' and len(gap)==1:
                    if any(v[j]<=f|gap and j not in side for j in S[k]):return False
    return True

def main():
    keep={}
    for k in options:
        rows=choices(k)
        qs=trials(k)
        assert all(private(q,[k]) and len(q)<=38 for q in qs)
        keep[k]=[r for r in rows if passed(k,r,qs)]
        assert [len(rows),len(keep[k])]==ref['local'][k]['sizes'][1:]
    print('PASS alternate union closure and local screening in all 15 groups')
    masks={k:{t:sum(1<<i for i,q in enumerate(queries)
                     if any(all(not v[j]&q for j in a) for a in t)) for t in keep[k]} for k in keep}
    all_shapes={()}
    families=[{}]
    tested=0
    for name,b in ref['parts'].items():
        keys=b['groups']
        required=sum(1<<i for i,q in enumerate(queries) if private(q,keys))
        hist=Counter()
        shapes=set()
        best=[]
        bound=0
        for x in product(*(keep[k] for k in keys)):
            tested+=1
            hits=0
            for k,t in zip(keys,x):hits|=masks[k][t]
            if hits&required!=required:continue
            g=tuple(sorted(len(a) for t in x for a in t if len(a)>1))
            shapes.add(g)
            d=prod(g)
            hist[d]+=1
            if d>bound:bound=d;best=[]
            if d==bound:best.append(dict(zip(keys,x)))
        assert hist=={int(k):n for k,n in b['counts'].items()}
        assert shapes==set(map(tuple,b['shapes']))
        families=[dict(f,**g) for f in families for g in best]
        all_shapes={tuple(sorted(s+t)) for s in all_shapes for t in shapes}
    assert sorted(all_shapes)==list(map(tuple,ref['shape_list']))
    mx={tuple(a for k in p['order'] for a in f[k]) for f in families}
    assert mx=={tuple(map(tuple,x)) for x in load('data/families.json')}
    print('PASS',tested,'block tuples,',len(all_shapes),'shapes and',len(mx),'maximum families')
if __name__=='__main__':main()
