"""Separate inclusion-exclusion count on the 23 essential tests.
Input options are shared with the two main counts. No use of profiles.spectrum.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from instance import *
from collections import Counter
from math import prod
from random import Random
from functools import cache,lru_cache
from reuse import build
G=groups()
P=load('data/profiles.json')
tests=[TESTS[i] for i in P['essential_indices']]
choices=[G[k] for k in 'T1 Q4 Q22 T0 Q21 Q13 Q11 Q14 Q16 Q19'.split()]
rest=[t for t in G.values() if t not in choices]
assert len(choices)+len(rest)==len(G)
old=load('previous/upstream/records72.json')
ov={frozenset(r['removed']) for r in old}
dims=[(1<<len(a))-1 for a in choices]
def reject(q):
    return tuple(sum(1<<i for i,opt in enumerate(group)
                     if all(V[j]&q for j in opt)) for group in choices)
def count():
    # Compress identical intersections. Keep their signed multiplicities.
    c={tuple(dims):1}
    for q in tests:
        x=reject(q)
        step=Counter(c)
        for a,w in c.items():
            key=tuple(y&z for y,z in zip(a,x))
            if all(key):step[key]-=w
        c={a:w for a,w in step.items() if w}
    print('Nonzero inclusion-exclusion terms after merging',len(c),flush=True)
    assert sum(n*prod(v.bit_count() for v in a) for a,n in c.items())*prod(len(g) for g in rest)==2288053248
    # Rebuild every coefficient by multiplying the signed intersection polynomials.
    @cache
    def poly(k,m):
        return Counter((sum(len(V[j]) for j in a),sum(V[j] in ov for j in a))
                       for i,a in enumerate(choices[k]) if m>>i&1)
    base={(21,21):1}
    for group in rest:
        step=Counter()
        for opt in group:
            assert all(all(V[j]&q for j in opt) for q in tests)
            w=sum(len(V[j]) for j in opt)
            r=sum(V[j] in ov for j in opt)
            for (z,s),b in base.items():
                step[w+z,r+s]+=b
        base=step
    @lru_cache(maxsize=192)
    def suffix(key):
        if not key:return base
        i=len(choices)-len(key)
        out=Counter()
        for (w,r),n in poly(i,key[0]).items():
            for (z,s),b in suffix(key[1:]).items():
                out[w+z,r+s]+=n*b
        return out
    joint=Counter()
    for a,n in c.items():
        for t,w in suffix(a).items():
            joint[t]+=w*n
    target={(a,b):count for a,b,count in P['bivariate']}
    assert target=={t:n for t,n in joint.items() if n}
    print('PASS',len(target),'coefficients, total',sum(joint.values()))

def check_access():
    from profiles import unrank,rank,size
    rng=Random(31599)
    for t in range(1000):
        i=rng.randrange(size())
        ids=unrank(i)
        assert rank(ids)==i
        assert all(any(V[j].isdisjoint(q) for j in ids) for q in TESTS)
    queries={frozenset(a)-{c} for a in F for c in a}
    six={frozenset(a)-{139,c} for a in F for c in a-{139}}
    for j in LISTS['J62a']:
        for regime,Q0 in [(False,queries),(True,six)]:
            d=build(j,regime)
            assert len(d['records'])==66-regime and d['total_violations']==434-regime
            v=[set(violations(r['labels'],CELLS,r['bits'])) for r in d['records']]
            assert all(any(not a&b for b in v) for a in Q0)
            assert all(all((a-{139} if regime else a)&b for b in v) for a in F)
    print('PASS 1000 rank round trips and all 16 maximum-retention examples')
if __name__=='__main__':
    count()
    check_access()
