"""Inclusion-exclusion on the 23 tests with direct products of polynomials."""
from base import *
from collections import defaultdict
from functools import lru_cache
# Rebuild the active option sets from the stored product, without suffix counts.
weights={int(k):v for k,v in load('data/counts.json')['ordinary'].items()}
tests=[set(load('previous/data/tests.json')[j]) for j in P['essential_indices']]
factors=[]
outside=[[(sum(len(V[i]) for i in range(20)),prod(weights[i] for i in range(20)))]]
def raw(opt):
    # A profile using a missing dictionary entry cannot contribute.
    return sum(len(V[j]) for j in opt),prod(weights.get(j,0) for j in opt)
for k,opts in P['groups'].items():
    assert opts==list(map(list,old.G[k]))
    masks=[sum(1<<i for i,t in enumerate(opts) if all(q&V[j] for j in t)) for q in tests]
    full=(1<<len(opts))-1
    if all(m==full for m in masks):outside.append(list(map(raw,opts)))
    else:factors.append((masks,full,list(map(raw,opts))))
assert len(factors)==9
factors.sort(key=lambda t:-len(set(t[0])))
terms={tuple(t[1] for t in factors):1}
for j in range(23):
    A=Counter(terms)
    for box,c in terms.items():
        r=tuple(x&t[0][j] for x,t in zip(box,factors))
        if all(r):A[r]-=c
    terms={m:n for m,n in A.items() if n}
assert len(terms)==8676
def times(a,b):
    tmp=defaultdict(int)
    for d,n in a.items():
        for e,m in b:tmp[d+e]+=n*m
    return dict(tmp)
@lru_cache(maxsize=2048)
def polynomial(box):
    if not box:return {0:1}
    t=factors[len(factors)-len(box)][2]
    return times(polynomial(box[1:]),[t[i] for i in indexes(box[0])])
r=Counter()
for key,f in terms.items():
    for k,n in polynomial(key).items():r[k]+=f*n
for options in outside:r=times(r,options)
z={int(k):n for k,n in load('data/weighted.json')['by_cost_six'].items()}
assert {k:n for k,n in r.items() if n}==z
print('PASS 8676 signed terms, 36 weighted coefficients and six-bit total')
