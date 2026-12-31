"""Pair log rows from GST v3.123. Imported by shared123."""
from collections import Counter
from itertools import pairwise, product
from math import gcd
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Assertions are required")

quadratic = "FHIJLNO"
blocks = dict(zip("ABFGHIJKLMNO","1 2 12 13 14 15 23 24 25 34 35 45".split()))
contrasts = []
for v in product(range(-2,3),repeat=5):
    if sum(v) or gcd(*v)!=1 or v<tuple(-a for a in v):
        continue
    signed = {}
    degree = 9
    for c, block in blocks.items():
        z = sum(v[int(i)-1] for i in block)
        signed[c], signed[c.lower()] = z,-z
        if z==0:
            degree -= 1 + (c in quadratic)
    contrasts.append((degree,signed))
assert len(contrasts)==165


def system(w,d,r,s):
    assert type(r)==type(s)==int and 0 <= r < s < len(w)
    names = w.upper()
    n = len(w)
    hidden = [a for a in quadratic if a not in names]
    # A slot denotes its absolute projective ratio. A hidden letter
    # denotes the product for the conjugate pair. C is the common
    # absolute evaluation ratio after removing block multipliers.
    labels = [i for i in range(n) if i not in (r,s)] + hidden + ['C','2','3']
    def vec(f):
        return tuple(f.get(v,0) for v in labels)
    strict = [vec({'2':1}),vec({'3':1,'2':-1}),vec({'2':2,'3':-1})]
    equal = []
    # The log ratio increases from r to s on each arc.
    for order in (list(range(r+1,s)),[j%n for j in range(r-1,s-n,-1)]):
        for i,j in pairwise(order):
            strict.append(vec({j:1,i:-1}))
    for degree,sign in contrasts:
        if not sign[w[r]] or not sign[w[s]]:
            continue
        def gap_list():
            old=sign[w[r]]
            u=r
            for j in range(r+1,r+n+1):
                b=sign[w[j%n]]*(-1 if j>=n else 1)
                if b:
                    if b*old<0:
                        yield (u%n,j%n)
                    old=b
                    u=j
                elif names[j%n] not in d:
                    old=-old
        gaps=list(gap_list())
        assert len(gaps)<=degree
        if len(gaps)!=degree:
            continue
        row=Counter({'C':-1})
        for i,a in enumerate(names):
            if not sign[a]:
                row[i]+=1+(a in d)
        for a in hidden:
            if not sign[a]:
                row[a]+=1
        for i,b in [(r,-1),(s,1)]:
            k=abs(sign[names[i]])
            assert k in (1,2,3,4)
            if k in (2,4):
                row['2']+=b*(k//2)
            if k==3:
                row['3']+=b
        if not degree:
            equal.append(vec(row))
            continue
        # Each gap avoids r,s in its interior as both are visible. A gap
        # can span the whole arc. In that case neither bound is included.
        lo,hi=[],[]
        for j,k in gaps:
            assert all((p-j)%n >= (k-j)%n or p==j for p in (r,s))
            if r<=j<s:
                lo.append(j)
                hi.append(k)
            else:
                lo.append(k)
                hi.append(j)
        assert s not in lo and r not in hi
        if r not in lo:
            t=row.copy()
            t.update(lo)
            strict.append(tuple(-a for a in vec(t)))
        if s not in hi:
            t=row.copy()
            t.update(hi)
            strict.append(vec(t))
    return strict,equal


