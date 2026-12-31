"""Second enumeration of the finite tests for the uniform degree bound.
Use all labelled edge counts, fix only the singleton order, and invert the
10-by-10 matrix of pair incidences. All arrays are signed integers.
"""
import limit
from itertools import combinations, combinations_with_replacement, permutations, product
from collections import Counter
from functools import lru_cache
from pathlib import Path
import sympy as sp
import numpy as np
root=Path(__file__).resolve().parents[1]
V=range(5)
edges=tuple(combinations(V,2))
split=tuple((i,) for i in V)+edges
def same(ij,s):
    i,j=ij
    return int((i in s)==(j in s))
C=sp.Matrix([[same(ij,s) for s in split] for ij in edges])
D=C[:,5:]
assert abs(D.det())==128
H=128*D.inv()
assert all(q.is_Integer for q in H)
H=np.array(H.tolist(),dtype=np.int64)
assert np.abs(H).max()<=128
normals=set()
for s,t,u in combinations(split,3):
    pts=sp.Matrix([[int(i in a) for i in V] for a in [tuple(V),s,t,u]])
    null=pts.nullspace()
    if len(null)==1:
        h=null[0]
        normals.add(tuple(j for j,a in enumerate(split) if sum(h[i] for i in a)==0))
assert len(normals)==45
@lru_cache(None)
def residues(E):
    return np.array([[w.count(i) for i in range(10)]
                     for w in combinations_with_replacement(range(10),E)],dtype=np.int64)
@lru_cache(None)
def stabilizer(a):
    return np.array([[edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges]
                     for p in permutations(V) if tuple(a[i] for i in p)==a],dtype=np.int64)
def signs(a,w):
    marks=[i for i,z in enumerate(a) for _ in range(z)]
    if not marks:
        return True
    for eps in product((-1,1),repeat=len(marks)):
        constants={}
        for ij,q in zip(edges,w):
            orders=Counter()
            for k,e in zip(marks,eps):
                orders[2*e if k in ij else -e]+=2 if k in ij else 1
            if q and max(orders.values())>q:
                break
            if not q:
                if len(orders)!=1:
                    break
                target=next(iter(orders))
                if any((i,target) in constants for i in ij):
                    break
                for i in ij:
                    constants[i,target]=1
        else:
            return True
    return False

lines=(root/'results/low173.log').read_text().splitlines()
rows=[tuple(map(int,t.split())) for t in lines[1:-1]]
assert [(g,n,A) for g,n,A,*_ in rows]==sorted((g,n,A) for n in range(3,15)
       for g in range(3,6) for A in range(4) if (n-g)%3==0 and 3*A>=n-g and A<=g-2)
# Recheck the final column using the residual vector directly and set partitions.
def more(t,n):
    marks=t[:5]
    weight={frozenset(I):v for I,v in zip(edges,t[5:])}
    residual=C*sp.Matrix(t)
    occupied=[set(ij) for ij,v in zip(edges,residual) if v<n]
    assert all(v<=n for v in residual)
    for h in V:
        rest=set(V)-{h}
        matching={frozenset([frozenset(pair),frozenset(rest-set(pair))])
                  for pair in combinations(sorted(rest),2)}
        sums=sorted(sum(weight[e] for e in matching_pair) for matching_pair in matching)
        assert len(sums)==3
        if all(h in I for I in occupied) and any(x%2 for x in sums):
            return False
        if sum(t[5:])==2*n and sum(marks)==marks[h]:
            if marks[h]==1 and sums[0]==2 and sums[1]==sums[2] in (2,3):
                return False
            if marks[h]==2 and {v for I,v in weight.items() if h in I}=={2}:
                return False
    return True

survivors=[]
for g,n,A,b,E,c1,c2,c3,c4 in rows:
    assert b+A==(7*n-g)//3 and E==10*n-6*A-4*b
    R=residues(E)
    profiles=set()
    for a in combinations_with_replacement(range(A+1),5):
        if sum(a)!=A:
            continue
        rhs=np.array([n-sum(a[k] for k in V if k not in ij) for ij in edges],dtype=np.int64)-R
        Y=rhs@H.T
        Y=Y[(Y.min(axis=1)>=0)&((Y%128).max(axis=1)==0)]//128
        act=stabilizer(a)
        for w in Y:
            if w.sum()==b:
                profiles.add(a+min(map(tuple,w[act].tolist())))
    plane=[t for t in profiles if max(sum(t[i] for i in z) for z in normals)<=n]
    signed=[t for t in plane if b<2*n or signs(t[:5],t[5:])]
    assert (len(profiles),len(plane),len(signed))==(c1,c2,c3)
    if g==3 or n==14:
        assert not signed
    final=[t for t in signed if more(t,n)]
    assert len(final)==c4
    survivors.extend((g,n,A,''.join(map(str,t))) for t in sorted(final))
    print(g,n,A,len(profiles),len(plane),len(signed),len(final))
rows_out=['g\tn\tA\tprofile']+['\t'.join(map(str,t)) for t in survivors]
assert len(survivors)==76
assert ('\n'.join(rows_out)+'\n').encode('ascii')==(root/'results/low173.tsv').read_bytes()
print('All four columns of 19 tests and all 76 profiles reproduced by matrix inversion.')
