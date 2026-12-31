"""Finite checks of the selection step and limiting Hermite system in Theorem 3."""
import resource
from itertools import product
from math import comb
from fractions import Fraction as Q
soft, hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27_500_000_000) if v>=0),hard))
if not __debug__:
    raise SystemExit("Enable assertions")

def compositions(r):
    if r==0:
        yield ()
    for first in range(1,r+1):
        for rest in compositions(r-first):
            yield (first,)+rest

def check(exponents,qs):
    # Nodes 1,...,len(qs). Derivative rows divided by the factorial of the order.
    mat=[]
    for u,q in enumerate(qs,1):
        for h in range(q):
            mat.append([Q(comb(j,h)*u**(j-h)) if j>=h else Q(0) for j in exponents])
    r=len(mat)
    assert len(exponents)==r+1
    for j in range(r):
        k=next(k for k in range(j,r) if mat[k][j])
        mat[j],mat[k]=mat[k],mat[j]
        p=mat[j][j]
        mat[j]=[a/p for a in mat[j]]
        for i in range(r):
            if i!=j:
                mat[i]=[a-mat[i][j]*b for a,b in zip(mat[i],mat[j])]
    d=[-row[-1] for row in mat]+[Q(1)]
    assert all(d[k]*d[k+1]<0 for k in range(r))
    for u,q in enumerate(qs,1):
        for h in range(q+1):
            v=sum(c*comb(j,h)*u**(j-h) for j,c in zip(exponents,d) if j>=h)
            assert (v==0)==(h<q)

print("M,patterns,positive_counts,systems")
for m in range(1,9):
    total=counts=systems=0
    seen=set()
    for signs in product((-1,0,1),repeat=m):
        total+=1
        seq=[s for s in signs if s]+[1]
        V=sum(a!=b for a,b in zip(seq,seq[1:]))
        assert seq[0]==(-1)**V
        starts=[]
        for j,s in enumerate(signs,1):
            if s and (not starts or signs[starts[-1]-1]!=s):
                starts.append(j)
        for r in range(V%2,V+1,2):
            counts+=1
            idx=tuple(starts[:r])
            assert len(idx)==r
            if r:
                assert idx[0]==next(j for j,s in enumerate(signs,1) if s)
                assert [signs[j-1] for j in idx]==[(-1)**(r-i) for i in range(r)]
                if idx not in seen:
                    seen.add(idx)
                    for qs in compositions(r):
                        check(idx+(m+1,),qs)
                        systems+=1
            elif starts:
                assert signs[starts[0]-1]==1
    assert total==3**m and systems==(3**m-1)//2
    print(m,total,counts,systems,sep=",")
