"""Exact combinatorial and synthetic checks, GST v3.80."""
import adaptive80 as a
from weighted77 import E, V, x, pol, matrix
from fixed78 import ALPHA
from itertools import combinations, combinations_with_replacement
from collections import Counter
from unittest.mock import patch
from sympy import Matrix, Rational, SparseMatrix, symbols, expand

def counts():
    profiles = Counter()
    blocks = {e: [f for f in E if len(set(e)&set(f)) != 1] for e in E}
    for n in range(9):
        for inds in combinations_with_replacement(range(10), n):
            m = Counter(inds)
            if max(m.values(), default=0) > 5:
                continue
            d = {e:m[i] for i,e in enumerate(E)}
            scores = {e:sum(d[f] for f in blocks[e]) for e in E}
            p = a._pivot(d)
            assert p==min(scores, key=scores.get)
            assert sum(scores.values())==4*n and scores[p]<=2
            profiles[scores[p]] += 1
    assert a._pivot(dict.fromkeys(E,1)) is None
    print("Formal excess vectors with sum at most eight:",sum(profiles.values()))
    print("Minimum block excess (score, frequency):",sorted(profiles.items()))
    c=Counter()
    for e,f in combinations(E,2):
        pivots=[p for p in E if e not in blocks[p] and f not in blocks[p]]
        c[(bool(set(e)&set(f)),len(pivots))]+=1
    assert c=={(True,3):30,(False,4):15}
    print("Two chosen edges: 30 adjacent with 3 pivots, 15 disjoint with 4.")
    idx=0
    for r in range(1,7):
        for h in range(9):
            for d in range(0,7):
                assert min(r,h+d)>=r if d>=max(0,r-h) else min(r,h+d)<r
                idx+=1
    print("Truncated order identities:",idx)

def checks():
    b={e:pol(1) for e in E}
    for j,e in enumerate(E):
        for k in range(6):
            b[e] *= pol(x-6*j-k)
    c={e:Rational(i+2,i+1) for i,e in enumerate(E)}
    u,v=pol(x*x+1),pol(2*x-5)
    g=pol(x+3)**6
    with patch.object(a,'validate',return_value=(None,b,c)):
        for pivot in E:
            inner=tuple(e for e in E if e==pivot or set(e).isdisjoint(pivot))
            with patch.object(a,'_pivot',return_value=pivot),patch.object(
                    a,'_wronskian',side_effect=(u*g,v*g)*2):
                raw,p,edges=a.adaptive_matrix80(b,c)
                small,r,none=a.adaptive_matrix80(b,c,raw=False)
                assert p==r==pivot and edges==inner[:2] and none==()
                assert raw.shape==(46,25) and small.shape==(34,16)
                full=matrix(ALPHA,b,c,edges)
                assert raw==full[:34,:].col_join(full[85:,:])
                assert small==raw[:34,:]*a._lift(c,pivot,u,v)
        for k in range(9):
            h=pol(x+9)**(8-k)
            for j in range(k):
                h*=pol(x-j)
            with patch.object(a,'_wronskian',side_effect=(h*u,h*v)):
                assert (a.adaptive_matrix80(b,c)[0] is None)==(k>2)
    for raw in (True,False):
        n,m=(46,25) if raw else (34,16)
        M=SparseMatrix(n,m,{(j,j):1 for j in range(m-1)})
        lift=None if raw else a._lift(c,(1,2),u,v)
        for rank in (m-1,m):
            if rank==m:
                M[m-1,m-1]=1
            with patch.object(a,'_adaptive',return_value=(M,lift,None,())):
                result,s=a.adaptive_test80(b,c,raw=raw)
                assert result==rank and (s is None)==(rank==m)
                if s is not None:
                    assert s[5]==pol(x**4)
    print("Synthetic matrices: 10 raw and 10 restricted. Overlap controls: 9. Rank controls: 4.")
    print("Validation and decics replaced only in synthetic matrix checks. No global example.")

def triple():
    A,B,C,F=symbols('A B C F')
    block=Matrix([[0,A,-C],[-A,0,B],[C,-B,0]])
    assert block*Matrix([F*B,F*C,F*A])==Matrix.zeros(3,1) and block.rank()==2
    print("Three-label skew kernel verified symbolically.")
if __name__=='__main__':
    counts()
    triple()
    checks()
