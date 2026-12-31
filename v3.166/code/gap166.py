"""Exact enumeration of Section 5, over fixed labels for each of four residual graphs."""
import limit
from itertools import combinations,combinations_with_replacement,permutations,product
from collections import Counter
from sympy import Matrix

V=tuple(range(5))
pairs=tuple(combinations(V,2))
cases=(((0,1),(0,2),(0,3),(0,4)),((0,1),)*4,
       ((0,1),(0,1),(0,2),(0,2)),((0,1),(0,1),(2,3),(2,3)))
def canonical(G):
    return min(tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in G))
               for p in permutations(V))
all_four=[]
for G in combinations_with_replacement(pairs,4):
    if all(sum(G.count(e) for e in combinations(J,2))%2==0
           for J in combinations(V,3)):
        all_four.append(G)
assert {canonical(G) for G in all_four}=={canonical(G) for G in cases}
assert len(all_four)==60
M=Matrix([[int(e==p or set(e).isdisjoint(p)) for p in pairs] for e in pairs])
assert M.det()==128
print("60 labelled residual graphs in four orbits. Degree matrix determinant 128.")

def admissible(A,G,*,single_sign=True):
    e=Counter(G)
    r=[sum(i in edge for edge in G) for i in V]
    for a in product(range(A+1),repeat=5):
        if sum(a)!=A:
            continue
        shifts=[r[i]+r[j]-e[i,j] for i,j in pairs]
        assert all(k%2==0 for k in shifts)
        w={(i,j):A-1-a[i]-a[j]+k//2 for (i,j),k in zip(pairs,shifts)}
        n=3*A+2
        assert sum(w.values())==2*n
        for i,j in pairs:
            assert (A-a[i]-a[j]+w[i,j]+e[i,j]+sum(w[p] for p in pairs
                    if i not in p and j not in p))==n
        if any(w[p]<e[p] for p in pairs):
            continue
        missing=[p for p in pairs if w[p]==0]
        if any(0<a[i]+a[j]<A for i,j in missing):
            continue
        hit=[sum(i in p for p in missing) for i in V]
        if any(a[i] and hit[i]>1 for i in V):
            continue
        for x in product(*(range(k+1) for k in a)):
            # x[i] is the positive sign degree. A missing pair forces
            # either 0 or a[i] at each of its endpoints.
            if single_sign and any(hit[i] and 0<x[i]<a[i] for i in V):
                continue
            if all(w[i,j]==0 or w[i,j]>=2*max(x[i]+x[j],a[i]+a[j]-x[i]-x[j])
                   for i,j in pairs):
                yield a,tuple(w.values())
                break

for A in range(2,7):
    rows=[list(admissible(A,G)) for G in cases]
    totals=list(map(len,rows))
    print("A",A,"n",3*A+2,"counts",*totals)
    if A<6:
        assert sum(totals)==0
    else:
        assert totals==[1,0,1,0]
        assert rows[0]==[((2,1,1,1,1),(4,)*10)]
        assert rows[2]==[((2,1,1,1,1),(4,4,4,4,5,4,4,4,4,3))]
        for i in (0,2):
            print("I" if i==0 else "III",*rows[i][0])

# A control for the endpoint restriction used in (63).
control = [len(list(admissible(4,G,single_sign=False))) for G in cases]
assert control == [6,0,0,4]
print("Control at A=4 without the single-sign test:", *control)
