"""Optional direct check at all integer weights by sparse-matrix shortest paths.

Uses the same model and the proposed marks, without the two-cut search routine
or interpolation. Requires NumPy and SciPy. No rounding is used.
"""
from spectrum import ROOT,read_pairs,graph,paths
from itertools import product
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

def check(v,rows):
    T=paths(571,v)
    cuts=[range(len(x)) for x in T]
    ids={(x,k,l):idx for idx,(x,k,l) in enumerate(
         (x,k,l) for x,c in enumerate(cuts) for k,l in product(c,repeat=2))}
    edges=[]
    for (x,k,l),n in ids.items():
        if k:edges.append((n,ids[x,k-1,l],1))
        if l:edges.append((n,ids[x,k,l-1],2))
    for (x,y),(left,right,end,*_) in graph(571,v).items():
        if x>y:continue
        pairs=[(k,k if k<=left else k+end-right) for k in cuts[x]
               if k<=left or k>=right]
        for (k,i),(l,j) in product(pairs,repeat=2):
            edges.append((ids[x,k,l],ids[y,i,j],0))
    X,Y,tags=np.array(edges).T
    targets=sorted(set((q,j) for _,p,q,h,r,t,i,j in rows))
    starts=[ids[q,j,1] for q,j in targets]
    for a in range(14,27):
        w=np.array([1,a,41-a])[tags]
        G=csr_matrix((w,(X,Y)),shape=(len(ids),)*2)
        assert G.nnz==len(edges)
        D=dijkstra(G,directed=False,indices=starts)
        for end,p,q,h,r,t,i,j in rows:
            assert end==v and D[targets.index((q,j)),ids[p,1,i]]==t+a*(j-1)+(41-a)*(i-1)
    print('PASS',v,len(rows),'pairs x 13 splits')
    return len(rows)*13

P=read_pairs(ROOT/'results/candidates.csv')
n=sum(check(v,[r for r in P if r[0]==v]) for v in (530,497,489,479,443))
assert n==33111
print('PASS',n,'direct two-cut comparisons')
