"""Union-of-paths bounds from v3.26."""
from base import *

def floors(T):
    # Compute M_h from the undirected union of paths of length at least h.
    H=[len(t)-1 for t in T]
    R={}
    for h in set(H):
        U={v for t in T if len(t)-1==h for v in t}
        A=defaultdict(set)
        for t in T:
            if len(t)-1>=h:
                for i,j in zip(t,t[1:]):
                    A[i].add(j)
                    A[j].add(i)
        D={i:bfs(A,i) for i in sorted(A)}
        R[h]={i:{j:min(D[i][x]+D[x][j] for x in U) for j in A} for i in A}
    return R

