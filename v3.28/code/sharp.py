"""Lower witnesses uniform in every digit except 626 and 756."""
from model import graph,allowed,criterion,ends
from base import *
from floors import floors
from heapq import heappop, heappush
import sys

required={626:1,756:2}
def build(u,v,fix):
    T=paths(u,v)
    G=[[] for _ in T]
    common=[[] for _ in T]
    for (x,y),e in graph(u,v).items():
        if allowed(e,fix):
            l,r,s,k,d,c=e
            shared=k<0 or k in fix
            G[x].append((y,l,r,s,1 if shared else 1+c))
            if shared:common[x].append(y)
    return T,G,common

def constrained(T,common,p):
    root=p,len(T[p])-1
    D={root:0}
    queue=[root]
    for x,h in queue:
        for y in common[x]:
            t=y,min(h,len(T[y])-1)
            if t not in D:
                D[t]=D[x,h]+1
                queue.append(t)
    return D

def two(T,G,p,i,a,b):
    # All allowed edges cost one. The union relaxes every actual system.
    D={(p,1,i):0}
    heap=[(0,p,1,i)]
    while heap:
        d,x,j,k=heappop(heap)
        if D[x,j,k]!=d:continue
        def add(y,r,s,w):
            key=y,r,s
            if d+w<D.get(key,10**9):
                D[key]=d+w
                heappush(heap,(d+w,y,r,s))
        if j:add(x,j-1,k,a)
        if k:add(x,j,k-1,b)
        if j+1<len(T[x]):add(x,j+1,k,a)
        if k+1<len(T[x]):add(x,j,k+1,b)
        for y,l,r,s,_ in G[x]:
            if not (l<j<r or l<k<r):
                add(y,j if j<=l else j+s-r,k if k<=l else k+s-r,1)
    assert len(D)==sum(len(t)**2 for t in T)
    # All edges are reversible, so these potential inequalities give a
    # lower certificate even without relying on the search order.
    assert D[p,1,i]==0
    for (x,j,k),d in D.items():
        if j:assert abs(D[x,j-1,k]-d)<=a
        if k:assert abs(D[x,j,k-1]-d)<=b
        for y,l,r,s,_ in G[x]:
            if not (l<j<r or l<k<r):
                assert D[y,j if j<=l else j+s-r,k if k<=l else k+s-r]<=d+1
    return D

def single(T,G,p,i):
    # An upper bound for 41 copies of one mark. Each edge includes its
    # worst simulation overhead. No constraint on the running minimum.
    D={(p,i):0}
    heap=[(0,p,i)]
    while heap:
        d,x,j=heappop(heap)
        if D[x,j]!=d:continue
        def add(y,k,w):
            if d+w<D.get((y,k),10**9):
                D[y,k]=d+w
                heappush(heap,(d+w,y,k))
        if j:add(x,j-1,41)
        if j+1<len(T[x]):add(x,j+1,41)
        for y,l,r,s,w in G[x]:
            if not l<j<r:add(y,j if j<=l else j+s-r,w)
    return D

def check():
    rows_out=[]
    nstates=single_count=0
    for v in ends:
        T,G,common=build(571,v,required)
        X,Y=criterion(v)
        R=floors(T)
        h=max(R)-1
        assert h in R
        for p in X:
            i=next(k for k,x in enumerate(T[p]) if x in (499,491,481,445))
            upper=constrained(T,common,p)
            lower=constrained(T,[[y for y,*_ in A] for A in G],p)
            distances={a:two(T,G,p,i,a,41-a) for a in (14,26)}
            nstates+=sum(map(len,distances.values()))
            singles=[single(T,G,p,j) for j in range(len(T[p]))]
            for q in Y:
                rho=lower[q,h]
                assert upper[q,h]==rho
                def cost(j,k):return R[h][T[p][j]][T[q][k]]
                assert (cost(1,4),cost(i,1))==(2,i-2)
                scores=[]
                for a,D in distances.items():
                    assert D[q,4,1]==rho+2*a+(i-2)*(41-a)+43
                    scores.append(D[q,4,1])
                worst=max(singles[j][q,k]-rho-41*cost(j,k)
                          for j in range(len(T[p])) for k in range(len(T[q])))
                assert worst<=42
                single_count+=len(T[p])*len(T[q])
                rows_out.append([v,p,q,h,i,rho,*scores,worst])
    assert len(rows_out)==60
    assert prod(len(var[k]) for k in var if k not in required)==278628139008
    print('PASS 60 path pairs, 120 endpoint bounds,',nstates,'two-cut states over all runs')
    print('PASS',single_count,'single-mark bounds, largest',max(z[-1] for z in rows_out))
    return dict(columns=['v','p','q','h','i','rho','cost14','cost26','single_upper'],
                entries=rows_out,systems=278628139008,states=nstates,single_count=single_count)

if __name__=='__main__':
    Path(sys.argv[1]).write_text(json.dumps(check(),indent=1,sort_keys=True)+'\n')
