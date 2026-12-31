"""Crossing matrices and shortest paths on one or two moving cuts."""
from heapq import heappop,heappush

def start(n):
    return tuple(tuple(abs(i-j) for j in range(n+1)) for i in range(n+1))

def push(M,edit):
    a,b,c=edit
    legal=[(k,k if k<=a else k+c-b) for k in range(len(M[0])) if k<=a or k>=b]
    return tuple(tuple(min(r[k]+abs(z-j) for k,z in legal)
                 for j in range(len(r)+c-b)) for r in M)

def two(T,G,q,j0,a,b):
    # All allowed edges cost one. The union relaxes every actual system.
    D={(q,j0,1):0}
    heap=[(0,q,j0,1)]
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
    assert D[q,j0,1]==0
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

