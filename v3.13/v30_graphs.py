"""Simple adjacency sets. No dynamics runs on the labels used for construction."""
from collections import deque

def make(a):
    g=[]
    def edge(i,j):
        assert i!=j and j not in g[i]
        g[i].add(j);g[j].add(i)
    def new(parent=None):
        x=len(g);g.append(set())
        if parent is not None:edge(parent,x)
        return x
    def tree(i,r):
        v=new(i)
        if r>1:tree(v,r//2);tree(v,r//2)
    def mark(i):
        v=new(i);new(v);w=new(v);tree(w,2);tree(w,4)
    rail=[[],[],[]]; hubs=[];tags=[]
    for digit in a:
        s=new();hubs.append(s)
        for lane in range(3):
            f=new(s);rail[lane].append(new(f));z=new(f)
            ports=[new(z),new(z)]
            paths=[]
            for b in (0,1):
                u=ports[b];row=[]
                for j in range(1,12):
                    before=len(g);u=new(u)
                    if j%3==1:mark(u)
                    else:new(u)
                    row.append(tuple(range(before,len(g))))
                edge(u,ports[b^((digit>>lane)&1)])
                paths.append(row)
            tags.append(paths)
    for row in rail:
        for i,v in enumerate(row):edge(v,row[i-1])
    assert len(g)==436*len(a) and sum(map(len,g))==888*len(a)
    assert {len(x) for x in g}=={1,3}
    return g,hubs,tags

def dist(g,s,limit=None):
    d={s:0};todo=deque([s])
    while todo:
        v=todo.popleft()
        if limit is not None and d[v]>=limit:continue
        for u in g[v]:
            if u not in d:d[u]=d[v]+1;todo.append(u)
    return d
def decode(g):
    # Only g enters. Peel hanging trees and sum the branch sizes.
    deg=list(map(len,g));w=[1]*len(g)
    q=deque(i for i,x in enumerate(deg) if x==1)
    while q:
        v=q.popleft();deg[v]=0
        for u in g[v]:
            if deg[u]:
                deg[u]-=1;w[u]+=w[v]
                if deg[u]==1:q.append(u)
    K={i for i,d in enumerate(deg) if d}
    V={v for v in K if w[v]==14}
    L={v for v in K if w[v]==2}
    P={u for v in V for u in g[v] if deg[u] and u not in L}
    Z={v for v in K if len(g[v]&P)==2}
    def one(s):
        a,=s
        return a
    F={one(g[z]-P):z for z in Z}
    S={v for v in K if g[v]<=F.keys() and len(g[v])==3}
    R={f:one(g[f]-S-{z}) for f,z in F.items()}
    def bit(z):
        a,b=g[z]&P
        seen={z,a};q=[a]
        for v in q:
            for u in g[v]-seen:
                if deg[u]:seen.add(u);q.append(u)
        return int(b in seen)
    first=min(S); row=sorted(R[f] for f in g[first])
    lane=set(R.values())
    out=[];prev=None
    while True:
        fs=[one(g[r]&F.keys()) for r in row]
        s=one(g[fs[0]]&S)
        assert all(s in g[f] for f in fs)
        if out and s==first:break
        out.append(sum(bit(F[f])<<j for j,f in enumerate(fs)))
        def hub(r):return one(g[one(g[r]&F.keys())]&S)
        way=min(g[row[0]]&lane) if prev is None else one((g[row[0]]&lane)-{prev})
        dest=hub(way)
        prev=row[0]
        row=[one([v for v in g[r]&lane if hub(v)==dest]) for r in row]
    assert len(out)==len(S)==len(g)//436
    return out

def relabel(g,offset):
    # Deterministic permutation for every input size.
    p=list(range(len(g)))
    for i in range(len(g)):
        j=(13*i*i+17*i+offset)%len(g)
        p[i],p[j]=p[j],p[i]
    h=[None]*len(g)
    for i,s in enumerate(g):h[p[i]]={p[x] for x in s}
    return h

def certificate(a,b,d):
    # Candidate bijection between two balls on the same labelled support.
    # For each changed switch, exchange its two L-side half paths.
    assert len(a)==len(b)
    g,x,tags=make(a);f,y,_=make(b)
    u=dist(g,x[3],d);v=dist(f,y[3],d)
    perm={i:i for i in u}
    for k,paths in enumerate(tags):
        j,p=divmod(k,3)
        if (a[j]^b[j])>>p&1:
            for side in [0,1]:
                for l in range(6,11): # position 7 through 11
                    for i,o in zip(paths[side][l],paths[1-side][l]):
                        if i in u:perm[i]=o
    ok=perm[x[3]]==y[3] and len(u)==len(v) and set(perm.values())==v.keys()
    if ok:
        ok=all({perm[w] for w in g[i] if w in u}=={w for w in f[perm[i]] if w in v} for i in u)
    return ok,len(u),sum(w in u for i in u for w in g[i])//2
