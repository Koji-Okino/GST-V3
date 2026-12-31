"""Position 7. Propagate sets of assignments in the local rewrite graph."""
from pathlib import Path
import sys, json, resource
from itertools import combinations
from math import prod
from collections import Counter
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'parent/parent/parent/code'))
import metric as M
if not __debug__:
    raise RuntimeError("Keep assertions enabled")
resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000,)*2)


def nonuniform():
    p = M.IDEALS['II'][7]
    assert p == M.IDEALS['III'][7]
    return sorted((e for e in M.parent.options(p, False) if M.STATS[e][1]),key=lambda e:(M.height(e),e))


def scan(e):
    ps = M.paths(*e)
    h = M.height(e)
    n = len(ps)
    assert {len(p)-1 for p in ps} == {h-1,h}
    long = [i for i,p in enumerate(ps) if len(p)==h+1]
    vs,_,D = M.hasse(e)
    assert max(max(t.values()) for t in D.values()) == h
    across = {(x,y) for x in vs for y in vs if D[x][y]==h}
    # A test on prefix and suffix endpoints only. No path search is used
    # to choose the two cuts once their vertices have been found.
    good = {i:[] for i in long}
    cut = {}
    for i,j in combinations(long,2):
        witness=next(((k,l) for k,x in enumerate(ps[i]) for l,y in enumerate(ps[j])
                      if (x,y) in across),None)
        if witness is not None:
            good[i].append(j)
            cut[i,j]=witness
    fixed,alt=M.pieces(e)
    rows=sorted(alt)
    rad=[len(alt[r]) for r in rows]
    N=prod(rad)
    assert N==18**(h-3)
    ALL=(1<<N)-1
    adj=[[] for i in ps]
    def add(edges, mask):
        for i,j in edges:
            adj[i].append((j,mask))
            adj[j].append((i,mask))
    add(fixed,ALL)
    for pos,r in enumerate(rows):
        stride=prod(rad[pos+1:])
        block=(ALL//((1<<(stride*rad[pos]))-1))*((1<<stride)-1)
        for a,edges in enumerate(alt[r]):
            add(edges,block<<(a*stride))

    # lost[q][s] has a 1 iff some ordered pair of type q is still
    # unreachable within s moves. Types 0,1,2: all, long, long with cuts.
    lost=[Counter() for _ in range(3)]
    for i in range(n):
        seen=[0]*n
        pending={i:ALL}
        t=0
        while pending:
            nxt={}
            for a,w in pending.items():
                seen[a] |= w
            for a,w in pending.items():
                for b,allowed in adj[a]:
                    bits=(w if allowed==ALL else w & allowed) & ~seen[b]
                    if bits:
                        nxt[b]=nxt.get(b,0)|bits
            for q,targets in enumerate((range(i+1,n),long if i in good else (),good.get(i,()))):
                u=lost[q][t]
                if u!=ALL:
                    for j in targets:
                        if j>i:
                            u |= ALL ^ seen[j]
                            if u==ALL:break
                    lost[q][t]=u
            pending=nxt
            t+=1
        assert all(v==ALL for v in seen)
    assert lost[1]==lost[2]
    def exact(table):
        prev=ALL
        for d in range(max(table)+2):
            assert (table[d] & ~prev)==0
            yield d,prev ^ table[d]
            prev=table[d]
        assert prev==0
    hist = [[d,t,(a&b).bit_count()] for d,a in exact(lost[0])
            for t,b in exact(lost[1]) if a&b]
    assert sum(c for d,t,c in hist)==N
    assert all(0<=d-t<=1 for d,t,c in hist)
    return dict(ends=e,height=h,n=n,long=len(long),rows=rows,radices=rad,
                candidates=len(cut),assignments=N,histogram=hist)
