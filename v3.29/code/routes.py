"""Explicit interval assignments and step-by-step lifts of the equalities."""
import sys
from base import *
from model import graph
cap={2:4,3:4,7:7,12:4,14:2,15:9,16:2,17:7,18:2}
bg={i:next(e for e in sorted(below(src['III'][i])) if kind(*e)=='D'
           and len(paths(*e)[0])==n+1) for i,n in cap.items()}
split={a:next(S for j in range(len(cap)+1) for S in combinations(cap,j)
              if sum(cap[i] for i in S)==a) for a in range(14,21)}
for a in range(21,27):
    split[a]=tuple(i for i in cap if i not in split[41-a])
assert all(sum(cap[i] for i in S)==a for a,S in split.items())

def marks_for(i,j,a):
    A=split[a]
    return [(1,j,A),(i,1,[j for j in cap if j not in A])]

def placement(v,p,q,fix,plan):
    T=paths(571,v)
    H=len(T[p])-1
    assert H==len(T[q])-1 and (571,v) in below(src['III'][6])
    groups=[]
    for i,j,S in plan:
        t=[k for k in S for _ in range(cap[k])]
        groups.append((i,j,t))
    assert Counter(k for i,j,t in groups for k in t)==cap
    intervals={'6':[571,v,p,q]}
    for k,(u,w) in bg.items():intervals[str(k)]=[u,w,0,0]
    obj=dict(ideal='III',digits={str(k):v for k,v in fix.items()},intervals=intervals)
    for side,n in enumerate(('first','second')):
        W=[]
        for l in range(H+1):
            for g in groups:
                if g[side]==l:W.extend(g[2])
            if l<H:W.append(6)
        obj[n]=W
    return obj

def word(obj,side):
    local={}
    for k,(u,v,p,q) in obj['intervals'].items():
        t=paths(u,v)[(p,q)[side]]
        local[int(k)]=iter(zip(t,t[1:]))
    return [(x,)+next(local[x]) for x in obj[('first','second')[side]]]

def plain(w):
    marks={}
    c=0
    for t in w:
        if t[0]==6:c+=1
        else:
            assert t not in marks
            marks[t]=c
    return marks

def analyze(obj):
    X,Y=(plain(word(obj,t)) for t in [0,1])
    assert X.keys()==Y.keys() and len(X)==41
    dst={x:i for i,x in enumerate(Y)}
    K=sum(dst[x]>dst[y] for x,y in combinations(X,2))
    return K,Counter((X[x],Y[x]) for x in X)

def lift(obj,w):
    # Every retained path on these walks has the same length. Before each
    # edit follow a monotone sequence of exterior cuts, computed backward.
    u,v,p,q=obj['intervals']['6']
    T=paths(u,v)
    rules=book({int(k):d for k,d in obj['digits'].items()})
    E=graph(u,v)
    assert (w[0],w[-1])==(p,q)
    W,end=word(obj,0),word(obj,1)
    X,Y=plain(W),plain(end)
    rank={z:j for j,z in enumerate(Y)}
    pos=X.copy()
    schedules={}
    for pair in sorted(set(zip(X.values(),[Y[z] for z in X]))):
        begin,end_cut=pair
        bound=end_cut
        seq=[]
        for x,y in reversed(list(zip(w,w[1:]))):
            l,r,s,*_=E[x,y]
            if l<bound<r:bound=l if begin<=end_cut else r
            assert min(begin,end_cut)<=bound<=max(begin,end_cut),(v,p,q,w,pair,l,r,s)
            seq.append(bound)
        schedules[pair]=seq[::-1]
    moves=[]
    def arrange(target):
        assert len(W)==len(target)
        for j,x in enumerate(target):
            k=W.index(x,j)
            while k>j:
                assert W[k-1][0]!=W[k][0]
                W[k-1],W[k]=W[k],W[k-1]
                moves.append(k-1)
                k-=1
        assert W==target
    for stage,(x,y) in enumerate(zip(w,w[1:])):
        l,r,s,row,d,_=E[x,y]
        assert r==s and row<0
        t=T[x]
        for z,k in pos.items():
            b=Y[z]
            j=schedules[X[z],b][stage]
            assert min(k,b)<=j<=max(k,b) and not l<j<r
            pos[z]=j
        target=[]
        for j in range(len(t)):
            target.extend(sorted((z for z in pos if pos[z]==j),key=rank.get))
            if j<len(t)-1:target.append((6,t[j],t[j+1]))
        arrange(target)
        n=[j for j,z in enumerate(W) if z[0]==6][l]
        assert W[n:n+r-l]==[(6,t[j],t[j+1]) for j in range(l,r)]
        alt=rules[t[l:r+1]]
        assert alt==T[y][l:s+1]
        W[n:n+r-l]=[(6,i,j) for i,j in zip(alt,alt[1:])]
        moves.append([n,r-l])
    arrange(end)
    K,m=analyze(obj)
    assert len(moves)==K+len(w)-1+sum(n*abs(i-j) for (i,j),n in m.items())
    return moves

def shortest_paths(G,T,p):
    P={p:[p]}
    todo=[p]
    for x in todo:
        for y in sorted(G[x]):
            if len(T[y])==len(T[p]) and y not in P:
                P[y]=P[x]+[y]
                todo.append(y)
    return P

