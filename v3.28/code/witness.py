"""Explicit interval assignments and step-by-step lifts of the equalities."""
import sys
from base import *
from sharp import build,required
from model import criterion,graph,ends
from floors import floors
from detours import labels, start, push

cap={2:4,3:4,7:7,12:4,14:2,15:9,16:2,17:7,18:2}
bg={i:next(e for e in sorted(below(src['III'][i])) if kind(*e)=='D'
           and len(paths(*e)[0])==n+1) for i,n in cap.items()}
split={a:next(S for j in range(len(cap)+1) for S in combinations(cap,j)
              if sum(cap[i] for i in S)==a) for a in range(14,27)}

def marks_for(i,a):
    A=split[a]
    return [(1,4,A),(i,1,[j for j in cap if j not in A])]

def placement(v,p,q,fix,plan):
    T=paths(571,v)
    H=len(T[p])-1
    assert H==len(T[q])-1 and (571,v) in below(src['III'][6])
    groups=[]
    for i,j,S in plan:
        t=[k for k in S for _ in range(cap[k])]
        groups.append((i,j,t))
    assert Counter(k for i,j,t in groups for k in t)==cap
    if q==31 and v==530:
        i,j,t=groups[0]
        groups[:1]=[(1,2,t[:5]),(1,5,t[5:])]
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

def lift(obj,w,common=False):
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
        assert r==s and (not common or row<0 or required.get(row)==d)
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

def compare(obj):
    u,v,p,q=obj['intervals']['6']
    T=paths(u,v)
    E=edits(T,book({int(k):d for k,d in obj['digits'].items()}))
    L=labels(T,E,p)
    K,m=analyze(obj)
    res=[]
    for h,R in sorted(floors(T).items()):
        if not L[q,h]:continue
        r=len(L[q,h][0][1])-1
        bound=r+sum(n*R[T[p][i]][T[q][j]] for (i,j),n in m.items())
        full,w=min((len(w)-1+sum(n*M[i][j] for (i,j),n in m.items()),w) for M,w in L[q,h])
        res.append([h,r,bound,full,w])
    d=K+min(x[3] for x in res)
    low=K+min(x[2] for x in res)
    w=next(x[4] for x in res if x[3]+K==d and x[0]==len(T[p])-1)
    moves=lift(obj,w)
    assert len(moves)==d
    return dict(K=K,L=low,d=d,gap=d-low,marks=[[i,j,n] for (i,j),n in sorted(m.items())],
                rows=res,walk=w,moves=moves)

def old_pair():
    T=paths(571,530)
    E=edits(T,default)
    L=labels(T,E,2)
    R=floors(T)
    W={len(w)-1:w for h in R for _,w in L[31,h]}
    assert len(W)==6
    table={}
    for h,weights in [(3,{4:1,12:1}),(4,{3:3,4:3,9:1}),(5,{3:1})]:
        r=len(L[31,h][0][1])-1
        matrices=[]
        for n,w in weights.items():
            M=start(5)
            for x,y in zip(W[n],W[n][1:]):M=push(M,E[x,y])
            matrices.append((M,w))
        intercept=sum((n-r)*w for n,w in weights.items())
        excess=max(sum((M[i][j]-R[h][x][y])*w for M,w in matrices)
                   for i,x in enumerate(T[2]) for j,y in enumerate(T[31]))
        table[h]=[r,intercept,excess,sum(weights.values())]
        assert intercept+41*excess<36*sum(weights.values())
    return dict(walks=W,bounds=table)

def generate(out):
    rows=[]
    total=0
    data={}
    for v in ends:
        T,G,common=build(571,v,required)
        X,Y=criterion(v)
        for p in X:
            i=next(k for k,x in enumerate(T[p]) if x in (499,491,481,445))
            P=shortest_paths(common,T,p)
            for q in Y:
                w=P[q]
                rows.append([v,p,q,i,w])
                for a in range(14,27):
                    obj=placement(v,p,q,required,marks_for(i,a))
                    K,m=analyze(obj)
                    assert K==a*(41-a) and m=={(1,4):a,(i,1):41-a}
                    moves=lift(obj,w,True)
                    total+=len(moves)
                    if (v,p,q,a)==(497,2,138,20):data['gap43']=obj
    data['gap35']=placement(530,2,31,{},[(1,5,[7,12,15,16,17,18]),(4,1,[2,3,14])])
    data['gap41']=placement(530,2,37,{},marks_for(4,20))
    data['gap42']=placement(530,2,37,{725:1},marks_for(4,20))
    ex={}
    for name,obj in sorted(data.items()):
        ex[name]=compare(obj)
        assert ex[name]['gap']==int(name[-2:])
        (out/(name+'.json')).write_text(json.dumps(obj,separators=(',',':'))+'\n')
        print('PASS',name,'K, L, d',*(ex[name][k] for k in ('K','L','d')))
    info=dict(intervals=bg,partitions=split,walks=rows,examples=ex,old_pair=old_pair(),moves=total)
    print('PASS',len(rows)*13,'complete inputs and',total,'moves')
    (out/'witness.json').write_text(json.dumps(info,sort_keys=True,separators=(',',':'))+'\n')
if __name__=='__main__':generate(Path(sys.argv[1]))
