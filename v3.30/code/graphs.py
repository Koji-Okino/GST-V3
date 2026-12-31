"""Full local rule graphs, common walks and mark statistics for GST v3.30."""
from base import *
from floors import floors
from cuts import start, push

SPECIAL = frozenset((499, 491, 481, 445))
UNIVERSAL = [(v,p,q) for v,ps,q in [
    (443,(2,5,6,10,11,12,17,18,19,20),373),
    (479,(2,5,6,10,11,12),281),
    (489,(2,5,6),203),(497,(2,),139)] for p in ps]
PROBE = {626:1,725:1,756:2}


@cache
def graph(v):
    T=paths(571,v)
    ids={t:k for k,t in enumerate(T)}
    options=defaultdict(list)
    for k,row in enumerate(rows):
        if not (V[v]<=V[row['lower']] and V[row['upper']]<=V[571]):
            continue
        for d,op in enumerate(var.get(k,[row['sides']])):
            a,b=map(tuple,op)
            tag=(k,d) if k in var else (-1,-1)
            options[a].append((b,tag));options[b].append((a,tag))
    E={}
    for x,t in enumerate(T):
        for a in range(len(t)-2):
            for b in range(a+2,min(a+5,len(t))):
                for alt,tag in options.get(t[a:b+1],[]):
                    y=ids[t[:a]+alt+t[b+1:]]
                    assert (x,y) not in E
                    E[x,y]=(a,b,a+len(alt)-1,*tag)
    for (x,y),(a,b,c,*tag) in E.items():
        assert E[y,x]==(a,c,b,*tag)
    for ds in ({},PROBE):
        selected={key:e[:3] for key,e in E.items() if e[3]<0 or ds.get(e[3],0)==e[4]}
        assert selected==edits(T,book(ds))
    return E


def matrix(v,p,walk):
    E=graph(v);M=start(len(paths(571,v)[p])-1)
    assert walk[0]==p
    for x,y in zip(walk,walk[1:]):M=push(M,E[x,y][:3])
    return M


@cache
def case(v,p,q):
    assert (v,p,q) in UNIVERSAL
    T=paths(571,v);H=len(T[p])-1
    assert H==len(T[q])-1==max(map(len,T))-1
    J=[k for k,x in enumerate(T[p]) if x in SPECIAL]
    assert J and J==list(range(min(J),max(J)+1))
    assert T[p][:5]==(571,557,521,519,500)
    assert T[q][:6]==(571,570,567,564,550,530)
    G=[[] for _ in T]
    for (x,y),(_,_,_,row,_) in graph(v).items():
        if len(T[x])==len(T[y])==H+1:
            assert row<0
            G[x].append(y)
    W={p:[p]};queue=[p]
    for x in queue:
        for y in sorted(G[x]):
            if y not in W:W[y]=W[x]+[y];queue.append(y)
    walk=W[q];M=matrix(v,p,walk);R=floors(T)[H-1]
    support={(i,j) for i in range(H+1) for j in range(H+1)
             if (i<=2 and j>=3) or (i>=4 and j<=2)}
    actual={(i,j) for i in range(H+1) for j in range(H+1)
            if M[i][j]-R[T[p][i]][T[q][j]]==1}
    assert actual==support
    assert all(M[i][j]-R[T[p][i]][T[q][j]]<=1 for i in range(H+1) for j in range(H+1))
    return dict(v=v,p=p,q=q,H=H,J=J,t=len(walk)-1,walk=walk,
                matrix=M,support=sorted(support))


def statistics(c,marks):
    H=c['H'];J=c['J'];end=max(J)
    assert all(0<=i<=H and 0<=j<=H and type(n)==int and n>=0
               for (i,j),n in marks.items())
    s=sum(marks.values())
    a=sum(n for (i,j),n in marks.items() if i<=2 and j>=3)
    b=sum(n for (i,j),n in marks.items() if i in J and j==1)
    c0=sum(marks.get((i,4),0) for i in (1,2))
    e=sum(n for (i,j),n in marks.items() if i>end and j==0)
    f=sum(n for (i,j),n in marks.items() if i==0 and j>=5)
    outside=sum(n for mark,n in marks.items() if mark not in c['support'])
    return dict(events=s,a=a,b=b,c=c0,e=e,f=f,outside=outside,
                first_slack=2*b-a-e-2,second_slack=2*c0+a-f-42)


def qualifies(c,marks):
    d=statistics(c,marks)
    return d['events']==41 and d['outside']==0 and min(d['first_slack'],d['second_slack'])>=0


def export(path):
    assert [tuple(x) for x in load('data/v329_spectrum.json')['universal']]==UNIVERSAL
    with Path(path).open('w') as f:
        def put(*a):print(*a,file=f)
        put(len(UNIVERSAL))
        for v,p,q in UNIVERSAL:
            T=paths(571,v);E=graph(v);case(v,p,q)
            put(v,len(T),len(E),p,q)
            put(*(len(t)-1 for t in T))
            for (x,y),(a,b,c,r,d) in E.items():put(x,y,a,b,c,r,d)


if __name__=='__main__':
    import sys
    export(sys.argv[1])
