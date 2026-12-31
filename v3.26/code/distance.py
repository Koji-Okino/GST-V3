"""Exact comparison for a pair of histories. See README.md for JSON syntax."""
from base import *
from collections import deque

def successors(T,E,state):
    # Move boundaries a,b,c refer to cuts of the complete retained word.
    indices,w=state
    loc=[[] for _ in T]
    for k,i in enumerate(w):
        loc[i].append(k)
        if k and w[k-1]!=i:
            yield (indices,w[:k-1]+(i,w[k-1])+w[k+1:]), (k-1,k+1,k+1)
    for i,p in enumerate(indices):
        for q,(a,b,c) in E[i][p]:
            left,right=loc[i][a],loc[i][b-1]+1
            if right-left!=b-a:
                continue
            y=indices[:i]+(q,)+indices[i+1:]
            yield (y,w[:left]+(i,)*(c-a)+w[right:]), (left,right,left+c-a)

def outgoing(T,rules):
    E=[[] for _ in T]
    for (i,j),edit in edits(T,rules).items():
        E[i].append((j,edit))
    return E

def parse(obj):
    name=obj['ideal']
    rules=book({int(k):v for k,v in obj.get('digits',{}).items()})
    factors={int(i):x for i,x in obj['intervals'].items()}
    assert len(factors)==len(obj['intervals'])
    pol={}
    retained=[]
    for i,(u,v,p,q) in sorted(factors.items()):
        assert 0<=i<65 and (u,v) in below(src[name][i])
        t=paths(u,v)
        assert all(type(j)==int and 0<=j<len(t) for j in (p,q))
        labels=code(u,v)
        if labels is None:
            retained.append(i)
        else:
            pol[i]=[events(labels,t[p]),events(labels,t[q])]
    assert set(retained)<={6,7}
    T=[paths(*factors[i][:2]) for i in retained]
    E=[outgoing(t,rules) for t in T]
    def decode(side):
        w=[]
        indices=tuple(factors[i][2+side] for i in retained)
        cuts={}
        count=Counter()
        for i in obj[('first','second')[side]]:
            assert type(i)==int and i in factors
            if i in retained:
                w.append(retained.index(i))
            else:
                label=(i,pol[i][side][count[i]])
                cuts[label]=len(w)
            count[i]+=1
        for i,(u,v,p,q) in factors.items():
            assert count[i]+1==len(paths(u,v)[(p,q)[side]])
        return (indices,tuple(w)),cuts
    start,X=decode(0)
    end,Y=decode(1)
    K=inversions(list(X),list(Y))
    marks=Counter((X[x],Y[x]) for x in X)
    return T,E,start,end,K,marks,retained

def le(A,B):
    return all(x<=y for a,b in zip(A,B) for x,y in zip(a,b))

def search(T,E,start,end,marks):
    # Breadth first in number of retained moves. All earlier labels at a state
    # have no greater depth. Only rows for occupied initial cuts are needed.
    starts=sorted({i for i,j in marks})
    B=matrix(len(start[1]))
    A=tuple(B[i] for i in starts)
    weights=[(starts.index(i),j,v) for (i,j),v in marks.items()]
    Q=deque([(start,A,0)])
    labels=defaultdict(list)
    labels[start].append(A)
    best=None
    processed=0
    while Q:
        state,M,n=Q.popleft()
        if best is not None and n>=best[0]:
            break
        processed+=1
        if state==end:
            score=n+sum(M[i][j]*v for i,j,v in weights)
            if best is None or score<best[0]:
                best=(score,n)
        for y,e in successors(T,E,state):
            N=advance(M,e) if M else ()
            if any(le(Z,N) for Z in labels[y]):
                continue
            labels[y].append(N)
            Q.append((y,N,n+1))
    assert best is not None
    return best[0],best[1],processed

def solve(obj):
    T,E,start,end,K,marks,R=parse(obj)
    if not R:
        a=n=visited=0
    else:
        a,n,visited=search(T,E,start,end,marks)
    return dict(distance=K+a,retained=R,inversions=K,retained_moves=n,
                crossings=a-n,processed=visited)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        print(Path(arg).name,json.dumps(solve(json.loads(Path(arg).read_bytes())),sort_keys=True))
