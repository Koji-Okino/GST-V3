"""Four costs for three marks, an explicit family of full histories, and BFS."""
import sys
from base import *
from floors import floors
from detours import labels,push,start
from collections import deque

T=paths(571,530)
P,Q=2,31
cut=((0,4),(1,5),(3,2))
E=edits(T,default)
G=[[] for t in T]
for (x,y),e in E.items():
    G[x].append((y,e))
walks=[(2,5,8,31),(2,11,13,33,31),(2,5,6,4,0,4,6,9,32,31),
       (2,5,6,4,0,4,6,9,32,31,33,31)]
expected=[(3,4,4,3),(4,3,4,3),(9,4,3,3),(11,3,3,5)]

def moves(z):
    x,C=z
    for i,a in enumerate(C):
        for b in (a-1,a+1):
            if 0<=b<len(T[x]):
                yield (x,C[:i]+(b,)+C[i+1:]),i+1
    for y,(a,b,c) in G[x]:
        if all(j<=a or j>=b for j in C):
            yield (y,tuple(j if j<=a else j+c-b for j in C)),0

def tradeoffs():
    # Each arc increases just one of the four cost coordinates.
    root=P,tuple(i for i,j in cut)
    target=Q,tuple(j for i,j in cut)
    F=defaultdict(set)
    v=(0,0,0,0)
    F[root].add(v)
    queue=deque([(root,v)])
    def le(a,b):
        return a[0]<=b[0] and a[1]<=b[1] and a[2]<=b[2] and a[3]<=b[3]
    while queue:
        z,v=queue.popleft()
        if v not in F[z]:continue
        for t,i in moves(z):
            w=v[:i]+(v[i]+1,)+v[i+1:]
            if any(le(x,w) for x in F[t]):continue
            F[t]={x for x in F[t] if not le(w,x)}|{w}
            queue.append((t,w))
    assert sorted(F[target])==expected
    for z,A in F.items():
        for t,i in moves(z):
            for v in A:
                w=v[:i]+(v[i]+1,)+v[i+1:]
                assert any(le(x,w) for x in F[t])
    assert len(F)==sum(len(t)**3 for t in T)
    print('PASS three tracked cuts',len(F),'states, Pareto costs',expected)
    return len(F)

def projected():
    L=labels(T,E,P)
    R=floors(T)
    rows=[]
    for h in (3,4,5):
        costs=[R[h][T[P][i]][T[Q][j]] for i,j in cut]
        rows.append([h,len(L[Q,h][0][1])-1,*costs])
    assert rows==[[3,8,3,3,4],[4,4,3,3,3],[5,3,4,4,3]]
    assert T[P]==(571,557,555,533,532,530) and T[Q]==(571,570,556,554,532,530)
    assert Counter(len(t)-1 for t in T)=={3:2,4:10,5:29}
    for w,costs,h in zip(walks,expected,(5,4,4,4),strict=True):
        assert w[0]==P and w[-1]==Q and min(len(T[i])-1 for i in w)==h
        A=start(5)
        for x,y in zip(w,w[1:]):A=push(A,E[x,y])
        assert (len(w)-1,)+tuple(A[i][j] for i,j in cut)==costs
    return rows

def capacities():
    return {i:n for i,x in enumerate(src['III']) if i!=6
            if (n:=max(len(paths(u,v)[0])-1 for u,v in below(x) if kind(u,v)=='D'))}
cap=capacities()
def query(a,b,c,groups):
    obj={'ideal':'III','digits':{},'intervals':{'6':[571,530,P,Q]}}
    W=[]
    for m,S in zip((a,b,c),groups):
        w=[]
        for i in S:
            if not m:break
            n=min(m,cap[i])
            u,v=next(e for e in sorted(below(src['III'][i]))
                     if kind(*e)=='D' and len(paths(*e)[0])==n+1)
            assert str(i) not in obj['intervals']
            obj['intervals'][str(i)]=[u,v,0,0]
            w.extend([i]*n)
            m-=n
        assert not m
        W.append(w)
    A,B,C=W
    obj['first']=A+[6]+B+[6,6]+C+[6,6]
    obj['second']=[6,6]+C+[6,6]+A+[6]+B
    return obj

def triple_word(obj,side):
    labels={}
    for i,(u,v,p,q) in obj['intervals'].items():
        path=paths(u,v)[(p,q)[side]]
        labels[int(i)]=iter(zip(path,path[1:]))
    return tuple((i,)+next(labels[i]) for i in obj[('first','second')[side]])

def direct(obj):
    start=triple_word(obj,0)
    end=triple_word(obj,1)
    def adjacent(w):
        for i,(pos,x,y) in enumerate(w):
            if i and w[i-1][0]!=pos:
                yield w[:i-1]+(w[i],w[i-1])+w[i+1:]
            t=(x,y)
            for j in range(i+1,min(i+4,len(w))):
                if w[j][0]!=pos:break
                t=t+(w[j][2],)
                if t in default:
                    s=default[t]
                    yield w[:i]+tuple((pos,u,v) for u,v in zip(s,s[1:]))+w[j+1:]
    q=[start];d={start:0}
    for w in q:
        for y in adjacent(w):
            if y not in d:
                d[y]=d[w]+1
                q.append(y)
    return len(q),d[end]

def exact(a,b,c):
    # Order within each group is fixed and the groups use disjoint records.
    K=c*(a+b)
    L=K+3*(a+b+c)+min(3+a+b,4)
    d=K+3*(a+b+c)+min(3+a+b,4+b,9+a,11+2*c)
    return K,L,d

def run(d):
    counts=tradeoffs()
    floors_table=projected()
    assert cap=={2:4,3:4,7:7,12:4,14:2,15:9,16:2,17:7,18:2}
    assert sum(cap.values())==41
    tests={}
    for m in range(1,14):
        a=b=c=m
        obj=query(m,m,m,[[7,17],[15,2],[3,12,14,16,18]])
        assert exact(m,m,m)==(2*m*m,2*m*m+9*m+4,2*m*m+10*m+4)
        if m in (1,13):
            tests['equal'+str(m)]=(obj,exact(m,m,m))
    tests['gap19']=(query(14,19,6,[[7,17],[15,2,3,14],[12,16]]),exact(14,19,6))
    assert max(exact(a,b,c)[2]-exact(a,b,c)[1] for a in range(42)
               for b in range(42-a) for c in range(42-a-b))==19
    for name,(obj,info) in tests.items():
        (d/(name+'.json')).write_text(json.dumps(obj,separators=(',',':'))+'\n')
        words=[[x for x in triple_word(obj,s) if x[0]!=6] for s in (0,1)]
        assert sum(words[1].index(x)>words[1].index(y) for x,y in combinations(words[0],2))==info[0]
        print('PASS',name,'K, L, d',info)
    z=direct(tests['equal1'][0])
    print('PASS complete triple-word BFS',z)
    assert z==(12084,16)
    data=dict(paths=list(enumerate(T)),walks=walks,costs=expected,
              capacities=cap,states=counts,bfs=z,floors=floors_table,
              examples={k:v[1] for k,v in tests.items()})
    (d/'example.json').write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':run(Path(sys.argv[1]))
