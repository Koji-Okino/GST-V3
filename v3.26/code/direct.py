"""Independent graph on step triples. No cut recurrence in the graph search."""
from base import *
from distance import parse,search,solve
from walks import graphs

def moves(w,rules):
    for i,(x,a,b) in enumerate(w):
        if i and w[i-1][0]!=x:
            yield w[:i-1]+(w[i],w[i-1])+w[i+1:]
        t=(a,b)
        for j in range(i+1,min(i+4,len(w))):
            if w[j][0]!=x:
                break
            t=t+(w[j][2],)
            if t in rules:
                z=rules[t]
                yield w[:i]+tuple((x,u,v) for u,v in zip(z,z[1:]))+w[j+1:]

def word(obj,side):
    a={}
    for i,(u,v,p,q) in obj['intervals'].items():
        t=paths(u,v)[(p,q)[side]]
        a[int(i)]=iter(zip(t,t[1:]))
    return tuple((i,)+next(a[i]) for i in obj[('first','second')[side]])

def direct(obj):
    ans=solve(obj)
    rules=book({int(k):v for k,v in obj.get('digits',{}).items()})
    first=word(obj,0)
    last=word(obj,1)
    q=[first]
    d={first:0}
    for w in q:
        for v in moves(w,rules):
            if v not in d:
                d[v]=1+d[w]
                q.append(v)
    assert d[last]==ans['distance']
    return len(q),d[last]

def graded(z):
    # Both diamond paths can change, as can the three-step path at position 7.
    factors={2:(441,438),3:(265,247),7:(348,299)}
    rules=book({367:z})
    T=paths(348,299)
    G,D=graphs(T,edits(T,rules))
    loc=[bfs(G,p) for p in range(3)]
    labels={i:code(*e) for i,e in factors.items() if i!=7}
    w=tuple((i,a,b) for i,e in factors.items() for a,b in
            zip(paths(*e)[0],paths(*e)[0][1:]))
    Q=[w]
    ix={w:0}
    adj=[]
    for w in Q:
        neighbors=[]
        for v in moves(w,rules):
            if v not in ix:
                ix[v]=len(Q)
                Q.append(v)
            neighbors.append(ix[v])
        adj.append(neighbors)
    assert len(Q)==2520
    for i,a in enumerate(adj):
        assert all(i in adj[j] for j in a)
    def decode(w):
        p=T.index((348,)+tuple(b for i,a,b in w if i==7))
        u=348
        seen={}
        for i,a,b in w:
            if i==7:
                u=b
            else:
                event=next(iter(labels[i][b]-labels[i][a]))
                seen[i,event]=u
        return p,tuple(seen),tuple(seen[i] for i in sorted(seen))
    states=list(map(decode,Q))
    perms=set(s[1] for s in states)
    inv={x:{y:inversions(x,y) for y in perms} for x in perms}
    maximum=0
    for a,(p,x,(i,j,k,l)) in enumerate(states):
        d=bfs(adj,a)
        assert len(d)==len(Q)
        f=inv[x]
        r=loc[p]
        I,J,K,L=D[i],D[j],D[k],D[l]
        for b,(q,y,(s,t,u,v)) in enumerate(states):
            assert d[b]==r[q]+f[y]+I[s]+J[t]+K[u]+L[v]
        maximum=max(maximum,max(d.values()))
    print('PASS two diamonds and E, row 367',z,'states',len(Q),'ordered pairs',len(Q)**2,'diameter',maximum)

def run():
    for z in range(2):
        graded(z)
    for path in sorted((ROOT/'examples').glob('*.json')):
        obj=json.loads(path.read_bytes())
        print('PASS explicit graph',path.name,*direct(obj))
    obj=load('examples/two_marks.json')
    assert obj['first']==[2,7,6,3,6,6,6] and obj['second']==[6,6,6,2,6,7,3]
    del obj['intervals']['7']
    for side in ('first','second'):
        obj[side].remove(7)
    states,dist=direct(obj)
    assert (states,dist)==(540,12)
    print('PASS first two marks without the third event',states,dist)
    for m in range(5):
        obj=load('examples/detour.json')
        obj['intervals'].pop('2')
        for i in [2,3,12,14][:m]:
            u=src['III'][i]
            obj['intervals'][str(i)]=[u,edge[u][0],0,0]
        obj['first']=[6]+[2,3,12,14][:m]+[6,6]
        obj['second']=[6]*3+[2,3,12,14][:m]+[6]
        n,d=direct(obj)
        assert d==min(4+3*m,6+2*m)
        print('PASS detour',m,n,d)
if __name__=='__main__':
    run()
