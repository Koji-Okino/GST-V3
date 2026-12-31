"""GST v3.25. Build intervals and contextual rules from the v3.24 inputs."""
import hashlib,json,sys,resource,zipfile
from pathlib import Path
from collections import defaultdict
from functools import cache
from itertools import product, combinations
from math import prod
if not __debug__:raise RuntimeError('Run without -O')
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
ROOT=Path(__file__).resolve().parents[1]
def load(k):return json.loads((ROOT/'data'/k).read_bytes())
def sha(b):return hashlib.sha256(b).hexdigest()
source=load('input.json')
for n,h in source['members'].items():
    assert sha((ROOT/'data'/Path(n).name).read_bytes())==h
V={v['id']:frozenset(v['cells']) for v in load('vertices.json')}
src=load('sources.json')['II']
assert len(src)==65 and src[6]==584
down={u:{v for v in V if V[v]<V[u]} for u in V}
nxt={u:sorted(t.difference(*(down[v] for v in t))) for u,t in down.items()}
@cache
def paths(u,v):
    if u==v:return ((v,),)
    return tuple((u,)+p for x in nxt[u] if V[v]<=V[x] for p in paths(x,v))
options={d['row']:d['options'] for d in load('catalogue.json')['variables']}
bridges=load('bridges.json')
assert len(bridges)==771 and prod(len(v) for v in options.values())==4458050224128
def menu(u,v):
    return {r:options.get(r,[b['sides']]) for r,b in enumerate(bridges)
            if V[v]<=V[b['lower']] and V[b['upper']]<=V[u]}
def rules(u,v,z):
    book={}
    for r,l in menu(u,v).items():
        digit=z.get(r,0) if isinstance(z,dict) else (z if r==767 else 0)
        assert isinstance(digit,int) and 0<=digit<len(l)
        a,b=map(tuple,l[digit])
        assert a not in book and b not in book
        book[a]=b;book[b]=a
    return book
def changes(P,z):
    book=rules(P[0][0],P[0][-1],z)
    ix={p:i for i,p in enumerate(P)}
    edits={}
    for i,p in enumerate(P):
        for a in range(len(p)):
            for b in range(a+2,min(len(p),a+5)):
                t=book.get(p[a:b+1])
                if t is None:continue
                j=ix[p[:a]+t+p[b+1:]]
                assert (i,j) not in edits
                edits[i,j]=(a,b,a+len(t)-1)
    for (i,j),(a,b,c) in edits.items():assert edits[j,i]==(a,c,b)
    return edits
def bfs(G,x):
    d={x:0};q=[x]
    for u in q:
        for v in G[u]:
            if v not in d:d[v]=d[u]+1;q.append(v)
    return d
P=paths(584,443)
S={i for i,p in enumerate(P) if len(p)==7}
L=set(range(10))-S
assert list(map(list,P))==load('focal.json')['paths'] and S=={4,5,6}
assert {r for r,a in menu(584,443).items() if len(a)>1}=={767}
def cover(I):
    A=defaultdict(set)
    for i in I:
        for u,v in zip(P[i],P[i][1:]):A[u].add(v);A[v].add(u)
    return {x:bfs(A,x) for x in A}
D=cover(L|S);DL=cover(L);U=set(cover(S))
def lower(p,q,short):
    def d(x,y):
        if short:return min(D[x][s]+D[s][y] for s in U)
        return DL[x][y]
    return [[d(x,y) for y in P[q]] for x in P[p]]
def graded_heights():
    totals={0};example={}
    for i,u in enumerate(src):
        if i==6:continue
        heights=set()
        for a in {u}|down[u]:
            for b in {a}|down[a]:
                lengths={len(p)-1 for p in paths(a,b)}
                if len(lengths)==1:heights.add(next(iter(lengths)))
        totals={m+h for m in totals for h in heights}
        if max(heights):example[i]=max(heights)
    return totals,example
if __name__=='__main__':
    if len(sys.argv)>1:
        a=Path(sys.argv[1])
        assert sha(a.read_bytes())==source['sha256']
        with zipfile.ZipFile(a) as z:
            for n in source['members']:
                assert z.read(n)==(ROOT/'data'/Path(n).name).read_bytes()
        print('PASS exact parent archive and five selected inputs')
    print('PASS input hashes and all ten paths, variable row 767 only')
    hh,top=graded_heights();assert hh==set(range(max(hh)+1))
    print('Graded heights',min(hh),max(hh),'position maxima',top)
