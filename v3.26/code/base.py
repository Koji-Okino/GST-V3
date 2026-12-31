"""Inclusive intervals below the three GST sources. All indices are zero-based."""
import hashlib, json, resource, sys
from collections import Counter, defaultdict
from itertools import product, combinations
from math import prod, comb
from functools import cache
from pathlib import Path

if not __debug__:
    raise RuntimeError("Keep Python assertions enabled")
LIMIT = 27_500_000_000
resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))
ROOT = Path(__file__).resolve().parents[1]
def load(path):
    return json.loads((ROOT/path).read_bytes())

def sha(data):
    return hashlib.sha256(data).hexdigest()

def record(name, obj):
    path = ROOT/'results'/name
    data = (json.dumps(obj, sort_keys=True, indent=2)+'\n').encode()
    if '--write' in sys.argv:
        path.write_bytes(data)
    assert path.read_bytes()==data, name

raw = load('data/vertices.json')
V = [frozenset(x['cells']) for x in raw]
assert len(set(V))==len(V)==593 and all(x['id']==i for i,x in enumerate(raw))
low = [{i for i,x in enumerate(V) if x<y} for y in V]
edge = [sorted(s.difference(*(low[j] for j in s))) for s in low]
assert all(set(edge[i])==set(row['covers']) for i,row in enumerate(raw))
pairs = [(u,v) for u in range(593) for v in sorted(low[u]|{u})]
assert len(pairs)==5729
src = load('data/sources.json')
caps = [V.index(frozenset(r['failures'])) for r in load('data/caps.json')]
src['I'] = list(src['II'])
src['I'][6],src['I'][11] = caps[7],caps[4]
assert (src['I'][6],src['I'][11])==(583,478)
def below(x):
    return {(u,v) for u in low[x]|{x} for v in low[u]|{u}}
assert all(len(t)==65 for t in src.values())
assert set.union(*(below(x) for t in src.values() for x in t))==set(pairs)
rows = load('data/bridges.json')
var = {r['row']:r['options'] for r in load('data/catalogue.json')['variables']}
assert len(rows)==771 and prod(map(len,var.values()))==4458050224128

@cache
def paths(u,v):
    if u==v:
        return ((v,),)
    return tuple((u,)+p for y in edge[u] if V[v]<=V[y] for p in paths(y,v))

def active(u,v):
    return [r for r in var if V[v]<=V[rows[r]['lower']] and V[rows[r]['upper']]<=V[u]]

def settings(u,v):
    keys=sorted(active(u,v))
    for a in product(*(range(len(var[r])) for r in keys)):
        yield dict(zip(keys,a))

def book(digits):
    assert all(r in var and type(d)==int and 0<=d<len(var[r]) for r,d in digits.items())
    rules={}
    for r,row in enumerate(rows):
        a,b=map(tuple,var[r][digits.get(r,0)] if r in var else row['sides'])
        assert a not in rules and b not in rules
        rules[a]=b
        rules[b]=a
    return rules

default = book({})
def edits(T,rules):
    ids={t:i for i,t in enumerate(T)}
    E={}
    for i,t in enumerate(T):
        for a in range(len(t)-2):
            for b in range(a+2,min(a+5,len(t))):
                alt=rules.get(t[a:b+1])
                if alt is None:
                    continue
                j=ids[t[:a]+alt+t[b+1:]]
                assert (i,j) not in E
                E[i,j]=(a,b,a+len(alt)-1)
    assert all(E[j,i]==(a,c,b) for (i,j),(a,b,c) in E.items())
    return E

def bfs(G,x):
    d={x:0}
    q=[x]
    for i in q:
        for j in G[i]:
            if j not in d:
                d[j]=d[i]+1
                q.append(j)
    return d

def code(u,v):
    """Test the ideal representation, with u as the empty ideal."""
    nodes=[x for x in low[u]|{u} if V[v]<=V[x]]
    atoms=[x for x in nodes if sum(V[y]>V[x] and x in edge[y] for y in nodes)==1]
    labels={x:frozenset(j for j in atoms if V[x]<=V[j]) for x in nodes}
    if len(atoms)>9 or len(set(labels.values()))!=len(nodes):
        return None
    ideals={frozenset()}
    for j in sorted(atoms,key=lambda t:-len(V[t])):
        need=labels[j]-{j}
        ideals|={a|{j} for a in ideals if need<=a}
    if ideals!=set(labels.values()):
        return None
    if not all((V[x]>=V[y])==(labels[x]<=labels[y]) for x in nodes for y in nodes):
        return None
    return labels

def events(labels,t):
    return tuple(next(iter(labels[y]-labels[x])) for x,y in zip(t,t[1:]))

def kind(u,v):
    if len(set(map(len,paths(u,v))))!=1:
        return 'N'
    return 'D' if code(u,v) is not None else 'E'

def matrix(n):
    return tuple(tuple(abs(i-j) for j in range(n+1)) for i in range(n+1))

def advance(M,edit):
    a,b,c=edit
    # Minimum over every old cut outside the open, replaced block.
    legal=[(k,k if k<=a else k+c-b) for k in range(len(M[0])) if k<=a or k>=b]
    return tuple(tuple(min(row[k]+abs(l-j) for k,l in legal)
                       for j in range(len(row)+c-b)) for row in M)

def inversions(a,b):
    assert len(set(a))==len(a)==len(b) and set(a)==set(b)
    rank={v:i for i,v in enumerate(b)}
    return sum(rank[x]>rank[y] for x,y in combinations(a,2))
