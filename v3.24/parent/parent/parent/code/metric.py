"""GST v3.21. Local paths and minimum catalogues, using v3.20 vertex IDs."""
from pathlib import Path
from collections import Counter, defaultdict, deque
from functools import cache
from itertools import product, combinations
from math import prod
import json, resource, sys

ROOT = Path(__file__).resolve().parents[1]
resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000,)*2)
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
sys.path.insert(0, str(ROOT/'parent/code'))
import choose as parent
V, EDGE, LOW, CLOSED, PAIRS = parent.V, parent.EDGE, parent.LOW, parent.CLOSED, parent.PAIRS
BOOK, STATS, paths = parent.BOOK, parent.STATS, parent.paths
TOP, BOXES, IDEALS = parent.TOP, parent.BOXES, parent.IDEALS
NAMES = parent.NAMES
BITS = (367,385,477,454,424,403)
CORE = (403,424,454,477)
GATES = (404,427,457,482)
SPECIAL = (383,302)
A = (383,381,341,339,337,335,330,302)
B = (383,381,375,374,369,361,330,302)
C = (383,382,368,367,366,360,356,302)


def read(name):
    return json.loads((ROOT/name).read_bytes())


def emit(name, item, compact=False):
    settings = dict(separators=(',', ':')) if compact else dict(indent=2)
    data = (json.dumps(item, sort_keys=True, **settings)+'\n').encode()
    if '--write' in sys.argv:
        (ROOT/name).write_bytes(data)
    assert (ROOT/name).read_bytes() == data, name
    print('PASS', name, flush=True)


def choices(r):
    w,u = r['upper'],r['lower']
    groups = [sorted(p for p in paths(w,u) if p[1] in part) for part in r['components']]
    return tuple(product(*groups))


MENU = tuple(choices(r) for r in BOOK)
VARIABLE = tuple(i for i,m in enumerate(MENU) if len(m)>1)
TOTAL = prod(map(len,MENU))
assert len(BOOK)==771 and len(VARIABLE)==23 and TOTAL==4458050224128
assert all(m[0]==tuple(r['sides']) for m,r in zip(MENU,BOOK))
assert set(BITS)=={i for i,r in enumerate(BOOK) if r['size']==7}


def encode(digits):
    if any(i not in VARIABLE for i in digits):
        raise ValueError('Unknown variable row')
    n=0
    for i in VARIABLE:
        x=digits.get(i,0)
        if type(x) is not int or not 0<=x<len(MENU[i]):
            raise ValueError('Bad choice')
        n=n*len(MENU[i])+x
    return n


def decode(n):
    if type(n) is not int or not 0<=n<TOTAL:
        raise ValueError('System index out of range')
    d={}
    for i in reversed(VARIABLE):
        n,d[i]=divmod(n,len(MENU[i]))
    assert n==0 and encode(d)<TOTAL
    return d


def system_for(bits):
    if len(bits)!=4 or set(bits)-set('01'):
        raise ValueError('Four binary digits required')
    return encode(dict(zip(CORE,map(int,bits))))


def code(d, rows=CORE):
    return ''.join(str(d.get(i,0)) for i in rows)


def height(e):
    return sum(STATS[e])


def in_interval(i,e):
    return BOOK[i]['upper'] in CLOSED[e[0]] and e[1] in CLOSED[BOOK[i]['lower']]


def switches(e):
    return tuple(i for i in VARIABLE if in_interval(i,e))


# The component of the first side is fixed. Either side of a chosen rule can be used.
FIRST = defaultdict(list)
for i,r in enumerate(BOOK):
    side = MENU[i][0][0]
    FIRST[side[0]].append((i,side))


@cache
def pieces(e):
    """Fixed edges and the alternative edge lists for each variable rule."""
    ps=paths(*e)
    idx={p:i for i,p in enumerate(ps)}
    base=[]
    alt={i:[[] for _ in MENU[i]] for i in switches(e)}
    for a,p in enumerate(ps):
        for j,v in enumerate(p[:-2]):
            for i,ref in FIRST[v]:
                if p[j:j+len(ref)]!=ref:
                    continue
                for k,(left,right) in enumerate(MENU[i]):
                    x=idx[p[:j]+left+p[j+len(ref):]]
                    y=idx[p[:j]+right+p[j+len(ref):]]
                    if i in alt:
                        alt[i][k].append((x,y))
                    else:
                        base.append((x,y))
    assert all(all(lists) for lists in alt.values())
    return base,alt


def graph(e,digits=None):
    """With digits=None retain just the forced rows."""
    g=[[] for p in paths(*e)]
    base,alt=pieces(e)
    def insert(edges):
        for x,y in edges:
            g[x].append(y)
            g[y].append(x)
    insert(base)
    if digits is not None:
        for i,variants in alt.items():
            insert(variants[digits.get(i,0)])
    return g


def distances(g,v):
    q=[v]
    d=[-1]*len(g)
    d[v]=0
    for a in q:
        t=d[a]+1
        for b in g[a]:
            if d[b]<0:
                q.append(b)
                d[b]=t
    return d


def components(g):
    left=set(range(len(g)))
    while left:
        x=min(left)
        comp=[i for i,d in enumerate(distances(g,x)) if d>=0]
        left.difference_update(comp)
        yield comp


def diameter(g):
    best=-1
    for a in range(len(g)):
        d=distances(g,a)
        assert -1 not in d
        m=max(d)
        if m>best:
            best=m
            witness=(a,d.index(m))
    return best,witness


def hasse(e):
    v=sorted(set(CLOSED[e[0]]) & {a for a in V if e[1] in CLOSED[a]})
    ids={x:i for i,x in enumerate(v)}
    g=[[] for _ in v]
    for i,x in enumerate(v):
        for y in EDGE[x]:
            if y in ids:
                g[i].append(ids[y])
                g[ids[y]].append(i)
    d={x:dict(zip(v,distances(g,i))) for i,x in enumerate(v)}
    return v,g,d


def cap_id(x):
    return parent.old.CAPS.index(parent.MASKS[x])


def cap_vertices():
    return [parent.ID[mask] for mask in parent.old.CAPS]


def cross(v):
    return sum(a*b for a,b in combinations(v,2))
