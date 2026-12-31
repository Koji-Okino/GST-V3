"""Complete local orders inherited from the v3.18 exact census."""
import json, sys, resource
from pathlib import Path
from math import comb, factorial, prod
from collections import Counter
from functools import cache

ROOT = Path(__file__).resolve().parents[1]
LIMIT = 27_500_000_000
resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))
if not __debug__: raise RuntimeError('Keep assertions enabled')
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
sys.path.insert(0, str(ROOT / 'parent/code'))
import common as base
sys.path.insert(0, str(ROOT / 'code'))

def load(name): return json.loads((ROOT / name).read_bytes())
def emit(name, obj):
    b = (json.dumps(obj, indent=2, sort_keys=True) + '\n').encode()
    if '--write' in sys.argv: (ROOT / name).write_bytes(b)
    assert (ROOT / name).read_bytes() == b, name
    print('PASS', name, flush=True)
def mask(v): return sum(1 << i for i in v)
def cells(v): return [i for i in range(140) if v >> i & 1]
def below(u, v): return u != v and u & v == u
def polyadd(items):
    out = []
    for a in items:
        out.extend([0] * max(0, len(a) - len(out)))
        for i, x in enumerate(a): out[i] += x
    return out
def shuffle(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): out[i+j] += comb(i+j, i) * x * y
    return out
def product(factors):
    out = [1]
    for a in factors: out = shuffle(out, a)
    return out

LOCAL = base.records()
NODES = {}
for options in LOCAL.values():
    for t in options:
        v = mask(t['failures'])
        if v not in NODES: NODES[v] = t
        else:
            assert NODES[v]['endpoints'] == t['endpoints']
            assert NODES[v]['weight'] == t['weight']
ORDER = sorted(NODES, key=lambda v: (v.bit_count(), v))
LOW = {v: tuple(u for u in ORDER if below(u, v)) for v in ORDER}
EDGE = {v: tuple(u for u in LOW[v] if not any(below(u,w) for w in LOW[v])) for v in ORDER}
P = {}; S = {}
for v in ORDER:
    assert bool(LOW[v]) == bool(NODES[v]['unreduced'])
    P[v] = [0] + polyadd(P[u] for u in LOW[v]) if LOW[v] else [1]
    S[v] = [0] + polyadd(S[u] for u in EDGE[v]) if EDGE[v] else [1]
CAPS = [mask(t['failures']) for t in base.CAPS]
IDEALS = {name: [tuple(sorted(mask(t['failures']) for t in LOCAL[side]))
                 for side in temp + base.FIXED]
          for name, temp in zip(('I','II','III'), base.TEMPLATES)}
IDEALS['intersection'] = [tuple(sorted(set(a)&set(b))) for a,b in zip(IDEALS['I'],IDEALS['II'])]
assert all(IDEALS['intersection'])
DISJOINT = [IDEALS['I'], [tuple(v for v in a if v not in b) if i==6 else a
                        for i,(a,b) in enumerate(zip(IDEALS['II'],IDEALS['I']))], IDEALS['III']]
assert all(all(row) for row in DISJOINT)
TOPS = {name: [max(row,key=int.bit_count) for row in IDEALS[name]] for name in ('I','II','III')}
for name, rows in IDEALS.items():
    for row in rows:
        assert all(set(LOW[v]) <= set(row) for v in row)
        assert len({j for v in row for j in NODES[v]['endpoints']}) >= 1

def rowpoly(row, saturated=False):
    table = S if saturated else P
    return product(polyadd(table[v] for v in roots) for roots in row)
def summary_poly(p):
    nz=[k for k,n in enumerate(p) if n]
    return dict(coefficients=p,total=sum(p),minimum=min(nz),maximum=max(nz),
                shortest_count=p[min(nz)],longest_count=p[max(nz)])
