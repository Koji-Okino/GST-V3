"""GST v3.20. Finite coordinate orders and saturated paths with specified ends."""
from pathlib import Path
from functools import cache
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, prod
import json, resource, sys

ROOT = Path(__file__).resolve().parents[1]
LIMIT = 27_500_000_000
resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))
if not __debug__:
    raise RuntimeError("Keep assertions enabled")
sys.path.insert(0, str(ROOT / 'parent/code'))
import history_model as old
sys.path.insert(0, str(ROOT / 'code'))


def read(name):
    return json.loads((ROOT/name).read_bytes())


def emit(name, obj, compact=False):
    opts = dict(separators=(',', ':')) if compact else dict(indent=2)
    body = (json.dumps(obj, sort_keys=True, **opts) + '\n').encode()
    if '--write' in sys.argv:
        (ROOT/name).write_bytes(body)
    assert (ROOT/name).read_bytes() == body, name
    print("PASS", name, flush=True)


# Increasing integer mask on the full set of 140 cell IDs.
MASKS = sorted({v for box in old.DISJOINT for row in box for v in row})
ID = {v: j for j, v in enumerate(MASKS)}
V = tuple(range(len(MASKS)))
LOW = [tuple(sorted(ID[u] for u in old.LOW[w])) for w in MASKS]
EDGE = [tuple(sorted(ID[u] for u in old.EDGE[w])) for w in MASKS]
CLOSED = [(w,) + LOW[w] for w in V]
PAIRS = tuple((w,u) for w in V for u in sorted(CLOSED[w]))
NAMES = ('I', 'II', 'III')


def ids(rows):
    return tuple(tuple(ID[v] for v in row) for row in rows)


IDEALS = {k: ids(v) for k, v in old.IDEALS.items()}
BOXES = tuple(map(ids, old.DISJOINT))
TOP = {k: tuple(ID[v] for v in row) for k, row in old.TOPS.items()}
assert len(V) == 593 and len(PAIRS) == 5729
assert all(len(set().union(*rows)) == sum(map(len, rows)) for rows in IDEALS.values())


def record(i):
    v = MASKS[i]
    return dict(id=i, cells=old.cells(v), labels=old.NODES[v]['labels'],
                reduced_ids=list(old.NODES[v]['endpoints']), covers=list(EDGE[i]))


def between(w, u):
    return tuple(v for v in LOW[w] if u in LOW[v])


def components(w, u):
    # Connected components of the undirected comparison graph on the open interval.
    rest = set(between(w, u))
    parts = []
    while rest:
        q = [min(rest)]
        rest.remove(q[0])
        for v in q:
            additions = [x for x in sorted(rest) if x in LOW[v] or v in LOW[x]]
            rest.difference_update(additions)
            q.extend(additions)
        parts.append(tuple(sorted(q)))
    return tuple(parts)


@cache
def poly(w, u):
    if w == u:
        return (1,)
    return (0, *old.polyadd(poly(v, u) for v in EDGE[w] if u in CLOSED[v]))


@cache
def paths(w, u):
    if w == u:
        return ((w,),)
    return tuple((w, *tail) for v in EDGE[w] if u in CLOSED[v] for tail in paths(v, u))


def stats(w, u):
    p = poly(w, u)
    m = next(i for i, n in enumerate(p) if n)
    return m, len(p)-1-m


STATS = {e: stats(*e) for e in PAIRS}
# Only nonempty disconnected interiors require a bridge.
PARTS = {e: c for e in PAIRS if len(c := components(*e)) > 1}
assert all(len(c) == 2 for c in PARTS.values())
KIND = {e: sum(map(len, c)) + 2 for e, c in PARTS.items()}
TYPES = {4: (2, 2), 6: (2, 3), 7: (3, 3), 8: (2, 3), 14: (3, 4)}


def bridge(w, u):
    groups = [tuple(p for p in paths(w,u) if p[1] in c) for c in PARTS[w,u]]
    assert sum(map(len, groups)) == len(paths(w,u))
    assert all(len({len(p) for p in g}) == 1 for g in groups)
    return dict(upper=w, lower=u, size=KIND[w,u], components=PARTS[w,u],
                chain_counts=list(map(len, groups)), sides=[min(g) for g in groups])


BOOK = tuple(bridge(*e) for e in sorted(PARTS))


@cache
def options(row, terminal):
    return tuple((w,u) for w in row for u in sorted(CLOSED[w]) if not terminal or not LOW[u])


def convolve(a,b):
    result = Counter()
    for (i,j), x in a.items():
        for (k,l), y in b.items():
            result[i+k,j+l] += x*y
    return result


@cache
def suffix(box, terminal):
    seq = [None] * (len(box) + 1)
    seq[-1] = Counter({(0,0): 1})
    for i in reversed(range(len(box))):
        factor = Counter(STATS[e] for e in options(box[i], terminal))
        seq[i] = convolve(factor, seq[i+1])
    return seq


def distribution(box, terminal):
    return suffix(box,terminal)[0]


def concrete(box):
    # Endpoints in every unchanged coordinate remain part of a concrete move.
    n = [len(r) for r in box]
    edges = [sum(len(EDGE[w]) for w in r) for r in box]
    total = prod(n)
    counts = Counter()
    for i, row in enumerate(box):
        for w,u in options(row, False):
            if (w,u) in KIND:
                counts[str(KIND[w,u])] += total // n[i]
    counts['swap'] = sum(total // (n[i]*n[j]) * edges[i] * edges[j]
                         for i,j in combinations(range(len(n)), 2))
    return counts
