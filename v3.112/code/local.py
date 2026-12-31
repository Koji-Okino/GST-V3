"""Compatibility on the eleven rows. Masks of contact coordinates and
masks of vertices live in different spaces. A vertex is a primitive ray.
"""
import limit
from contacts import product, Counter, planes, res, dotrow, dot
from functools import lru_cache
from itertools import combinations
blocks = dict(zip('ABFGHIJKLMNO', '1 2 12 13 14 15 23 24 25 34 35 45'.split()))
E = {x: tuple((int((i in b) != ('5' in b)) for i in '1234')) for x, b in blocks.items()}

def rank(a):
    b = {}
    for t in a:
        for i in range(4):
            if not t[i]:
                continue
            if i not in b:
                b[i] = t
                break
            t = [k * b[i][i] - l * t[i] for k, l in zip(t, b[i])]
    return len(b)

def plane_rows():
    out = {}
    for t in product(range(-2, 3), repeat=4):
        if not any(t):
            continue
        w = ''.join((y for y in E if sum((x * k for x, k in zip(t, E[y]))) == 0))
        if w not in out and rank((E[y] for y in w)) == 3:
            out[w] = t
    assert len(out) == 45
    return out
pr = plane_rows()

@lru_cache(None)
def span(mask):
    a = [pr[p] for i, p in enumerate(planes) if mask >> i & 1]
    k = rank(a)
    return sum((1 << j for j, p in enumerate(planes) if rank(a + [pr[p]]) == k))

def inds(b):
    while b:
        i = (b & -b).bit_length() - 1
        yield i
        b &= b - 1
from fractions import Fraction
from math import lcm

def der_rows(s, c):
    """Return (term, twice-pole bound, required mask) and kernel coordinates."""
    X = c[0]
    ids = {k: j for j, k in enumerate(s['key'])}
    terms = []
    for y in s['labels']:
        if (c, y) in ids:
            t = 1 if y == 'F' and s['eps'] else 2
            req = s['caps'][y] ^ 1 << ids[c, y] if s['cap'][y] == 2 else 0
            terms.append((y, t * s['u'](c, y), req))
    for j, (p, r) in enumerate(zip(planes, res)):
        if X in p:
            top = s['top'][j] - s['D'][c] - sum((s['u'](c, y) for y in p + r), s['z'])
            req = -1 if X == 'F' else s['caps'][r] if r != '-' and (c, r) not in ids else 0
            terms.append((p, 2 * top, req))
    rows = []
    for p, r in zip(planes, res):
        row = pr[p]
        a = sum((x * y for x, y in zip(row, E[X])))
        rows.append(list(row) + [-int(label == p) if a == 0 else -a * int(label in p + r) for label, g, m in terms])
    bases = {}
    for row in rows:
        v = tuple(map(Fraction, row))
        for k in range(len(v)):
            if not (t := v[k]):
                continue
            if k in bases:
                v = tuple((a - t * b for a, b in zip(v, bases[k])))
            else:
                bases[k] = tuple((a / t for a in v))
                break
    q = len(rows[0])
    free = [j for j in range(q) if j not in bases]
    cols = {}
    for i in reversed(range(q)):
        if i not in bases:
            cols[i] = [Fraction(int(j == i)) for j in free]
        else:
            cols[i] = [-sum((bases[i][j] * cols[j][k] for j in range(i + 1, q)), Fraction(0)) for k in range(len(free))]
    vec = []
    for i in range(4, q):
        m = lcm(*(x.denominator for x in cols[i]))
        vec.append(tuple((int(t * m) for t in cols[i])))
    return (terms, vec)

def eliminate(vec):
    out = {}
    for t in vec:
        for i in range(len(t)):
            if not t[i]:
                continue
            if i not in out:
                out[i] = t
                break
            u = out[i]
            t = [x * u[i] - y * t[i] for x, y in zip(t, u)]
    return len(out)

def checker(s, V):
    """Precompute sign tests. A comparison must hold throughout the available pool."""
    table = []
    for c in s['marks']:
        terms, vec = der_rows(s, c)
        vals = []
        for y, g, m in terms:
            r = dotrow(g)
            vals.append([dot(v, r) for v in V.values()])

        def pos(row):
            return sum((1 << j for j, w in enumerate(row) if w > 0))
        for j, (y, g, m) in enumerate(terms):
            if m == -1 or not pos(vals[j]):
                continue
            comp = []
            for k in range(len(vec)):
                if k == j:
                    continue
                d = [x - y for x, y in zip(vals[j], vals[k])]
                if pos(d):
                    comp.append((k, pos(d), pos((-x for x in d))))
            table.append((c, tuple(vec), j, m, pos(vals[j]), pos((-x for x in vals[j])), comp))
    bycol = [[] for v in V]
    for col in table:
        for i in inds(col[4]):
            bycol[i].append(col)

    @lru_cache(None)
    def holds(vec, j, K):
        a = [vec[k] for k in K]
        return eliminate(a) == eliminate(a + [vec[j]])

    def test(F, pool, mm):
        for i in inds(F):
            for c, vec, j, m, po, ne, comp in bycol[i]:
                if ne & pool or (m and (not m & mm)):
                    continue
                K = tuple((k for k, p, n in comp if F & p and (not pool & n)))
                if holds(vec, j, K):
                    return True
        return False
    return test

def check2(s, V, pair=True):
    """Delete edges to stability in lexicographic order. The first pass tests loops only."""
    ms = list(V)
    keys = s['key']
    labels = s['labels']
    cap = s['cap']
    marks = s['marks']
    n = len(ms)
    if not n:
        return ({}, Counter())
    st = [sum((1 << i for i, m in enumerate(ms) if m >> k & 1)) for k in range(len(keys))]
    ids = {k: i for i, k in enumerate(keys)}
    vals = list(V.values())
    mask = (1 << n) - 1

    def lin(form):
        r = dotrow(form)
        return [dot(v, r) for v in vals]

    def bit(f):
        return sum((1 << i for i, k in enumerate(f) if k))
    top = s['top']
    U = s['U']
    x = s['x']
    u = s['u']
    z = s['z']
    caps = [(y, b, cap[y]) for y, b in s['caps'].items()]
    adj = [bit((all((((m | a) & b).bit_count() <= k for y, b, k in caps)) for m in ms)) for a in ms]
    tlist = list(range(11))
    scores = [lin(v) for v in top]
    high = list(map(max, zip(*scores)))
    checks = set()
    for c in marks:
        for p in pr:
            if c[0] in p:
                continue
            r = s['D'][c] + sum((u(c, y) for y in p), z)
            v = [a - b for a, b in zip(high, lin(r))]
            checks.add((bit((a < 0 for a in v)), bit((a > 0 for a in v))))
    need = [{k for b, k in checks if b >> i & 1} for i in range(n)]
    less = [[bit((b > a for a, b in zip(v, w))) for w in scores] for v in scores]
    masks = s['caps']
    ff = [p + (r if r != '-' else '') for p, r in zip(planes, res)]
    dif = {(i, j): tuple((y for y in ff[i] if y not in ff[j])) for i in tlist for j in tlist}
    der = checker(s, V)

    def impossible(F, pool, mm):
        if any((not pool & k for i in inds(F) for k in need[i])):
            return 'A'
        if der(F, pool, mm):
            return 'D'
        pairs = []
        for i in tlist:
            allq = sum((1 << j for j in tlist if i != j and (not pool & less[i][j])))
            if not span(allq) >> i & 1:
                continue
            strict = sum((1 << j for j in inds(allq) if F & less[j][i]))
            if span(strict) >> i & 1:
                return 'S'
            pairs.append((i, strict, tuple(inds(allq ^ strict))))
        if not pairs:
            return False
        for c in marks:
            lo = dict.fromkeys(E, 0)
            lo[c[0]] = 1
            hi = lo.copy()
            if c[0] == 'F':
                hi['F'] = 2
            for y in labels:
                k = ids.get((c, y))
                w = mm & masks[y]
                t = 2 if y == 'F' and s['eps'] else 1
                l = int(k != None and w >> k & 1)
                lo[y] = lo.get(y, 0) + t * l
                hi[y] = hi.get(y, 0) + (t * (cap[y] - w.bit_count() + l) if k == None or st[k] & pool else 0)
            for i, jj, q in pairs:
                qr = jj + sum((1 << j for j in q if sum((lo[a] for a in dif[j, i])) > sum((hi[a] for a in dif[i, j]))))
                if span(qr) >> i & 1:
                    return 'B'
        return False
    count = Counter()
    while True:
        done = sum(count.values())
        for i in range(n):
            if not adj[i] >> i & 1:
                continue
            for j in inds(adj[i] & -(1 << i) if pair else 1 << i):
                pool = adj[i] & adj[j]
                why = 'lost' if not (adj[i] >> i & 1 and adj[j] >> j & 1) else impossible(1 << i | 1 << j, pool, ms[i] | ms[j])
                if why:
                    count[why] += 1
                    adj[i] &= ~(1 << j)
                    adj[j] &= ~(1 << i)
            if not adj[i] >> i & 1:
                for j in inds(adj[i]):
                    adj[j] &= ~(1 << i)
                adj[i] = 0
        if done == sum(count.values()):
            break
    out = {a: v for i, (a, v) in enumerate(V.items()) if adj[i] >> i & 1}
    if pair:
        old = list(inds(sum((1 << i for i in range(n) if adj[i] >> i & 1))))
        s['adj'] = [sum((1 << j for j, k in enumerate(old) if adj[i] >> k & 1)) for i in old]
    return (out, count)
