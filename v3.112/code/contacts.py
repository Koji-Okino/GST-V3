"""Homogeneous contact coordinates, endpoint identities and simultaneous ray cuts.
All coordinates and tests in this module are exact Python integers.
"""
import limit
from itertools import combinations, product
from collections import Counter
from math import gcd
import sys
order = 'ABFHIJLNO'
planes = ('ABFGJO', 'ABFHKN', 'ABFILM', 'AHIJO', 'BHJLN', 'AJKNO', 'AJLMO', 'BGHNO', 'BHIMN', 'FHLO', 'FIJN')
res = '-----QZPSWV'

class R(tuple):

    def __add__(self, b):
        return R((x + y for x, y in zip(self, b))) if b != 0 else self
    __radd__ = __add__

    def __sub__(self, b):
        return R((x - y for x, y in zip(self, b)))

    def __rmul__(self, n):
        return R((n * x for x in self))

    def __neg__(self):
        return -1 * self

def system(word):
    """Build rows in the order of the paper. G,K,M stand for zero, one, infinity."""
    m = dict.fromkeys('ABFGHIJKLMNO', 0) | dict(zip(order, map(int, word)))
    d = {y: 1 + (y in order[2:]) for y in m}
    eps = int(m['F'] == 1)
    marks = [x + str(k) for x in m for k in range(1, 1 + min(d[x] - m[x] - eps * (x == 'F'), 1 if x == 'F' else 2))]
    ys = ''.join((x for x in m if m[x]))
    labels = ys + 'QZPSWV'
    cap = {x: m.get(x, 1) for x in labels}

    def track(c, y):
        if y in ys:
            return True
        if c[0] not in planes[res.index(y)]:
            return True
        if c[0] in 'GK' and y in 'ZSWV':
            return True
        return False
    key = [(c, y) for c in marks for y in labels if track(c, y)]
    n = len(key)
    z = R([0] * n)
    U = {k: R((int(i == j) for j in range(n))) for i, k in enumerate(key)}

    def u(c, y):
        return U.get((c, y), z)

    def val(c, y):
        return u('M1', y) - u(c, y)
    a, b, f, h, i, j, l, nn, o = (val('G1', y) for y in order)
    A, B, F, H, I, J, L, N, O = (val('K1', y) for y in order)
    la = nn - i + h - l
    x = {y: u('M1', y) for y in m}
    x.update(Q=u('M1', 'Q'), P=u('M1', 'P'), V=u('M1', 'V'), W=u('M1', 'W'), S=u('G1', 'S') + a + f - i, Z=u('G1', 'Z') + h + i - l)
    x['-'] = z
    eq = []

    def add(v):
        if any(v):
            eq.append(v)
    add(j + l - a - f)
    add(H + I - B - F)
    add(a + o - b - nn + i - l)
    add(B + N - A - O + L - I)
    add(la - O + L - J + I)
    add(x['Q'] - u('G1', 'Q') - h + nn - i)
    add(x['P'] - u('K1', 'P') - J + O - L)
    add(x['W'] - u('G1', 'W') - 2 * a - i + 2 * l)
    add(x['W'] - u('K1', 'W') - A - I - J + L + F)
    add(x['V'] - u('G1', 'V') - b - l - h + i + f)
    add(x['V'] - u('K1', 'V') - 2 * B - L + 2 * I)
    add(x['S'] - u('K1', 'S') - J - L + I)
    add(x['Z'] - u('K1', 'Z') - B - F + L)
    top = [sum((x[y] for y in p), z) + x[r] + (la if t == 2 else z) for t, (p, r) in enumerate(zip(planes, res))]
    D = {}
    for c in marks:
        vals = [top[t] - sum((u(c, y) for y in p), z) - u(c, r) for t, (p, r) in enumerate(zip(planes, res)) if c[0] not in p]
        D[c] = vals[0]
        for v in vals[1:]:
            add(v - vals[0])
    caps = {y: sum((1 << i for i, (c, w) in enumerate(key) if w == y)) for y in labels}
    return locals()

def dotrow(eq):
    return [(i, a) for i, a in enumerate(eq) if a]

def dot(v, row):
    return sum((v[i] * t for i, t in row))

def dirs(S):
    """Keep every admissible extreme ray. Choose the cheapest next equality greedily."""
    n = S['n']
    z = S['z']
    key = S['key']
    peak = n
    trace = []
    cap = [(m, S['cap'][y]) for y, m in S['caps'].items()]

    def good(m):
        mf = m
        return all(((mf & b).bit_count() <= q for b, q in cap))
    V = {1 << j: u for j, u in enumerate(S['U'].values()) if good(1 << j)}
    rows = [dotrow(e) for e in S['eq']]
    while rows:
        best = float('inf')
        for j, r in enumerate(rows):
            pos = []
            neg = []
            for m, v in V.items():
                a = dot(v, r)
                if a > 0:
                    pos.append((m, a))
                elif a < 0:
                    neg.append((m, -a))
            score = len(V) - len(pos) - len(neg) + len(pos) * len(neg)
            if score < best:
                best = score
                at = j
                P = pos
                N = neg
                if not len(V):
                    break
        trace.append((at, len(V)))
        rows.pop(at)
        off = {m for m, _ in P + N}
        A = {m: v for m, v in V.items() if m not in off}
        allmask = (1 << len(V)) - 1
        hits = [0] * n
        ids = {}
        for j, m in enumerate(V):
            y = m
            ids[m] = 1 << j
            while y:
                ii = (y & -y).bit_length() - 1
                hits[ii] |= ids[m]
                y &= y - 1
        for a, g in P:
            forbidden = 0
            for m, q in cap:
                if (a & m).bit_count() == q:
                    forbidden |= m & ~a
            for b, h in N:
                if b & forbidden:
                    continue
                m = a | b
                if m in A or not good(m):
                    continue
                pool = allmask ^ ids[a] ^ ids[b]
                y = (1 << n) - 1 ^ m
                while y and pool:
                    ii = (y & -y).bit_length() - 1
                    pool &= ~hits[ii]
                    y &= y - 1
                if pool:
                    continue
                v = tuple((h * s + g * t for s, t in zip(V[a], V[b])))
                k = gcd(*v)
                A[m] = v if k == 1 else tuple((t // k for t in v))
        V = A
        peak = max(peak, len(V))
    assert all((all((dot(v, dotrow(f)) == 0 for f in S['eq'])) and gcd(*v) == 1 and good(m) for m, v in V.items()))
    return (dict(sorted(V.items(), key=lambda item: item[1])), peak, trace)
