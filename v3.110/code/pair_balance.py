"""Pairwise strengthening of v3.109 tests A and B, using exact integers.

An edge means that two columns could both have positive weight at one place.
Loops are allowed. The columns of an actual representation form a clique.
Test an edge on the common neighbors of its endpoints. Use the union of
the two forced supports instead of the support of a single forced column.
"""
import limit
from functools import cache
from local import P, planes, rank, data


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def prune_pairs(e, ys, cs, quota, V, ps, record):
    """Start with columns that already passed the single-column tests."""
    V = sorted(V)
    A = P + tuple(ps)
    records = data(ys, cs, V, ps)
    n = len(V)
    bit = {c: 1 << i for i,c in enumerate(cs)}
    labels = tuple(ys) + tuple(ps)
    lim = dict(zip(ys, quota)) | dict.fromkeys(ps, 1)
    h = [{x: sum(bit[c] for c in row[3][x]) for x in labels} for row in records]
    def mask(test):
        return sum(1 << i for i in range(n) if test(i))
    for i in range(n):
        assert all(h[i][x].bit_count() <= lim[x] for x in labels)
    adj = [mask(lambda j: all((h[i][x] | h[j][x]).bit_count() <= lim[x]
                            for x in labels)) for i in range(n)]
    pos = {k:mask(lambda i: records[i][2][k] > 0) for k in records[0][2]}
    need = [{pos[k] for k, value in row[2].items() if value < 0} for row in records]
    hit = {c:{x: mask(lambda i: h[i][x] & bit[c]) for x in labels} for c in cs}
    b = [row[1] for row in records]
    less = {(p,q):mask(lambda i:b[i][q] < b[i][p]) for p in A for q in A if p != q}
    diff = {(p,q):tuple(set(p) - set(q)) for p in A for q in A}
    @cache
    def spans(p, qs):
        return rank(qs) == rank(qs+(p,))
    def impossible(i, j):
        pool = adj[i] & adj[j]
        if any(not (pool & m) for m in need[i] | need[j]):
            return "A"
        possible = {}
        for p in A:
            qs = tuple(q for q in A if q != p and not (pool & less[p,q]))
            if not spans(p, qs):
                continue
            forced = tuple(q for q in qs if b[i][q] > b[i][p] or b[j][q] > b[j][p])
            if spans(p, forced):
                return "strict"
            possible[p] = forced, tuple(q for q in qs if q not in forced)
        if not possible:
            return False
        support = {x:h[i][x] | h[j][x] for x in labels}
        for c in cs:
            owner = c[0]
            lo = {x:int(x == owner) for x in 'ABFGHIJKLMNO'}
            hi = lo.copy()
            if owner == 'F':
                hi['F'] = 2
            for x in ys:
                t = 2 if e and x == 'F' else 1
                lo[x] += t * bool(support[x] & bit[c])
                if pool & hit[c][x]:
                    hi[x] += t * (lim[x] - (support[x] & ~bit[c]).bit_count())
            for p in P:
                lo[p] = hi[p] = 0
            for p in ps:
                lo[p] = int(bool(support[p] & bit[c]))
                hi[p] = int(not support[p]) if owner in p else int(bool(pool & hit[c][p]))
            for p,(forced,others) in possible.items():
                qs = forced + tuple(q for q in others
                    if lo[q] + sum(lo[x] for x in diff[q,p]) >
                       hi[p] + sum(hi[x] for x in diff[p,q]))
                if spans(p, qs):
                    return "order"
        return False
    while True:
        count = 0
        for i in range(n):
            for j in indices(adj[i] & ~((1 << i)-1)):
                cause = "lost" if not (adj[i] >> i & 1 and adj[j] >> j & 1) else impossible(i, j)
                if cause:
                    record(i,j,cause)
                    adj[i] &= ~(1<<j)
                    adj[j] &= ~(1<<i)
                    count += 1
        if not count:
            return [v for i,v in enumerate(V) if adj[i] >> i & 1]
