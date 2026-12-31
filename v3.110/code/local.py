"""Exact local pruning, with simultaneous deletion rounds."""
import limit
from linear import P, LINEAR, marks, rays, extend
from heights import E, D, planes
from functools import lru_cache
import sympy as sp

@lru_cache(None)
def row(p):
    v = sp.Matrix([E[x] for x in p]).nullspace()
    assert len(v) == 1
    return v[0].T

@lru_cache(None)
def rank(ps):
    if not ps:
        return 0
    return sp.Matrix.vstack(*[row(x) for x in ps]).rank()
assert rank((P[0], P[1], P[3], P[4])) == 4
for plane in planes:
    assert ''.join((x for x in E if (row(plane) * sp.Matrix(E[x]))[0] == 0)) == plane

def data(labels, roots, V, ps):
    n = len(labels)
    A = P + tuple(ps)
    rows = []
    for g in V:
        assert len(g) == 4 + n * len(roots) + len(ps)
        assert all((t >= 0 for t in g[4:4 + n * len(roots)]))
        ee = dict(zip(A, [0] + [-x for x in g[:4] + g[4 + n * len(roots):]]))
        # Add the subadditive offset for test A. It cancels in differences.
        shift = min((ee[p] for p in P))
        ee = {x: v - shift for x, v in ee.items()}
        u = {c: dict(zip(labels, g[4 + n * t:4 + n * (t + 1)])) for t, c in enumerate(roots)}

        def value(c, p):
            return sum((u[c].get(x, 0) for x in p))
        D0 = {}
        for c in roots:
            D0[c] = {ee[p] + value(c, p) for p in P if c[0] not in p}
            assert len(D0[c]) == 1
            D0[c] = D0[c].pop()
        scores = {(c, p): D0[c] - value(c, p) for p in planes for c in roots if c[0] not in p}
        scores.update({('e', p): ee[p] for p in ps})
        h = {x: {c for c in roots if u[c][x] > 0} for x in labels}
        for p in ps:
            h[p] = {c for c in roots if c[0] not in p and scores[c, p] > ee[p]}
            assert all((scores[c, p] >= ee[p] for c in roots if c[0] not in p))
        rows.append((g, ee, scores, h))
    return rows

def prune(e, labels, roots, qt, V, ps, record):
    V = sorted(V)
    rows = data(labels, roots, V, ps)
    A = P + tuple(ps)
    limits = dict(zip(labels, qt)) | {p: 1 for p in ps}
    active = {k for k, (_, _, _, h) in enumerate(rows) if all((len(v) <= limits[x] for x, v in h.items()))}
    for k in sorted(set(range(len(rows))) - active):
        record(k, 0, 'quota')
    cycle = 0
    while True:
        cycle += 1
        rem = set()
        for k in sorted(active):
            g, ee, scores, h = rows[k]
            compatible = {j for j in active if all((len(h[x] | rows[j][3][x]) <= limits[x] for x in h))}
            assert k in compatible
            # Split contacts alone for A. The smaller compatible set is for B.
            simple = {j for j in active if all((len(h[x] | rows[j][3][x]) <= limits[x] for x in labels))}
            for key, value in scores.items():
                if value < 0 and (not any((rows[j][2][key] > 0 for j in simple))):
                    record(k, cycle, 'A', *key)
                    rem.add(k)
                    break
            if k in rem:
                continue
            hi = {x: set().union(*(rows[j][3][x] for j in compatible)) for x in h}
            no_less = {p: [q for q in A if q != p and all((rows[j][1][q] >= rows[j][1][p] for j in compatible))] for p in A}
            for c in roots:
                # Root orders at a single mark. Add the stationary part first.
                low = {x: int(c[0] == x) for x in E}
                high = low.copy()
                if c[0] == 'F':
                    high['F'] = 2
                for x in labels:
                    t = 2 if e and x == 'F' else 1
                    low[x] += t * int(c in h[x])
                    high[x] += (limits[x] - len(h[x] - {c})) * t * int(c in hi[x])
                for p in P:
                    low[p] = high[p] = 0
                for p in ps:
                    low[p] = int(c in h[p])
                    high[p] = int(c in hi[p] if c[0] not in p else not h[p])
                for p in A:
                    possible = tuple((q for q in no_less[p] if ee[q] > ee[p] or low[q] + sum((low[x] for x in set(q) - set(p))) > high[p] + sum((high[x] for x in set(p) - set(q)))))
                    if possible and rank(possible) == rank(possible + (p,)):
                        record(k, cycle, 'B', c, p, ','.join(possible))
                        rem.add(k)
                        break
                if k in rem:
                    break
        if not rem:
            break
        active -= rem
    return {rows[k][0] for k in active}
