"""Weighted stable sets and graded loss for the non-Arf family."""
from collections import Counter
from functools import cache
from math import prod
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from base import character, data, generators, tree, upper, Poly, x as y


def graph_count(G, vertices=None):
    """Independence polynomial of an induced subgraph of the gap order."""
    gaps = frozenset(G)
    edges = {a: frozenset(b for b in gaps if b != a and abs(a-b) not in gaps)
             for a in gaps}

    @cache
    def rec(V):
        if not V:
            return Poly([1])
        v = max(V, key=lambda a: len(V & edges[a]))
        U = frozenset([v])
        while True:
            W = U.union(*(edges[a] & V for a in U))
            if U == W:
                break
            U = W
        if U != V:
            return rec(U) * rec(V - U)
        return rec(V - {v}) + y * rec(V - {v} - edges[v])

    result = rec(gaps if vertices is None else frozenset(vertices))
    rec.cache_clear()
    return result


def sequence(G, depth, i=1):
    yield G, i
    if depth:
        mult = next(j for j in range(1, max(G)+2) if j not in G)
        for n in sorted({mult, max(G)+1}):
            yield from sequence(tuple(range(1, n)) + tuple(n+v for v in G), depth-1, i+1)


def check(G, i, s, count):
    d, jumps, r, cols, arf = data(G)
    j = i + 1 + s
    assert not arf and r == jumps and len(r) == j
    assert 2*d[i+1] - d[i] == d[j]-1 in G
    assert all(a+b not in G for a in d for b in d)
    count['profiles'] += 1
    count['index', i] += 1
    U = prod(c+1 for c in cols)
    loss, rem = divmod(U, (i+1)**2 * (j+1))
    L = U-loss
    assert not rem
    v = graph_count(G)
    full = prod((1+c*y for c in cols), start=Poly([1]))
    divisor = (1+i*y)**2 * (1+j*y)
    assert v(1) == L and v * divisor == full * (divisor-y**3)
    count['stable coefficients'] += len(v)
    if L < 5000:
        low = tuple(a-2 for a in r[:i]) + r[i:]
        sub = low[:-1] + ((low[-1]-1,) if low[-1] > 1 else ())
        pred = character(r) - y**d[i] * (character(low) - character(sub))
        assert pred(1) == L and min(pred.coeffs()) >= 0
        values = upper(generators(G))
        assert Poly(values) == pred, (G, r, pred, values)
        count['series'] += 1
        count['coefficients'] += len(values)
        print('rows', r, 'i j U L top', i, j, U, L, len(values)-1, flush=True)


def main():
    count = Counter()
    for core in tree(9):
        if not core:
            continue
        _, _, rows, _, arf = data(core)
        if not arf:
            continue
        b, s = max(core), len(rows)
        available = [v for v in core if b-v in core]
        # Delete b and all gaps comparable with b, keeping the original order.
        assert (1+s*y)*graph_count(core, available) == graph_count(core)
        count['positive Arf cores'] += 1
        if s == 1:
            continue
        count['nonordinary cores'] += 1
        for q in range(1, b+3):
            if q in core:
                continue
            m = b+q
            G = tuple(range(1, m)) + tuple(m+v for v in range(1, b)) + tuple(m+b+v for v in core)
            for g, i in sequence(G, 2 if b <= 6 else 0):
                check(g, i, s, count)
            if m == 5:
                for i in range(2, 6):
                    G = tuple(range(1, m)) + tuple(m+v for v in G)
                    if i >= 4:
                        check(G, i, s, count)
    for key in ['positive Arf cores', 'nonordinary cores', 'profiles', 'stable coefficients',
                'series', 'coefficients']:
        print(key, count[key])
    print('profiles by i from 1 to 5', *(count['index', i] for i in range(1, 6)))


if __name__ == '__main__':
    main()
