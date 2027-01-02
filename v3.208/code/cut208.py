"""Independent checks of collision matching and the raw one-tail quotient.

Standard library only. No anticipated quotient basis is used in the ranks.
All row operations are over Q, implemented with primitive integer rows.
"""
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from math import comb, factorial, gcd, prod


def matching(r, bound):
    """Check both scaled row orders, using one common combinatorial map."""
    pairs = edges = 0
    def key(lam, a):
        alpha = tuple(h + (i < a) for i, h in enumerate(lam, 1))
        return -sum(x*x for x in alpha), alpha, -a

    for w in range(bound + 1):
        targets = {(mu, w - sum(mu)) for mu in
                   combinations_with_replacement(range(w+1), r-1) if sum(mu) <= w}
        sources = []
        for lam in combinations_with_replacement(range(w+1), r):
            a = w + 1 - sum(lam)
            if 1 <= a <= r:
                mu = lam[:a-1] + lam[a:]
                t = lam[a-1] + a-1
                targets.remove((mu, t))
                sources.append((lam, a))
        assert not targets
        for lam, a in sources:
            pairs += 1
            for h in set(lam) - {lam[a-1]}:
                mu = list(lam)
                mu.remove(h)
                t = a-1+h
                choices = [(b, t-b+1) for b in range(1, r+1)
                           if (b == 1 or mu[b-2] <= t-b+1)
                           and (b == r or mu[b-1] >= t-b+1) and t >= b-1]
                (b, u), = choices
                other = tuple(mu[:b-1] + [u] + mu[b-1:])
                assert key(lam, a) < key(other, b)
                edges += 1
    return pairs, edges


@cache
def partitions(k, top):
    """Nonincreasing parts, excluding zeros."""
    if not k:
        return ((),)
    return tuple((i,) + t for i in range(1, min(k, top) + 1)
                 for t in partitions(k-i, i))


def multiply(f, g):
    out = {}
    for a, u in f.items():
        for b, v in g.items():
            key = tuple(x+y for x, y in zip(a, b))
            out[key] = out.get(key, 0) + u*v
    return {t:z for t,z in out.items() if z}


def insert(pivots, row):
    row = row.copy()
    while row:
        key = max(row)
        if key not in pivots:
            d = gcd(*row.values())
            pivots[key] = {t:u//d for t,u in row.items()}
            return
        pivot = pivots[key]
        a, b = pivot[key], row[key]
        d = gcd(a, b)
        a, b = a//d, b//d
        row = {t:a*u for t,u in row.items()}
        for t, u in pivot.items():
            row[t] = row.get(t, 0) - b*u
        row = {t:u for t,u in row.items() if u}
        d = gcd(*row.values())
        if d > 1:
            row = {t:u//d for t,u in row.items()}


def raw(H, M, r, top):
    """Rank all products and all products containing at least one tail factor."""
    assert M > r and gcd(M, H) == 1
    unit = {(0,)*(r+1):1}
    # F[j] = M^j j! [z^j](1+e_1 z+...+e_r z^r)^(H/M).
    F, R = [unit], [unit]
    for j in range(1, top+1):
        f = {}
        for lam in partitions(j, r):
            exp = tuple(lam.count(i) for i in range(1,r+1)) + (0,)
            length = len(lam)
            mult = factorial(j)//prod(factorial(l) for l in exp)
            f[exp] = mult*M**(j-length)*prod(H-M*i for i in range(length))
        F.append(f)
        R.append(f | {t[:-1]+(1,):-j*M*z for t,z in F[j-1].items()})

    @cache
    def product(lam):
        if not lam:
            return unit
        return multiply(R[lam[0]], product(lam[1:]))

    def rect(h, k):
        return sum(len(lam) <= h for lam in partitions(k,r))

    # Independent presentation of the evaluation target by all F[j], j >= H.
    target = {}
    for k in range((H-1)*r+1):
        for j in range(H, k+1):
            for lam in partitions(k-j, r):
                mon = tuple(lam.count(i) for i in range(1,r+1)) + (0,)
                insert(target, multiply(F[j], {mon:1}))
    assert sum(len(partitions(k,r)) for k in range((H-1)*r+1)) - len(target) == comb(H-1+r,r)
    values = []
    for k in range(top+1):
        rows = {}
        for lam in partitions(k,k):
            if lam and lam[0] > H:
                insert(rows, product(lam))
        killed = len(rows)
        evaluation = target.copy()
        for lam in partitions(k,H):
            f = product(lam)
            insert(rows, f)
            if k > r*H:
                # v = 1 on a single weight, so distinct surviving terms stay distinct.
                ev = {t[:-1]+(0,):u for t,u in f.items() if k-t[-1] <= (H-1)*r}
                insert(evaluation, ev)
        dim = len(rows) - killed
        expected = rect(H,k) + sum(rect(H-1, d) for d in range(k-r))
        assert dim == expected, (H, M, r, k, dim, expected)
        if k > r*H:
            assert dim == len(evaluation)-len(target) == comb(H-1+r,r)
        values.append(dim)
    return values


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    for r in range(1, 7):
        print("matching r, pairs, off-diagonal edges", r, *matching(r, 14))
    # Includes small parameters outside the mixed-gap range, with M>r.
    for H,M,r,top in [(4,3,1,9),(4,3,2,12),(5,4,2,13),
                      (4,13,2,12),(4,5,3,14),(4,17,3,14)]:
        print("raw H, M, r, dimensions", H, M, r, raw(H,M,r,top))
    print("PASS")


if __name__ == "__main__":
    main()
