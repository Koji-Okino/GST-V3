"""Recover the residual factor by solving coefficient equations in
independent variables. Apply the resulting expression to remaining
slots via set partitions. The sampled polynomial is computed from
ordinary power sums without enumerating forced node assignments.
"""
from collections import Counter
from functools import lru_cache
from itertools import permutations, product
from math import factorial, gcd, prod
from pathlib import Path
from runpy import run_path

if Path(__file__).with_name("limit.py").exists():
    run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq as Q, fmpq_mat as Mat


def partitions(n, upper):
    if n == 0:
        yield ()
    for x in range(min(n, upper), 0, -1):
        for rest in partitions(n-x, x):
            yield (x,) + rest


def reconstruct(j, d, r):
    """Express v^r prod(v-b)^2 by products of weighted power sums."""
    n = 2*j+r
    columns = list(partitions(n, n))
    rows = []
    for parts in columns:
        poly = {(0,)*(j+1): Q(1)}
        for t in parts:
            nxt = Counter()
            for a, coeff in poly.items():
                for h in range(j+1):
                    key = a[:h]+(a[h]+t,)+a[h+1:]
                    nxt[key] += coeff*(d if h == 0 else 1)
            poly = nxt
        rows.append(poly)
    goal = {(n-sum(a),)+a: (-2)**a.count(1)
            for a in product(range(3), repeat=j)}
    rows.append(goal)
    keys = sorted(set().union(*rows))
    matrix = Mat([[col.get(a, 0) for col in rows] for a in keys])
    reduced, rank = matrix.rref()
    sol = [Q(0)]*len(columns)
    for row in reduced.tolist()[:rank]:
        pivot = next(i for i, x in enumerate(row) if x)
        assert pivot < len(columns)
        sol[pivot] = row[-1]
    assert not any(matrix * Mat(len(rows), 1, sol+[-1]))
    return {z: c for z, c in zip(columns, sol) if c}


def ordered(exponents):
    return tuple(sorted(exponents, reverse=True))


@lru_cache(None)
def blocks(exponents):
    """Aggregate set partitions by the sums over their blocks."""
    if not exponents:
        return {(): 1}
    t, rest = exponents[0], exponents[1:]
    out = Counter()
    for b, c in blocks(rest).items():
        out[ordered((t,)+b)] += c
        for h, x in enumerate(b):
            out[ordered(b[:h]+(x+t,)+b[h+1:])] += c
    return out


def alternants(i, j):
    # Symmetry of the sampling functional fixes one permutation
    # per squared Vandermonde, giving a factor of (j+2)!.
    s = j+2
    one = Counter()
    for p in permutations(range(s)):
        sign = (-1)**sum(p[r] > p[t] for r in range(s) for t in range(r+1, s))
        one[ordered(tuple(r+p[r] for r in range(s)))] += sign*factorial(s)
    many = {(): 1}
    for _ in range(i):
        nxt = Counter()
        for a, ca in many.items():
            for b, cb in one.items():
                nxt[ordered(a+b)] += ca*cb
        many = nxt
    return many


def sample(e, m, i, j, shift):
    w = i*(j+1)*(j+2)+2*j
    q = e*m-(i+1)*e-(j+1)*m
    assert m > e and gcd(e, m) == 1 and q > m and m >= w+1
    tau = Q(m, e)
    eta = m-i-j*tau
    d = (eta-i)/(tau-i)
    assert d not in range(-j, j+1)
    u = [m*(s+1) for s in range(i)]
    v = [-e*(h+shift) for h in range(j)]
    x = Q(sum(u), m)+Q(sum(v), e)
    assert x != 0
    z = [t-x for t in u+v+[0]]
    weights = [1]*i+[tau]*j+[eta]
    power = [sum(c*t**a for t, c in zip(z, weights)) for a in range(w+5)]
    assert power[0] == m and power[1] == 0

    @lru_cache(None)
    def distinct(a):
        # Remove the first slot, subtracting the events in which its
        # copy coincides with one of the remaining, distinct copies.
        if not a:
            return Q(1)
        t, rest = a[0], a[1:]
        result = power[t]*distinct(rest)
        for h, s in enumerate(rest):
            result -= distinct(ordered(rest[:h]+(s+t,)+rest[h+1:]))
        return result

    base = alternants(i, j)

    @lru_cache(None)
    def extra(b):
        return sum(c*distinct(ordered(a+b)) for a, c in base.items())

    @lru_cache(None)
    def residual(parts):
        # Extra slots may share copies among themselves. Classify
        # equalities by their set partition before applying distinct().
        return sum(c*extra(b) for b, c in blocks(parts).items())/(tau-i)**len(parts)

    def fall(t):
        return prod(t-h for h in range(i))

    V = [0]+v
    vand = prod(a-b for a, b in product(V, repeat=2) if a > b)
    D0 = vand**(2*i)*prod((a-b)**2 for a, b in product(u, V))
    scale = factorial(i)*factorial(j+2)**i*fall(eta)*fall(tau)**j
    assert extra(()) == scale*D0 != 0
    D = D0*prod(b*b for b in v)
    for r in range(4):
        coeff = reconstruct(j, d, r)
        lhs = sum(c*residual(p) for p, c in coeff.items())
        assert lhs == scale*D*(-x)**r != 0
    count = distinct.cache_info().currsize
    distinct.cache_clear()
    extra.cache_clear()
    residual.cache_clear()
    return int(d < 0), count


def main():
    cases = [(7, 19, 1, 1), (11, 29, 1, 2), (13, 43, 1, 3),
             (7, 31, 2, 1), (37, 41, 2, 1), (37, 43, 2, 2),
             (11, 37, 2, 2), (8, 21, 3, 1), (5, 21, 3, 1)]
    vals = [sample(*c, 7+h) for h, c in enumerate(cases)]
    print('samples, negative d, conductor identities, largest cache',
          len(vals), sum(v[0] for v in vals), 4*len(vals), max(v[1] for v in vals))
    total = 0
    for e in range(4, 61):
        for m in range(e+1, 151):
            if gcd(e, m) != 1:
                continue
            for j in range(1, e-2):
                for i in range(1, 1+(m-1-2*j)//((j+1)*(j+2))):
                    if e*m-(i+1)*e-(j+1)*m <= m:
                        continue
                    num = (e-j)*m-2*i*e
                    den = m-i*e
                    assert den and (num % den or abs(num//den) > j)
                    total += 1
    print('parameter checks with e <= 60, m <= 150, weight < m', total)


if __name__ == '__main__':
    main()
