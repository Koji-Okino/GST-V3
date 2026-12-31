"""Exact checks of both Dunkl multipliers, equations (7)-(11).

The divided-difference helpers are adapted from v3.184 rectangle184.py.
Each test uses the unexpanded total degree A*L bound in the alpha variables.
It checks one rational line, with the other roots represented by distinct
integer alpha values. These line tests do not establish the global bound.
"""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from fractions import Fraction as Q
from math import gcd, prod


def homogeneous(row, size, weight):
    """Degree weight in the product of size copies of a one-variable series."""
    if size == 1:
        return {(weight,): row[weight]} if row[weight] else {}
    return {
        (i,) + tail: row[i] * coeff
        for i in range(weight + 1)
        if row[i]
        for tail, coeff in homogeneous(row, size - 1, weight - i).items()
    }


def dunkl(poly, i, kappa):
    """Differentiate monomials and divide each transposition difference exactly."""
    out = {}

    def add(term, coeff):
        key = tuple(term)
        out[key] = out.get(key, 0) + coeff

    for exps, coeff in poly.items():
        n = exps[i]
        if n:
            term = list(exps)
            term[i] -= 1
            add(term, n * coeff)
        for j, m in enumerate(exps):
            if n == m:
                continue
            term = list(exps)
            c = (-kappa if n > m else kappa) * coeff
            for u in range(min(n, m), max(n, m)):
                term[i], term[j] = u, n + m - 1 - u
                add(term, c)
    return {term: v for term, v in out.items() if v}


def block(poly, size, kappa):
    for i in range(size):
        poly = dunkl(poly, i, kappa)
    return poly


def row_at(points, power, n):
    """Coefficients of the product of (1+w x)^power over the given points."""
    row = [Q(1)] + [Q(0)] * n
    for x in points:
        base = [Q(1)]
        for j in range(n):
            base.append(base[-1] * (power - j) * x / (j + 1))
        row = [sum(base[i] * row[j-i] for i in range(j+1)) for j in range(n+1)]
    return row



def pairing(points, A, L, kappa):
    # Only the homogeneous part of total w-degree A*L contributes.
    row = row_at(points, kappa, A * L)
    poly = homogeneous(row, L, A * L)
    for _ in range(A):
        poly = block(poly, L, kappa)
    assert not poly or set(poly) == {(0,) * L}
    return poly.get((0,) * L, Q(0))


def check(d, a, b, A, B):
    e, m = d * a, d * b
    q = d * (a * b - A * a - B * b)
    assert gcd(a, b) == 1 and d > 1 and q > 0 and 1 <= A < b and 1 <= B < a
    L = a - B
    kappa = Q(b, a)
    n = A * L
    assert m * L - e * A == q
    expected = prod(m - h - i * kappa for h in range(A) for i in range(L))
    assert expected > 0 and pairing([1] * e, A, L, kappa) == expected

    # Vary alpha_1 through -1/2, 0, 1/2, ..., (n-1)/2.
    # The other e-1 entries are the integers 2,3,...,e. As a polynomial
    # in this variable the pairing has degree at most n before testing.
    fixed = list(range(2, e + 1))
    values = [pairing([Q(i - 1, 2)] + fixed, A, L, kappa) for i in range(n + 1)]
    for _ in range(A):
        values = [y - x for x, y in zip(values, values[1:])]
    assert values and all(values)
    # Differences of order A must be constant. With L=1 this follows
    # already from the total degree bound.
    assert len(set(values)) == 1
    degree = e * A - n
    assert degree == A * B + (d - 1) * a * A
    print(e, m, q, A, B, L, n, degree, expected)
    return degree, n + 1, n - A


if __name__ == "__main__":
    # d,a,b,A,B. Includes both Q=1 and Q=ab-a-b and both choices
    # of the strictly smaller degree among the two multipliers.
    cases = [
        (2, 2, 3, 1, 1), (3, 2, 5, 1, 1), (2, 2, 5, 2, 1),
        (2, 3, 4, 1, 2), (3, 3, 4, 2, 1), (2, 3, 5, 1, 1),
        (2, 3, 5, 3, 1), (3, 3, 7, 4, 1), (2, 4, 5, 2, 2),
        (3, 4, 5, 3, 1), (2, 4, 7, 3, 2), (2, 5, 6, 3, 2),
    ]
    points = tests = 0
    wins = [0, 0]
    print("e m q A B L AL multiplier-degree leading-value")
    for d, a, b, A, B in cases:
        left, p, r = check(d, a, b, A, B)
        right, s, t = check(d, b, a, B, A)
        assert left != right
        assert min(left, right) == A * B + (d - 1) * min(a * A, b * B)
        wins[int(right < left)] += 1
        points += p + s
        tests += r + t
    assert min(wins) > 0
    print("Both orientations:", 2 * len(cases), "leading values.")
    print("Rational line evaluations:", points, "vanishing differences:", tests)
    print("Smaller degree, first and second orientation:", *wins)

    # Regression for (11). Each computation uses the divided differences
    # themselves, then compares the product and sign in that orientation.
    for e, m, A, B, value in ((5, 6, 4, 1, Q(-11709154050048, 48828125)),
                              (6, 5, 1, 4, Q(125, 6))):
        L = e - B
        assert m*L - e*A == 4
        factors = [m - h - i*Q(m,e) for h in range(A) for i in range(L)]
        assert Q(0) not in factors
        if e == 5:
            assert [v for v in factors if v < 0] == [Q(-3,5)]
        assert value == prod(factors) == pairing([1]*e, A, L, Q(m,e))
        print("Coprime leading coefficient at q=4:", e, m, value)


def signs_table(a, b):
    # For d=1 the integer numerator of m-h-i*kappa is a*(b-h)-i*b.
    # Store the parity of its negative entries on every [0,A) x [0,L).
    rows = [[0]*a for _ in range(b)]
    for A in range(1, b):
        parity = 0
        for L in range(1, a):
            numerator = a*(b-A+1)-(L-1)*b
            assert numerator != 0
            parity ^= int(numerator < 0)
            rows[A][L] = parity ^ rows[A-1][L]
    return rows


if __name__ == "__main__":
    counts = [0]*4
    for a in range(2, 60):
        for b in range(a+1, 61):
            if gcd(a,b) != 1:
                continue
            left, right = signs_table(a,b), signs_table(b,a)
            for A in range(1,b):
                for B in range(1, (a*b-a*A-1)//b + 1):
                    assert 0 < B < a and a*A+b*B < a*b
                    counts[left[A][a-B]+2*right[B][b-A]] += 1
    assert counts[1:] == [98860,103392,0]
    print("Coprime gaps with m <= 60:",sum(counts))
    print("Negative first only, second only, both:",*counts[1:])
    print("At least one negative:",sum(counts[1:]))
