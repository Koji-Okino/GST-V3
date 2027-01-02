"""Finite checks of the height-seven interpolation for M = 2n.

Ranks are computed modulo a prime. The scalar identities, including the
last budget and an example requiring the extra test, are checked over Q.
These tests do not establish the height induction or its general bounds.
"""
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, factorial, gcd, isqrt, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import nmod_mat

PRIME = 1_000_003
HEIGHTS = (7, 9, 11, 13, 17)


def ordinary(n, u, seven=0):
    """Tuples count 7->25, 6->24, 33->222, 5->23, fixed 3, fixed 2."""
    for y in range(n+1):
        for x in range(2*(n-y)+2):
            for z in range(n+1-y-x//2):
                gap = u-y-x-2*z
                if gap >= 2 and gap % 2 == 0:
                    yield seven, z, x//2, y, x % 2, gap//2-x % 2


def top(n, t):
    if t == 2*n:
        yield from ordinary(n-1, 2*n-2, seven=1)
        yield 1, n-1, 0, 0, 0, 0
        return
    h = max(t-n, 0)
    m = t-2*h
    for ell in range(m//2+1):
        L = h+ell
        q = (m+1)//2-ell
        odd = (m+1) % 2
        yield 0, L, q, odd, 0, 0
        if q > 0 and odd and L+q+2 <= n:
            yield 0, L, q-1, 3, 0, 0


def columns(n, t):
    # Symbol exponents at 2, 3, 4, 5, 7. Index 6 is the omitted pivot.
    # At t=2n the tests see multiplicities zero and one of index 7.
    for seven in range(1+int(t == 2*n)):
        for a in range(n+1-seven):
            for b in range(n+1-seven-a):
                for d in range(n+1-seven-a-b):
                    if a+2*b+3*d+4*seven <= t:
                        yield n-a-b-d-seven, a, b, d, seven


@cache
def table(x, n):
    values = [1]
    for i in range(n):
        values.append(values[-1]*(x-i) % PRIME)
    return values


def profile(n, H, t):
    """Use the continued sums, before any interpolation or factor removal."""
    c = 2*n*pow(H, -1, PRIME) % PRIME
    assert all(i*c % PRIME > 2*n for i in range(1, 7))
    cols = list(columns(n, t))
    zero = sum(v[-1] == 0 for v in cols)
    values = {}
    rows = []
    for seven, Z, D, U, f, g in [*ordinary(n, t+1), *top(n, t)]:
        assert 3*f+2*g+3*seven+2*Z+2*D+U == t+1
        B = seven+Z+D+U
        assert B <= n and f >= 0 and g >= 0
        j = c-D-f-g
        row = [0]*len(cols)
        # Group labelled split patterns by counts. Omit the nonzero
        # common denominator (n)_B of all weights in this row.
        for r, z, d, l in product(*(range(a+1) for a in (seven, Z, D, U))):
            b = r+z+d+l
            count = comb(seven, r)*comb(Z, z)*comb(D, d)*comb(U, l)
            weight = count*table(j, n)[b]*table(n-j, n)[B-b] % PRIME
            assert weight != 0
            point = ((r+z+3*d+l+g+2*(j-b)) % PRIME, 2*(D-d)+l+f,
                     (n-B-j+b+z) % PRIME, r+U-l, seven-r)
            assert (sum(point)+Z-z-n-c) % PRIME == 0
            a2, a3, a4, a5, a7 = point
            assert (2*a2+3*a3+4*a4+5*a5+6*(Z-z)+7*a7-4*n-t-1) % PRIME == 0
            if point not in values:
                A, B3, C, E, G = (table(x, n) for x in point)
                values[point] = [A[i]*B3[o]*C[p]*E[q]*G[s] % PRIME
                                 for i, o, p, q, s in cols]
            row = [(x+weight*w) % PRIME for x, w in zip(row, values[point])]
        rows.append(row)
    rank = nmod_mat(rows, PRIME).rank()
    assert rank == len(cols), (n, H, t, zero, len(cols), rank)
    return len(rows), zero, len(cols)-zero, rank


def fall(x, j):
    return prod((x-i for i in range(j)), start=Fraction(1))


def last_scalar(n, H):
    """Recover coefficients from integer values at W=A by forward differences.

    R(A,Z)=(Z+C)_n and P(A,0,Z)=(Z+C+2)_n-(Z+C)_n. Evaluate
    their reconstructed sums at W=-1, Z=n-1 without using Vandermonde.
    """
    c = Fraction(2*n, H)
    A, C = 2*c-1, 5*c-n-1

    def evaluate(degree, values):
        result = Fraction(0)
        for i in range(degree+1):
            j = degree-i
            coeff = values[0]/(factorial(i)*fall(A, j))
            result += coeff*fall(-1, j)*fall(n-1, i)
            values = [b-a for a, b in zip(values, values[1:])]
        return result

    base = [fall(z+C, n) for z in range(n+1)]
    diff = [fall(z+C+2, n)-base[z] for z in range(n)]
    direct = (evaluate(n, base)+evaluate(n-1, diff))/factorial(n)
    closed = (fall(n-3*c, n-1)/fall(2*c-1, n-1)
              * (-c)*(1-3*c)/((2*c-n)*(n-3*c)))
    assert direct == closed != 0, (n, H, direct, closed)


def odd_scalar(n, H, t, ell):
    """Evaluate both top patterns, including all choices of the split fives."""
    c = Fraction(2*n, H)
    h = max(t-n, 0)
    m = t-2*h
    L, q, d = h+ell, m//2-ell, max(n-t, 0)
    assert t < 2*n and m % 2 == 0

    def evaluate(pairs, fives):
        j = c-pairs
        B = L+pairs+fives
        assert B <= n
        terms = []
        for i in range(fives+1):
            x = 2*pairs+i
            d2 = 2*c-x
            weight = comb(fives, i)*fall(j, i)*fall(n-j, B-i)
            terms.append(weight*fall(d2, d)*fall(d2-d, ell)*fall(x, 2*q))
        assert terms[-2] != 0
        return sum(terms)/terms[-2]

    first = evaluate(q, 1)
    assert first == (Fraction(n-L, 2)+q*(2*c-n+L))/(n-c-L)
    if q and L+q+2 <= n:
        second = evaluate(q-1, 3)
        assert first != second
        return first, second
    assert first
    return first, None


def main():
    assert all(PRIME % d for d in range(2, isqrt(PRIME)+1))
    print("Height 7, M=2n, H in", *HEIGHTS, "coprime to M, prime", PRIME)
    print("n pairs profiles tests no_seven one_seven rank_sum")
    totals = [0]*6
    first = second = 0
    for n in range(3, 11):
        counts = [0]*6
        for H in HEIGHTS:
            if gcd(2*n, H) != 1:
                continue
            counts[0] += 1
            last_scalar(n, H)
            for t in range(2*n+1):
                counts[1] += 1
                for i, value in enumerate(profile(n, H, t), 2):
                    counts[i] += value
                if t < 2*n and t % 2 == 0:
                    for ell in range(min(t, 2*n-t)//2+1):
                        _, extra = odd_scalar(n, H, t, ell)
                        first += 1
                        second += int(extra is not None)
        totals = [x+y for x, y in zip(totals, counts)]
        print(n, *counts)
    print("Totals", *totals)
    assert totals[1:] == [506, 31845, 24515, 2140, 26655]
    print("Rational last scalars", totals[0], "first tests", first, "extra tests", second)
    # This separate case is outside the finite rank profiles above.
    a, b = odd_scalar(65, 7, 64, 25)
    assert a == 0 and b != 0
    print("Additional rational case n H t ell first extra", 65, 7, 64, 25, a, b)


if __name__ == "__main__":
    main()
