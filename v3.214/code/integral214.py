"""Exact check of the integrated triple and pair construction.

A dictionary key (m_0,...,m_4) before integration records the counts of
exponents 0,...,4. After integration the same key records counts of
1,...,5. The value of a symmetric polynomial is its coefficient per
distinct monomial, i.e. its coefficient in the monomial symmetric basis.
Block totals below instead sum coefficients over each orbit.
"""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, factorial, prod

from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")


def block_totals(size):
    """Expand all squared differences inside one labelled block."""
    terms = {(0,)*size: 1}
    for i, j in combinations(range(size), 2):
        new = defaultdict(int)
        for mon, coeff in terms.items():
            for k in range(3):
                powers = list(mon)
                powers[i] += k
                powers[j] += 2-k
                new[tuple(powers)] += coeff*(-1)**k*comb(2, k)
        terms = new
    totals = defaultdict(int)
    for mon, coeff in terms.items():
        totals[tuple(mon.count(k) for k in range(5))] += coeff
    return {key: val for key, val in totals.items() if val}


def tensor(left, right):
    """Blocks use disjoint variables, so exponent counts add."""
    out = defaultdict(int)
    for u, x in left.items():
        for v, y in right.items():
            out[tuple(a+b for a, b in zip(u, v))] += x*y
    return {key: val for key, val in out.items() if val}


def factorials(m):
    return prod(factorial(r) for r in m)


def degree(m):
    return sum(i*r for i, r in enumerate(m, 1))


def integrate_blocks(p, totals):
    n = 2*p+1
    # Every set partition has the same totals as one fixed arrangement.
    partitions, rem = divmod(factorial(n), 6*2**(p-1)*factorial(p-1))
    assert rem == 0
    F = {}
    for m, a in totals.items():
        assert sum(m) == n and sum(m[1:]) >= p+1 and degree(m) == 4*p+5
        orbit = factorial(n)//factorials(m)
        coeff, rem = divmod(a*partitions, orbit)
        assert rem == 0
        F[m] = Fraction(coeff, prod(i**r for i, r in enumerate(m, 1)))
    return F, partitions


def boundary(F):
    """Sum of derivatives. Coefficients refer to one target monomial.

    A target with b copies of exponent i can be reached in b ways by
    differentiating one exponent i+1. If i=0 the lost variable is fixed
    and unique, and its contribution is the restriction at that face.
    """
    full, face = defaultdict(Fraction), {}
    for m, coeff in F.items():
        if m[0]:
            face[(m[0]-1,)+m[1:]] = coeff
        for i in range(1, 5):
            if m[i]:
                t = list(m)
                t[i] -= 1
                t[i-1] += 1
                full[tuple(t)] += coeff*(i+1)*t[i-1]
    assert face and full and not any(full.values())
    return face, len(full)


@cache
def integral(u, v):
    """Integrate (1-t)^u (-t)^v from 0 to 1/2 by polynomial expansion."""
    return sum(Fraction((-1)**(i+v)*comb(u, i), (i+v+1)*2**(i+v+1))
               for i in range(u+1))


def from_face(p, B):
    """Assign exactly p exponents to each set of p variables."""
    polynomial = defaultdict(Fraction)
    for m, coeff in B.items():
        assert sum(m) == 2*p and degree(m) == 4*p+4
        for a in product(*(range(i+1) for i in m)):
            if sum(a) != p:
                continue
            b = tuple(i-j for i, j in zip(m, a))
            ways = (factorial(p)//factorials(a))*(factorial(p)//factorials(b))
            polynomial[degree(a), degree(b)] += ways*coeff
    assert all(polynomial[v, u] == c for (u, v), c in polynomial.items())
    value = -sum(c*integral(u, v) for (u, v), c in polynomial.items())
    return value, sum(bool(c) for c in polynomial.values())


def virtual_derivative(p, F):
    """Differentiate a different evaluation directly in the orbit basis.

    For each exponent i, mark a choice of r of its copies for the first
    group by z^r. At mu=2p the group positions are 1/2 and -1/2,
    accounting for the signs below and one common power of two. Every
    assignment uses more than p variables from the second group. Its
    falling factorial vanishes at the base point, so position derivatives
    have zero coefficient. Differentiate the binomial polynomials instead.
    """
    n = 2*p+1
    # Binomial(mu-p,k) and its derivative, at mu=2p, by the product rule.
    values, deriv = [Fraction(1)], [Fraction(0)]
    for k in range(n):
        deriv.append((values[k]+(p-k)*deriv[k])/(k+1))
        values.append((p-k)*values[k]/(k+1))
    assert all(not values[k] for k in range(p+1, n+1))
    result = Fraction(0)
    for m, coeff in F.items():
        # Product of (z+(-1)^i)^m_i, truncated at z^(p+1).
        counts = [1]+[0]*p
        for i, multiplicity in enumerate(m, 1):
            for _ in range(multiplicity):
                counts = [((-1)**i)*x + (counts[r-1] if r else 0)
                          for r, x in enumerate(counts)]
        total = sum(x*comb(p, r)*factorial(r)*deriv[n-r]*factorial(n-r)
                    for r, x in enumerate(counts))
        result += coeff*total/factorials(m)
    return result/2**(4*p+5)


def main():
    pair = block_totals(2)
    totals = block_totals(3)
    orbits = cancelled = 0
    for p in range(2, 21):
        totals = tensor(totals, pair)
        if p < 3:
            continue
        F, count = integrate_blocks(p, totals)
        B, size = boundary(F)
        I, terms = from_face(p, B)
        derivative = virtual_derivative(p, F)
        closed = Fraction((-1)**(p+1)*p*factorial(p), 360*12**p)
        assert I == derivative == closed and (-1)**(p+1)*I > 0, (p, I, derivative)
        print("p", p, "partitions", count, "orbits", len(F), "cancelled", size,
              "face orbits", len(B), "terms", terms, "derivative", derivative)
        orbits += len(F)
        cancelled += size
    print("Cases 18 orbits", orbits, "full-length cancellations", cancelled)
    print("Face integrals, signs, virtual derivatives and closed formula: OK")


if __name__ == "__main__":
    main()
