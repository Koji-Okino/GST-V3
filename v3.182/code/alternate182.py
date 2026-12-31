"""Recheck Section 3 by residues, multinomials and integer row reduction."""
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from functools import cache
from math import factorial, gcd, lcm, prod
import sympy as S


def odd_determinant():
    a, q = S.symbols("a q")
    # Put H_u = (T^2 - 1)^(q/2) (T - 1)^(-u).
    # F(u,n) = [T^(-n)] H_u / [T^(-1)] H_0. Parity and adjacent
    # binomial coefficients give the initial values in the first branch.
    @cache
    def F(u, n):
        if u == 0:
            return (1, 0, 1 / (q + 3), 0)[n - 1]
        if n == 1:
            # The derivative of (T+1) H_(u-1) has zero residue.
            return S.factor(-(q - u + 2) * F(u - 1, 1) / (q - 2*u + 2))
        # (T-1) H_u = H_(u-1).
        return S.factor(F(u - 1, n - 1) + F(u, n - 1))

    def C(n, i, j):
        if min(i, j) < 0:
            return 0
        return S.ff(q/(2*a), i+j) * F(2*i+3*j, n) / (factorial(i)*factorial(j))

    def row(i, j):
        return [C(4, i, j), C(2, i-1, j) - a*C(2, i, j),
                2*C(1, i-1, j) + C(1, i, j-1)]

    det = S.Matrix([row(1, 0), row(0, 1), row(2, 0)]).det()
    target = (-48*(q-1)*(q+1)**2*(q*q-6*q+12-a*(q-2))
              / (a*a*(q-6)*(q-4)**2*(q-2)**3))
    assert S.cancel(det - target) == 0
    print("(37) Residue recurrence: rational identity verified")


@cache
def monomials(e, weight):
    # Exponent tuples in increasing lexicographic order, x_e first.
    if e == 1:
        return ((),) if weight == 0 else ()
    return tuple((k,) + rest for k in range(1 + weight // e)
                 for rest in monomials(e-1, weight-k*e))


@cache
def power(e, u, n):
    # Direct multinomials in weight n of W^(u/e), without differentiation.
    return {v: S.ff(S.Rational(u, e), sum(v)) / prod(map(factorial, v))
            for v in monomials(e, n)}


def columns(e, m, q, i):
    # All multiples of the relations, then all earlier coefficients,
    # then the coefficient being tested. At (5,6,8,4) this is (42).
    n = q + i
    basis = monomials(e, n)
    for u, last in [(m, e-1), (q, i)]:
        for j in range(1, last+1):
            for shift in monomials(e, n-u-j):
                p = {tuple(a+b for a, b in zip(v, shift)): c
                     for v, c in power(e, u, u+j).items()}
                yield [p.get(v, 0) for v in basis]


def mixed_minor():
    assert monomials(5, 12)[0] == (0, 0, 0, 6)
    matrix = S.Matrix(list(columns(5, 6, 8, 4))).T
    assert matrix.shape == (10, 9)
    assert matrix[1:, :].det(method="bareiss") == -S.Rational(4478976, 5**25)
    print("(42) Direct multinomials: minor = -4478976/5^25")


def rank_pair(e, m, q, i):
    # Insert each column into an integer echelon basis. Each elimination
    # replaces v by a nonzero scalar times v plus a multiple of a pivot.
    # Removing common factors changes neither the span nor its dimension.
    pivots = {}
    for col in columns(e, m, q, i):
        before = len(pivots)
        denominator = lcm(*(c.denominator for c in col))
        v = [int(denominator*c) for c in col]
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in pivots:
                pivots[j] = v
                break
            p = pivots[j]
            v = [p[j]*x - v[j]*y for x, y in zip(v, p)]
            factor = gcd(*v)
            if factor > 1:
                v = [x//factor for x in v]
    return before, len(pivots)


def check_ranks():
    lines = (ROOT / "results" / "ranks182.log").read_text(encoding="utf-8").splitlines()
    assert len(lines) == 34 and lines[-1].startswith("Checks for ")
    seen = set()
    for line in lines[:-1]:
        E, M, Q, changes, *pairs = line.split()
        e, m, q = map(int, (E, M, Q))
        assert (e, m, q) not in seen and len(pairs) == 4
        seen.add((e, m, q))
        assert q > m > e >= 4 and m % e and all((q-k*e) % m for k in range(1+q//e))
        ranks = [rank_pair(e, m, q, i) for i in range(1, 5)]
        assert pairs == [f"{a}/{b}" for a, b in ranks], (e, m, q)
        assert changes == "".join(str(b-a) for a, b in ranks)
    print("Integer reduction: 132/132 rank pairs agree at 33 triples")


def mixed_range():
    # For f-q=e+m and q+4<=31 we have (e-2)(m-2)<=31.
    # Enumerate without any further truncation. This only checks this range.
    cases = []
    for e in range(5, 32):
        for m in range(e+1, 3+31//(e-2)):
            if gcd(e, m) != 1:
                continue
            q = e*m - 2*(e+m)
            if not m < q <= 27:
                continue
            assert all((q-k*e) % m for k in range(1+q//e))
            low, high = rank_pair(e, m, q, 4)
            assert high == low + 1
            cases.append((e, m, q))
            print(f"Mixed difference: e={e} m={m} q={q} ranks={low}/{high}")
    assert len(cases) == 8
    print("Mixed difference, e>=5, q>m, q+4<=31: 8/8 rank increases")


if __name__ == "__main__":
    odd_determinant()
    mixed_minor()
    check_ranks()
    mixed_range()
