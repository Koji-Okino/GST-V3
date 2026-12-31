"""Repeat the finite six-mark checks in characteristic zero."""

import limit
from collections import Counter
import singleton150 as a
from flint import fmpq_poly as Q, fmpq_mat
from math import comb


def trim(F):
    while F and not F[-1]:
        F.pop()
    return F


def inv(x, f):
    d, b, c = x.xgcd(f)
    assert d == 1
    return b % f


def coeffs(P, f):
    # v-polynomial with coefficients in Q[u]/(f).
    L = [Q([]) for _ in range(P.degrees()[2] + 1)]
    for (w, i, j), c in P.terms():
        assert w == 0
        L[j][i] = c
    return trim([x % f for x in L])


def divide(A, B, f):
    R = A[:]
    assert B and B[-1] == 1
    q = [Q([]) for i in range(len(A) - len(B) + 1)]
    while len(R) >= len(B):
        j = len(R) - len(B)
        c = R[-1]
        q[j] = c
        for k, b in enumerate(B):
            R[j + k] = (R[j + k] - c * b) % f
        trim(R)
    return q, R


def gcd(A, B, f):
    while B:
        d = inv(B[-1], f)
        B = [(b * d) % f for b in B]
        A, B = B, divide(A, B, f)[1]
    if A and A[-1] != 1:
        d = inv(A[-1], f)
        A = [(b * d) % f for b in A]
    return A


def power_basis(f, d):
    """Verify that t=u+v generates the whole algebra K[v]/(d) over Q."""
    m, n = f.degree(), len(d) - 1
    size = m * n
    assert size > 0 and d[-1] == 1

    def vector(z):
        # Coordinates of a polynomial in the basis u^i v^j, 0<=i<m, 0<=j<n.
        h = divide(trim([s % f for s in z]), d, f)[1]
        return [h[j][i] if j < len(h) else 0 for j in range(n) for i in range(m)]

    u = Q([0, 1])
    vecs = [
        vector([comb(i, j) * u ** (i - j) for j in range(i + 1)])
        for i in range(size + 1)
    ]
    M = fmpq_mat(vecs[:-1]).transpose()
    assert M.rank() == size
    rhs = fmpq_mat([vecs[-1], vector([u]), vector([Q([]), Q([1])])]).transpose()
    sol = M.solve(rhs)
    assert M * sol == rhs
    last, U, V = [Q([sol[i, j] for i in range(size)]) for j in range(3)]
    # Now the polynomial indeterminate stands for t.
    g = Q([0, 1]) ** size - last
    factors = g.factor()[1]
    assert len(factors) == 1 and factors[0][1] == 1
    assert not ((U + V - Q([0, 1])) % g)
    return g, U, V


def kernel(matrix, g):
    """Return None for full column rank or a generator when nullity is one."""
    n = len(matrix[0])
    available = [[z % g for z in row] for row in matrix]
    pivots = []
    free = []
    for i in range(n):
        j = next((j for j, row in enumerate(available) if row[i]), None)
        if j is None:
            free.append(i)
            continue
        r = available.pop(j)
        unit = inv(r[i], g)
        r = [(z * unit) % g for z in r]
        assert r[i] == 1
        pivots.append((i, r))
        for row in available:
            if row[i]:
                c = row[i]
                for j in range(i, n):
                    row[j] = (row[j] - r[j] * c) % g
    if not free:
        return None
    assert len(free) == 1
    x = [Q([]) for i in range(n)]
    x[free[0]] = Q([1])
    for i, r in reversed(pivots):
        x[i] = (-sum(z * t for z, t in zip(r, x, strict=True))) % g
    for row in matrix:
        assert not (sum(z * t for z, t in zip(row, x, strict=True)) % g)
    return x


def rank_test(rows, F, g, U, V):
    powers = [{0: Q([1])}, {0: Q([1])}]

    def power(j, k):
        if k not in powers[j]:
            powers[j][k] = ((U, V)[j] * power(j, k - 1)) % g
        return powers[j][k]

    def value(P):
        z = Q([])
        for (w, i, j), t in P.terms():
            assert w == 0
            z += t * power(0, i) * power(1, j)
        return z % g

    assert not any(value(z) for z in F)
    assert value(a.units)
    x = kernel([[value(z) for z in row] for row in rows], g)
    assert x is not None and len(x) == 18
    T, M, L = x[:6], x[6:16], x[16:]
    B = [Q([]) for i in range(11)]
    for i, t in enumerate(T):
        for j, s in enumerate(T):
            B[i + j] += t * s
    for i, l in enumerate(L):
        for j, m in enumerate(M):
            B[i + j] -= 4 * l * m
    # The 15 by 12 matrix of the two partials times binary quintics.
    P = [[Q([]) for _ in range(12)] for _ in range(15)]
    for j in range(6):
        for i in range(10):
            P[i + j][j] = (i + 1) * B[i + 1]
            P[i + j][j + 6] = (10 - i) * B[i]
    assert kernel(P, g) is None


def check_lex(factor, A, equations, field=None):
    """Compare the gcd route with a lexicographic basis of the same ideal."""
    import sympy as sp

    u, v, t = sp.symbols("u v t")

    def poly(P):
        assert P.degrees()[0] <= 0
        return sp.Poly.from_dict(
            {(i, j): int(c) for (_, i, j), c in P.terms()}, (u, v), domain=sp.QQ
        )

    f, G = poly(factor), poly(A)
    # Both divisors remain in the ideal, so reducing the other generators is exact.
    generators = [f.as_expr(), G.as_expr(), t - u - v]
    generators.extend(poly(P).rem(f).rem(G).as_expr() for P in equations)
    basis = sp.groebner(generators, u, v, t, order="lex", domain=sp.QQ)
    if field is None:
        assert list(basis) == [1]
        return

    def lift(p):
        return sum(sp.Rational(str(c)) * t**j for j, c in enumerate(p.coeffs()))

    g, U, V = map(lift, field)
    assert sp.Poly(g, t, domain=sp.QQ).is_irreducible
    assert list(basis) == [u - U, v - V, g]


def main():
    totals = Counter()
    for i, q, F, G, A, factor in a.finite():
        f = Q([factor[0, k, 0] for k in range(factor.degrees()[1] + 1)])
        d = coeffs(A, f)
        for h in G:
            d = gcd(d, coeffs(h, f), f)
        assert d and d[-1] == 1
        if len(d) == 1:
            check_lex(factor, A, G)
            totals[0] += 1
            continue
        print("list", i, "f", f, "degree in v", len(d) - 1, flush=True)
        assert q[5] == ("01", "01")
        g, U, V = power_basis(f, d)
        check_lex(factor, A, G, (g, U, V))
        rank_test(a.rows(q), F + [A, factor], g, U, V)
        print("  t=u+v degree", g.degree(), "ranks 17,12")
        totals[g.degree()] += 1
    assert totals == {0: 17, 1: 1, 2: 2, 3: 1, 4: 2, 5: 1}
    print("17 empty. Field degrees 1,2,2,3,4,4,5. All 21 conjugates excluded.")
    print("Lexicographic bases confirm all 24 cases, including both coordinates in each field.")


if __name__ == "__main__":
    main()
