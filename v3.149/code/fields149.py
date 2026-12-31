"""Repeat the finite seven-mark checks in characteristic zero."""

import limit
from collections import Counter
import singleton149 as a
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
    L = [Q([]) for _ in range(P.degrees()[1] + 1)]
    for (i, j), c in P.terms():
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
        for (i, j), t in P.terms():
            z += t * power(0, i) * power(1, j)
        return z % g

    assert not any(value(z) for z in F)
    assert value(a.forbidden)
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


def main():
    cases = {
        min(a.relabel(m, h, p))
        for _, c, m, h, p, _ in a.prior_choices()
        if len(c) == 1 and len(m) == 7 and sum(m.values()) == 9
    }
    assert len(cases) == 143
    finite = 0
    counts, dimensions, results = Counter(), Counter(), Counter()
    for q in sorted(cases):
        if sum(x in ("00", "11") for x in sum(q, ())) < 2:
            continue
        F = a.eqs(q)
        G, H = [a.eliminate(F, k) for k in (0, 1)]
        assert G and H
        if G.is_constant() or H.is_constant():
            continue
        finite += 1
        rows = a.mat(q)
        assert G.degrees()[0] == H.degrees()[1] == 0
        rad = a.prod(a.factors(G))
        for factor in a.factors(H):
            f = Q([factor[(i, 0)] for i in range(factor.degrees()[0] + 1)])
            c = coeffs(rad, f)
            for z in F:
                c = gcd(c, coeffs(z, f), f)
            assert c and c[-1] == 1
            if len(c) == 1:
                counts["empty"] += 1
                continue
            b = gcd(c, coeffs(a.forbidden, f), f)
            if b == c:
                counts["boundary"] += 1
                continue
            assert b == [Q([1])]
            counts["open"] += 1
            dimensions[len(c) - 1] += 1
            g, U, V = power_basis(f, c)
            rank_test(rows, F + [G, H, factor], g, U, V)
            results[g.degree()] += 1
    assert finite == 18
    assert counts == {"empty": 2, "boundary": 9, "open": 17}
    assert dimensions == {1: 9, 2: 7, 4: 1}
    assert results == {4: 5, 6: 3, 7: 1, 8: 6, 9: 1, 12: 1}
    assert sum(n * k for n, k in results.items()) == 114
    print("18 finite lists, 28 factor occurrences:", sorted(counts.items()))
    print("Degrees in v on the open set:", sorted(dimensions.items()))
    print("Number field degrees for t=u+v:", sorted(results.items()))
    print(
        "All 17 fields give ranks 17 and 12, covering 114 conjugates with multiplicity by list."
    )


if __name__ == "__main__":
    main()
