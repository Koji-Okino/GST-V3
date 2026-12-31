"""Project to one fixed endpoint ratio by a 14-by-14 determinant.

The inputs are (22)-(25) of GST v3.134. Use assertions and python-flint.
The initial definitions and grid routines adapt pair134.py from v3.134.
"""

import limit
from functools import lru_cache
from math import comb, factorial, prod
from flint import fmpz_mat, fmpz_poly, fmpz_mpoly_ctx

ring = fmpz_mpoly_ctx.get(("z", "R", "t", "w"))
z, R, t, w = ring.gens()
T, W = t - 1, w - 1
J, K = T**2, W**2
m, n, q = t * w - 1, (t * w) ** 2 - 3 * t * w + 1, t * w - 2
P, Q = R - t * q, 1 - R * w * q
D, S = P + R * Q, Q + P * z
C = P * Q * (2 - t + z * (2 - w))
U, V = C + t * T * D - P * S, C + w * W * D * z - Q * S
a, b = (1 + t) * J * D + U - J * C, (1 + w) * K * D * z + V - K * C
F, G = a * a - 4 * t * t * D * J * U, b * b - 4 * w * w * D * K * z * V
H = K * z * R * U - J * V
L = (
    -J * K * S * (P + Q * z)
    + 2 * K * z * U
    + 2 * J * V
    - w * K * z * a
    - t * J * b
    + 2 * (t + w) * z * J * K * D
)


def reciprocal():
    """Clear the powers of R and z in v3.130 (41) over the integers."""
    for X, Y, i, j in (
        (P, Q, 1, 0),
        (Q, P, 1, 0),
        (D, D, 2, 0),
        (F, G, 4, 2),
        (G, F, 4, 2),
        (H, -H, 3, 2),
        (L, L, 2, 2),
    ):
        rev = {}
        for (k, l, a, b), c in X.terms():
            assert k <= j and l <= i
            rev[j - k, i - l, b, a] = c
        assert ring.from_dict(rev) == Y
    print("Reciprocal identities for P,Q,D and all four quadratics verified over Z.")


def exact(a, b):
    q0, r = divmod(a, b)
    assert not r
    return q0


def split(A, index):
    out = [{} for _ in range(int(A.degrees()[index]) + 1)]
    for powers, c in A.terms():
        powers = list(map(int, powers))
        i, powers[index] = powers[index], 0
        out[i][tuple(powers)] = c
    return [ring.from_dict(d) for d in out]


@lru_cache(None)
def vand(n, m, start):
    return fmpz_mat([[i**j for j in range(m + 1)] for i in range(start, start + n + 1)])


@lru_cache(None)
def inv(n, start):
    # Lagrange coefficient matrix for n+1 consecutive points, scaled by n!
    g = prod(fmpz_poly([-i, 1]) for i in range(start, start + n + 1))
    return fmpz_mat(
        [
            list(
                (
                    exact(g, fmpz_poly([-i - start, 1]))
                    * ((-1) ** (n - i) * comb(n, i))
                ).coeffs()
            )
            for i in range(n + 1)
        ]
    ).transpose()


def vtable(p, a, b, x0=7, y0=7):
    n, m = map(int, p.degrees()[2:])
    if n < 0:
        return fmpz_mat(a + 1, b + 1)
    C = fmpz_mat(n + 1, m + 1)
    for (_, _, i, j), v in p.terms():
        C[int(i), int(j)] = v
    return vand(a, n, x0) * C * vand(b, m, y0).transpose()


def recover(M, x0=7, y0=7):
    a, b = M.nrows() - 1, M.ncols() - 1
    V = inv(a, x0) * M * inv(b, y0).transpose()
    fac = factorial(a) * factorial(b)
    P = {}
    for i in range(a + 1):
        for j in range(b + 1):
            if not V[i, j]:
                continue
            q, r = divmod(V[i, j], fac)
            assert not r
            P[(0, 0, i, j)] = q
    return ring.from_dict(P)


def rows():
    M = []
    for x, y, side, den, cnt, expected in [
        (H, L, 0, Q * J * K, 3, (4, 9, 7)),
        (H, L, 1, P * J * K, 3, (4, 7, 9)),
        (F, H, 0, J, 1, (6, 15, 12)),
        (F, H, 1, T * P, 1, (6, 13, 12)),
        (F, L, 0, J, 1, (6, 16, 13)),
        (F, L, 1, T * P, 2, (5, 14, 13)),
        (G, H, 0, W * Q, 1, (6, 12, 13)),
        (G, L, 0, W * Q, 2, (5, 13, 14)),
    ]:
        a, b, c = split(x, 0)
        d, e, j = split(y, 0)
        minors = (a * e - b * d, a * j - c * d, b * j - c * e)
        A, B = [exact(f, den) for f in minors[side : side + 2]]
        assert tuple(max(v.degrees()[k] for v in (A, B)) for k in (1, 2, 3)) == expected
        for i in range(cnt):
            row = []
            for f in (A, B):
                coeff = split(R**i * f, 1)
                assert len(coeff) <= 7
                row.extend(coeff + [0 * R] * (7 - len(coeff)))
            M.append(row)
    assert len(M) == 14
    return M


def compute(M):
    a, b = [sum(max(int(f.degrees()[k]) for f in row) for row in M) for k in (2, 3)]
    assert (a, b) == (158, 152)
    cache = {}
    tables = []
    for row in M:
        refs = []
        for f in row:
            key = tuple(f.terms())
            if key not in cache:
                cache[key] = vtable(f, a, b)
            refs.append(cache[key])
        tables.append(refs)
    Z = fmpz_mat(a + 1, b + 1)
    for i in range(a + 1):
        for j in range(b + 1):
            Z[i, j] = fmpz_mat([[h[i, j] for h in row] for row in tables]).det()
    A = recover(Z)
    for i, j in [(a + 8, b + 8), (-5, -11)]:
        assert (
            A(0, 0, i, j) == fmpz_mat([[f(0, 0, i, j) for f in row] for row in M]).det()
        )
    return A


def reduce(A):
    assert A.degrees()[2:] == (135, 127)
    phi = (2 - t * w) * (t * (t - 2) ** 2 + w * (w - 2) ** 2) - 2 * (t - 2) * (w - 2)
    B = exact(A, t**2 * w**2 * T**16 * W**13 * m**18 * q**2 * n**14 * phi**2)
    assert B.degrees()[2:] == (61, 56) and len(B) == 2794
    for i, j, r in (
        (-5, -11, 394473),
        (166, 160, 957203),
        (17, -9, 347119),
        (6, 67, 160112),
    ):
        assert int(B(0, 0, i, j)) % 1000003 == r
    c = 0 * t
    for f in split(B, 3):
        c = c.gcd(f)
    assert c == 1
    print("Determinant bidegree (135,127) on 159 by 153 grid plus two extra nodes.")
    print("Divided bidegree (61,56), 2794 terms. Coefficient gcd in t equals 1.")
    print("Bound 56 on fiber length when one ordered ratio is fixed.")
    return B


def sym(A):
    # Reuse the last two formal slots for s=t+w and d=tw.
    assert A and A.compose(z, R, w, t) == A
    A = A.primitive()[1]
    powers = [2 * R**0, t]
    while len(powers) <= A.degrees()[2]:
        powers.append(t * powers[-1] - w * powers[-2])
    B = sum(
        v * w**j * (powers[int(i - j)] if i > j else 1)
        for (_, _, i, j), v in A.terms()
        if i >= j
    )
    assert B.compose(z, R, t + w, t * w) == A
    return B


def symmetric(B):
    conjugate = B.compose(z, R, w, t)
    C = sym(exact(B - conjugate, t - w))
    assert C.degrees()[2:] == (35, 53) and C.total_degree() == 60
    for j in (2, 3):
        g = 0 * t
        for f in split(C, j):
            g = g.gcd(f)
        assert g == 1
    from flint import fmpz, nmod_poly

    p = 1000003
    assert fmpz(p).is_prime()
    A = nmod_poly([int(v(0, 0, 0, 97)) % p for v in split(C, 2)], p)
    assert A.degree() == 35 and [(v.degree(), k) for v, k in A.factor()[1]] == [(35, 1)]
    print("Irreducible specialization at d=97 modulo 1000003 of full s-degree 35.")
    print("Antisymmetric quotient in s,d: degrees 35,53 and total degree 60.")
    print(
        "Both coefficient gcds equal 1. Class bounds 35 at fixed product, 53 at fixed sum."
    )


if __name__ == "__main__":
    reciprocal()
    symmetric(reduce(compute(rows())))
