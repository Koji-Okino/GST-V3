"""Exact endpoint -1 exclusion. Inherited x,y ring slots stand for m,n."""

import limit
from math import comb
from flint import fmpq_mat, fmpq_poly, fmpz_poly, nmod_mpoly_ctx, nmod_poly
from scale148 import (
    ctx,
    u,
    v,
    m,
    n,
    chart,
    calc,
    Kbuild,
    exact,
    minors,
    det3,
    rows as direction_rows,
    minors3,
    prop,
    get,
    Q,
)
from scale149 import rows, bidegree, univariate, field_gcd, swap
from alternate_scale149 import direct


def reverse(h):
    # s^d h(1/s,s z). The v,n slots now stand for s,z.
    d = max(e[1] - e[4] for e, c in h.terms())
    return ctx.from_dict(
        {(0, d - e[1] + e[4], 0, 0, e[4], 0, 0, 0): c for e, c in h.terms()}
    )


def transform(f, a, b):
    # Translate the center a/b to zero using z=(a+Z)/b, clearing b.
    d = f.degrees()[4]
    x = sum(get(f, 4, j) * (a + n) ** j * b ** (d - j) for j in range(d + 1))
    k = min(e[1] + e[4] for e, _ in x.terms())
    # Two charts Z=s z' and s=Z s', divided by the exceptional power.
    F = ctx.from_dict(
        {(0, e[1] + e[4] - k, 0, 0, e[4], 0, 0, 0): c for e, c in x.terms()}
    )
    E = ctx.from_dict(
        {(0, e[1], 0, 0, e[1] + e[4] - k, 0, 0, 0): c for e, c in x.terms()}
    )
    return F, E, k


def infinity(D, H):
    # Each tuple lists (center numerator, denominator, multiplicities,
    # multiplicities at the other chart origin if used).
    f, g = reverse(D), reverse(H)
    assert get(f, 1, 0) and get(g, 1, 0)
    assert [max(e[1] - e[4] for e, c in x.terms()) for x in (D, H)] == [64, 99]
    terms = []

    def add(f, g, a, b, expected, other=None):
        F, X, i = transform(f, a, b)
        G, Y, j = transform(g, a, b)
        assert (i, j) == expected
        terms.append(i * j)
        if other:
            orders = tuple(min(e[1] + e[4] for e, c in z.terms()) for z in (X, Y))
            assert orders == other
            terms.append(orders[0] * orders[1])
        return F, G

    f, g = add(f, g, -2, 1, (28, 54))
    f, g = add(f, g, -1, 1, (27, 50))
    add(f, g, 9, 2, (2, 2))
    add(f, g, -1, 2, (4, 2), (2, 1))
    f, g = add(f, g, 2, 1, (16, 31))
    f, g = add(f, g, 1, 1, (11, 18))
    add(f, g, 1, 2, (3, 2), (1, 1))
    add(f, g, -2, 1, (7, 6))
    assert sum(terms) == 3619
    print(
        "At infinity:",
        terms,
        "sum 3619, S92 degree bound 7740 - 3619 = 4121.",
        flush=True,
    )


def jet_blocks(poly, f, root, N):
    h = poly.degrees()[4]
    # At root a/b write n=(a+z)/b and multiply by b^h.
    # At infinity the local variable is 1/n. Coefficients are expanded
    # in powers of f by repeated division, with remainders of degree < d.
    vals = rows(poly)
    if root is None:
        vals = vals[::-1]
        a, b = fmpz_poly([]), 1
    else:
        a, b = root
    d = f.degree()
    powers = [a**j for j in range(h + 1)]
    A = {}
    for j in range(min(h + 1, N)):
        if not a:
            z = fmpq_poly(vals[j])
        else:
            z = fmpq_poly(
                sum(
                    comb(k, j) * b ** (h - k) * powers[k - j] * vals[k]
                    for k in range(j, h + 1)
                )
            )
        for r in range(d):
            y = z.left_shift(r)
            for i in range(N - j):
                y, rem = divmod(y, f)
                if rem:
                    A[i, j, r] = [rem[s] for s in range(d)]
    cond = []
    basis = [(k - j, j) for k in range(N) for j in range(k + 1)]
    index = {ij: t * d for t, ij in enumerate(basis)}
    for i, j in basis:
        for r in range(d):
            row = [0] * (len(basis) * d)
            seen = False
            for (a, b, t), coeffs in A.items():
                if t == r and a + b + i + j < N:
                    h = index[a + i, b + j]
                    row[h : h + d] = coeffs
                    seen = True
            if seen:
                cond.append(row)
    return cond, len(basis) * d


def length(d, g, f, pt, N):
    f = fmpq_poly(f)
    l, L = jet_blocks(d, f, pt, N)
    r, R = jet_blocks(g, f, pt, N)
    assert L == R
    dim = L - fmpq_mat(l + r).rank()
    assert dim % f.degree() == 0
    return dim // f.degree()


def divisibility(D, G, H):
    # Each center is (numerator coefficients, denominator), None is infinity.
    for f, pts, N, want in [
        ([-1, 1], [([-4], 1), None], 7, 12),
        ([1, 1], [([1], 1), ([4], 3)], 8, 10),
        ([-1, 2], [([8], 5)], 12, 24),
        ([-1, 0, 2], [([-2, -4], 3)], 5, 4),
        ([-1, -1, 1], [None], 24, 88),
        ([1, -1, 1], [None], 24, 88),
        ([-1, -4, -4, 8], [([8, 0, -16], 3)], 3, 2),
    ]:
        base = sum(c * v**i for i, c in enumerate(f))
        assert all(z % base for z in (D, G, H))
        roots = [None if t is None else (fmpz_poly(t[0]), t[1]) for t in pts]
        totals = [sum(length(D, g, f, x, N) for x in roots) for g in (G, H)]
        assert min(totals) == want
        print("Finite jets", f, N, totals, flush=True)


def modular(D, G, H, expected, p):
    from flint import fmpz

    assert fmpz(p).is_prime()
    rc = nmod_mpoly_ctx.get(("v", "n"), p)

    def unpack(g):
        t = rc.from_dict({(e[1], e[4]): int(c) % p for e, c in g.terms()})
        assert t.degrees() == bidegree(g)
        return t

    a, b, c = map(unpack, (D, G, H))

    def project(z):
        X = a.resultant(z, 1)
        assert X.degrees()[1] == 0
        return nmod_poly([int(X[(j, 0)]) for j in range(X.degrees()[0] + 1)], p)

    A, B = project(b), project(c)
    assert (A.degree(), B.degree()) == (4666, 4121)
    R = nmod_poly([int(k) for k in univariate(expected).coeffs()], p)
    J = A.gcd(B)
    assert R.degree() == J.degree() == 412 and J * R[412] == R
    print(f"Modulo {p}: degrees 4666 4121, gcd degree 412.", flush=True)


def evaluate(h, slot, num, den):
    d = h.degrees()[slot]
    return ctx.from_dict(
        {e: c * den ** (d - e[slot]) * num ** e[slot] for e, c in h.terms()}
    ).subs({ctx.names()[slot]: 1})


def main():
    minus = 0 * u - 1
    X, P, Y, Z = chart(minus, v, m, n)
    K, L, N = Kbuild(minus, v, m, n)
    A, B = calc(minus, v, m, n)[:2]
    T = det3(*direction_rows(minus, v, m, n)[2:])
    assert T.degrees()[6] == 3
    TA, TB = [minors3(h, T)[0] for h in (A, B)]
    psi, chi, j, k, delta = (
        v * v - v - 1,
        v * v - v + 1,
        2 * v - 1,
        2 * v * v - 1,
        8 * v**3 - 4 * v * v - 4 * v - 1,
    )
    for f in (v - 3, psi, chi, j, k, delta):
        assert univariate(f).factor()[1] == [(univariate(f), 1)]
    for a, b in [(3, 1), (7, 9)]:
        fs = [evaluate(h, 2, a, b) for h in (K, N, TA, TB)]
        R, S, U = [fs[0].resultant(h, 4) for h in fs[1:]]
        prop(R.gcd(S).gcd(U), (psi * chi) ** 4)
        for f in (psi, chi):
            assert field_gcd(f, *fs) == 1
    print("Two exceptional m-values excluded by four unit gcds.", flush=True)
    V, W = [
        exact(g, X * Y * v**2 * (m - 3) * (9 * m - 7)) for g in minors(minus, v, m, n)
    ]
    F = K.resultant(L, 2)
    comps = {bidegree(f): f for f, _ in F.factor()[1]}
    D, E, I, J, O = [comps[a] for a in ((5, 2), (8, 2), (12, 3), (14, 5), (92, 28))]
    prop(F, (v + 1) * (v - 1) ** 2 * Z**2 * D**2 * E * I**2 * J * O)
    G, H = [exact(K.resultant(g, 2), Z**k) for g, k in ((V, 3), (W, 2))]
    G, H = [a // a.content() for a in (G, H)]
    assert bidegree(G) == (172, 60) and bidegree(H) == (153, 54)
    print("Five factors and projections (172,60) (153,54).", flush=True)
    h = psi * chi
    checks = [
        (D, (228, 198), (v + 1) ** 4 * (v - 1) ** 5 * (v - 3) ** 2 * h**10),
        (E, (378, 334), (v + 1) ** 2 * (v - 1) ** 5 * j**3 * h**10),
        (I, (556, 492), j**3 * h**14),
        (J, (749, 657), (v - 1) ** 4 * (v - 3) ** 4 * j**9 * k**4),
        (O, None, (v + 1) ** 10 * (v - 1) ** 12 * j**24 * k**4 * h**88 * delta**2),
    ]
    counts = [0, 0, 0, 0]
    for d, degs, expected in checks:
        if degs is not None:
            R, S = direct(d, G), direct(d, H)
            assert (R.degree(), S.degree()) == degs
            z = R.gcd(S)
            assert z // z.content() == univariate(expected)
            print("Direct", bidegree(d), degs, "gcd", z.degree(), flush=True)
        else:
            infinity(d, H)
            for p in (1000003, 998244353):
                modular(d, G, H, expected, p)
            divisibility(d, G, H)
        for f in (v - 3, psi, chi, j, k, delta):
            if expected % f:
                continue
            z = field_gcd(f, d, G, H)
            if f == j:
                counts[1] += 1
                power = 3 if d == J or d == O else 1
                assert z == (Q(n) - 8 * Q(1 + u * 0) / 5) ** power
            elif f == k:
                counts[2] += 1
                assert not (z - (Q(n) + (4 * Q(u) + 2) / 3) ** 2) % Q(swap(f))
                assert not (
                    Q(swap(Z)) - (1 + Q(u) ** 2) * (Q(n) + (4 * Q(u) + 2) / 3)
                ) % Q(swap(f))
            elif f == delta:
                counts[3] += 1
                assert z == Q(n) + (16 * Q(u) ** 2 - 8) / 3
                assert not (Q(swap(Y)) - (2 * Q(u) - 1) * z) % Q(swap(f))
            else:
                counts[0] += 1
                assert z == 1
    assert counts == [10, 4, 2, 1]

    def half(g):
        return evaluate(evaluate(g, 1, 1, 2), 4, 8, 5)

    prop(half(K).gcd(half(L)), (m - 1) ** 3)
    assert not half(X - P).subs({"x": 1}) and not half(Y - Z)
    print("Field gcds: 10 units, 4 force I=L, 2 force q=0, 1 forces y=0.")
    print("Endpoint -1 excluded.")


if __name__ == "__main__":
    main()
