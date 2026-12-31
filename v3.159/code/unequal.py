"""Exact projection for the split degrees (3,1,2), excluding contact."""

import limit
from functools import reduce
import sympy as sp
from sympy.polys.rings import ring
from flint import fmpq_mpoly_ctx
from math import prod

R = fmpq_mpoly_ctx.get(("r", "a", "b", "x"))
r, a, b, x = R.gens()


def coeff(f, j, i=3):
    return R.from_dict(
        {m[:i] + (0,) + m[i + 1 :]: v for m, v in f.terms() if m[i] == j}
    )


from flint import fmpz_poly as P, fmpz, fmpz_mpoly_ctx
from math import factorial


def transform(f):
    d, e = list(map(int, f.degrees()))[:2]
    coeff = [[0] * (d + 1) for j in range(e + 1)]
    for (i, j, *_), v in f.terms():
        coeff[int(j)][int(i)] = v
    return [P(c) for c in coeff], d, e


def interp(X, Y):
    # Lagrange interpolation on consecutive integers with denominator n!.
    n = len(X) - 1
    c = fmpz(1)
    for j in range(n + 1):
        Y[j] *= (-1) ** (n - j) * c
        c = c * (n - j) // (j + 1)

    def rec(i, j):
        if i + 1 == j:
            return P([-X[i], 1]), P([Y[i]])
        m = (i + j) // 2
        a, b = rec(i, m)
        d, e = rec(m, j)
        return a * d, a * e + b * d

    return rec(0, n + 1)[1] / fmpz(factorial(n))


def res(f, g):
    # Keep the original Sylvester sizes if a leading term vanishes.
    F, u, v = transform(f)
    G, w, z = transform(g)
    n = u * z + v * w
    X = list(range(-n // 2, -n // 2 + n + 1))
    Y = []
    for a in X:
        A = P([p(a) for p in F])
        B = P([p(a) for p in G])
        s = A.degree()
        t = B.degree()
        if s < 0 or t < 0 or (s < v and t < z):
            y = fmpz(0)
        else:
            y = A.resultant(B)
            if s < v:
                y *= (-1) ** ((v - s) * z) * B[t] ** (v - s)
            if t < z:
                y *= A[s] ** (z - t)
        Y.append(y)
    return interp(X, Y)


def strip(f, w):
    assert f
    while True:
        g = f.gcd(w)
        if g.is_constant():
            return f
        f = f / g


def integer(f):
    from math import lcm

    den = lcm(*(int(q.denominator) for m, q in f.terms()))
    return fmpz_mpoly_ctx.get(("r", "a", "b", "x")).from_dict(
        {m: int(y * den) for m, y in f.terms()}
    )


def simple(case):
    U = r * x + 1
    V = x - r * r
    W = (3 - r) * x + (1 - 3 * r)
    A = r * r - 1
    B = r * r - 6 * r + 1
    N = U * V * W
    if case == 1:
        p = -a * V * W - b * U * W + (3 - r) ** 2 * U * V
        z = (a * V + b * U) * W * (1 + r) + 8 * A * U * V
    else:
        p = a * V * U * (1 - 3 * r) - b * W * U - r**2 * W * V
        z = 4 * (r - 1) * a * V * U + (1 + r) * b * W * U + A * W * V
    q = p + z
    # original a,b,1 to new a,b where q0=1,p2=a,middle scale=b
    g, h = coeff(q, 0), coeff(p, 2)
    a1, b1, a2, b2 = (
        g.derivative("a"),
        g.derivative("b"),
        h.derivative("a"),
        h.derivative("b"),
    )
    D = a1 * b2 - a2 * b1
    W0 = (
        r
        * (r - 1)
        * (r + 1)
        * (r - 3)
        * (3 * r - 1)
        * (r * r - r + 1)
        * (r * r + 1)
        * (7 * r * r - 2 * r + 7)
    )
    assert strip(D, W0).is_constant()
    g0 = g - a1 * a - b1 * b
    h0 = h - a2 * a - b2 * b
    u = (1 - b * g0) * b2 - (a - b * h0) * b1
    v = (a - b * h0) * a1 - (1 - b * g0) * a2

    def tr(P):
        t = P.derivative("a")
        s = P.derivative("b")
        return u * t + v * s + b * D * (P - a * t - b * s)

    p, q = tr(p), tr(q)
    G = p.gcd(q)
    p = p / G
    q = q / G
    z = q - p
    assert strip(G, W0).is_constant() and strip(coeff(q, 0), W0).is_constant()
    assert coeff(p, 2) == a * coeff(q, 0)
    X1 = x * p - q
    X2 = 1 - x
    X = X1 * X2 * z
    S = [X1**2, X2**2 * p * q, z**2 * x]
    E = 2 * A * sum(S) + B * X
    P = B * E + A * A * X
    J = (P * P - 64 * A**3 * E * x * p * q) / (N * N)
    c = [coeff(J, i) for i in range(7)]
    d = coeff(P, 0) / coeff(N, 0)
    e = -coeff(P, 6) / coeff(N, 3)
    assert d * d == c[0] and e * e == c[6]
    assert J.degrees()[3] == 6
    h = [
        (4 * d * d * c[2] - c[1] ** 2) * e - 4 * d**3 * c[5],
        2 * d * e * (c[3] - 2 * d * e) - c[1] * c[5],
        (4 * e * e * c[4] - c[5] ** 2) * d - 4 * e**3 * c[1],
    ]
    h = [strip(f, W0 * a) for f in h]
    return h, (p, q, z, X1, N, P, J, u, v, D), W0


def plug(f, D, Y, idx=1):
    P = R.constant(0)
    n = int(f.degrees()[idx])
    for j in range(n + 1):
        P += coeff(f, j, idx) * D ** (n - j) * Y**j
    return P


def check(case):
    h, T, W0 = simple(case)
    p, q, z, X1, N, F, J, u, v, D = T
    # Handle the common line before deleting it.
    d, y = (R.constant(1), -r) if case == 1 else (3 * r - 1, 3 - r)
    H = [plug(f, d, y) for f in h]
    g = reduce(lambda f, h: f.gcd(h), H)
    assert strip(g, W0 * plug(u, d, y)).is_constant()
    A, B, C = [f / g for f in H]
    Z = A.resultant(B, "b").gcd(A.resultant(C, "b")).gcd(B.resultant(C, "b"))
    assert strip(Z, W0).is_constant()
    print("Case", case, "line removed by node test and three resultants.", flush=True)
    out = []
    for j, k in ((0, 1), (0, 2), (1, 2)):
        f = strip(h[j].resultant(h[k], "b"), W0 * a * (d * a - y))
        assert f.gcd(f.derivative("a")).is_constant()
        out.append(integer(f))
    deg = [tuple(map(int, z.degrees()[:2])) for z in out]
    print("Bidegrees", deg, flush=True)
    assert deg == (
        [(76, 12), (57, 10), (76, 12)]
        if case == 1
        else [(116, 21), (129, 22), (116, 21)]
    )
    F = res(out[0], out[1])
    G = res(out[0], out[2])
    Z = F.gcd(G)
    degrees = (F.degree(), G.degree(), Z.degree())
    assert degrees == ((1304, 1664, 524) if case == 1 else (5121, 4726, 1318))
    print("Degrees", *degrees, flush=True)
    t = P([0, 1])
    if case == 1:
        E = (
            t**160
            * (t - 1) ** 135
            * (t + 1) ** 50
            * (t - 3) ** 61
            * (3 * t - 1) ** 74
            * (t * t + 1) ** 2
            * (5 * t * t - 6 * t + 5) ** 16
            * (t**4 - 4 * t**3 + 8 * t**2 - 4 * t + 1) ** 2
        )
    else:
        E = (
            t**122
            * (t - 1) ** 230
            * (t + 1) ** 678
            * (t - 3) ** 47
            * (3 * t - 1) ** 49
            * (t * t + 1) ** 41
            * (3 * t * t - 2 * t + 3) ** 40
            * (7 * t * t - 2 * t + 7) ** 8
            * (t * t - 2 * t + 2) ** 2
            * (2 * t * t - 2 * t + 1) ** 2
            * (21 * t**3 - 41 * t * t + 47 * t - 19)
            * (19 * t**3 - 47 * t * t + 41 * t - 21)
        )
    assert Z * E.leading_coefficient() == E * Z.leading_coefficient()
    # F and G here are D_2 and D_3 in (43). Z is their integer gcd.
    # Verify both divisions and the coprimality of the cofactors in Q[r].
    q2, rem2 = divmod(F, Z)
    q3, rem3 = divmod(G, Z)
    assert not rem2 and not rem3
    assert q2 * Z == F and q3 * Z == G
    assert q2.gcd(q3).degree() == 0
    print("Projection factorization verified.", flush=True)
    print("Exact quotients of degrees", q2.degree(), q3.degree(),
          "are coprime over Q.", flush=True)
    if case == 1:
        return
    s = sp.Symbol("s")
    field = sp.Poly(21 * s**3 - 41 * s**2 + 47 * s - 19, s)
    assert field.is_irreducible and field.count_roots(-sp.oo, sp.oo) == 1
    K = sp.QQ.alg_field_from_poly(field)
    T, t = ring("t", K)

    def ev(f, A=t, B=T.one):
        return sum(
            K.convert(sp.Rational(str(v)))
            * K.unit ** int(j)
            * A ** int(k)
            * B ** int(l)
            for (j, k, l, _), v in f.terms()
        )

    def gc(forms):
        return reduce(lambda g, h: g.gcd(h), forms).monic()

    a0 = (-11655 * K.unit**2 + 15174 * K.unit - 16219) / 8
    b0 = (21254415 * K.unit**2 - 27670966 * K.unit + 29581307) / 104576
    assert gc([ev(f) for f in out]) == t - a0
    assert gc([ev(f, a0, t) for f in h]) == t - b0
    print("Linear gcds in a and b verified.")


if __name__ == "__main__":
    check(1)
    check(2)
