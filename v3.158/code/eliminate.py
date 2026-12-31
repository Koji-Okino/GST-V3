"""Signed cubic interpolation and projection for the nonreciprocal cases."""

import limit
from itertools import combinations
from functools import reduce
from sympy.polys.rings import ring
from math import prod
import flint as fl
import sympy as sp

R = fl.fmpq_mpoly_ctx.get(("r", "k", "l", "x"))
r, k, l, x = R.gens()
one = R.constant(1)
A, B = r * r - 1, r * r - 6 * r + 1
base = r * A * B * (r - 3) * (3 * r - 1)


def coef(f, i, j):
    return R.from_dict(
        {m[:i] + (0,) + m[i + 1 :]: v for m, v in f.terms() if m[i] == j}
    )


def sat(f, w):
    assert f and w
    while True:
        g = f.gcd(w)
        if g.is_constant():
            return f
        f = f / g


def model(same):
    y, z = (1, r) if same else (1 - 3 * r, 3 - r)
    a, b = l * y - r * z, y + k * z
    c, d = k * y - r * z, y + l * z
    f = [a - l * b * x, r * l * (1 + r * k) * x - (1 + r * l), r * d + l * c * x]
    g = [k * a + r * b * x, r * k * (1 + r * l) - (1 + r * k) * x, c * x - k * d]
    for p, q, u, v in zip(f, g, [k, -r * k, -k], [1, 1, r]):
        assert (v * q - u * p).subs({"x": 0}) == 0
    for p, q, u, v in zip(f, g, [-y, 1, -z], [z, 1, y]):
        assert (v * q - u * p).subs({"x": 1}) == 0
    for p, q, u, v in zip(f, g, [-r, -1, 1], [l, r * l, l]):
        assert (v * q - u * p).derivative("x") == 0
    X = [f[i - 2] * g[i - 1] - g[i - 2] * f[i - 1] for i in range(3)]
    U = prod(X)
    E = 2 * A * sum(X[i] ** 2 * f[i] * g[i] for i in range(3)) + B * U
    S = [a * a * b * c for a, b, c in zip(X, f, g)]
    assert 2 * sum(v * v for v in S) - sum(S) ** 2 == U**2
    N = [x, x - 1, one]
    C = [(2 * v + sum(S)) * A + B * U for v in S]
    W = [C[i] / (N[i - 2] * N[i - 1]) for i in range(3)]
    pp = [N[i] * W[i - 2] * W[i - 1] for i in range(3)]
    P = B * E + A * A * U
    J = (P**2 - 64 * A**3 * E * prod(f + g)) / (x**2 * (x - 1) ** 2)
    assert J.degrees()[3] == 6
    for i, h in enumerate(S):
        assert prod(N) * (sum(pp) - 2 * pp[i]) - P * U == 4 * A * h * (
            3 * A * sum(S) - 2 * A * h + B * U
        )
    return f, g, X, P, J


def det(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def rad(a):
    return prod((u for u, m in a.factor()[1]), start=one)


def at(h):
    return [coef(h, 3, 0), h.subs({"x": 1}), coef(h, 3, 3), coef(h, 3, 1)]


def equations(same, case):
    f, g, X, P, J = model(same)
    if case:
        f[case - 1], g[case - 1] = g[case - 1], f[case - 1]
    L, M = prod(f), prod(g)
    H = r**2 * (3 * r - 1) * (r - 3) * k * l
    P = P * H
    J = J * H**2
    N = x * (x - 1)
    w = (
        base
        * k
        * l
        * (r * r - r + 1)
        * (k - l)
        * prod(p.resultant(q, "x") for p, q in zip(f, g))
    )
    if same:
        w *= (k * k * l - 1) * (k * l * l - 1)
    w = rad(w)

    def interpolate(F):
        a, b, c, _ = at(F)
        I = (
            (coef(P, 3, 0) / a) * (1 - x)
            + (P.subs({"x": 1}) / b) * x
            + (coef(P, 3, 6) / c) * (x**3 - x)
        )
        t = (P - F * I) / N
        assert t.degrees()[3] <= 3
        return t

    p, q = interpolate(L), interpolate(M)
    v, u, s = map(at, [L, M, p + q])
    h = [det([[v[i], u[i], s[i]] for i in b]) for b in combinations(range(4), 3)]
    values = [coef(J, 3, 0), J.subs({"x": 1}), coef(J, 3, 6)]
    for i, j in [(2, 0), (0, 2), (2, 1)]:
        delta = v[i] * u[j] - v[j] * u[i]
        num = s[i] * u[j] - s[j] * u[i]
        h.append((at(p)[j] * delta - v[j] * num) ** 2 - values[j] * delta**2)
    return [sat(t, w) for t in h], w


b1, b2 = r * r + 2 * r - 7, 7 * r * r - 2 * r - 1
b3, b4 = 21 * r**3 - 41 * r * r + 47 * r - 19, 19 * r**3 - 47 * r * r + 41 * r - 21
base2 = base * (r * r - r + 1)
d1, d2, d3 = r * r + 1, 3 * r * r - 2 * r + 3, 5 * r * r - 6 * r + 5
d4, d5 = r * r - r + 2, 2 * r * r - r + 1
mid = (
    d1
    * d2
    * d3
    * d4
    * d5
    * (r * r - 2 * r + 5)
    * (5 * r * r - 2 * r + 1)
    * (19 * r**4 - 36 * r**3 + 82 * r * r - 36 * r + 19)
)
ends = (
    d2
    * d4
    * d5
    * (r * r - 2 * r + 2)
    * (2 * r * r - 2 * r + 1)
    * (7 * r * r - 2 * r + 7)
    * b1
    * b2
    * b3
    * b4
)
results = {
    "E0": (3, 3, 6, 6, 6, 6, d3),
    "M0": (50, 30, 60, 38, 62, 39, mid),
    "M1": (40, 11, 54, 14, 66, 13, ends),
    "M2": (32, 12, 48, 13, 54, 17, d1 * d2),
    "M3": (40, 11, 52, 14, 58, 13, ends),
}


def gcd(ps):
    return reduce(lambda a, b: a.gcd(b), ps).monic()


def specialize(case, polys, h, w, rr, K):
    a = K.unit
    L, b = ring("l", K)

    def ev(t, k, l):
        return sum(
            K.convert(sp.Rational(str(z))) * a ** int(i) * k ** int(j) * l ** int(m)
            for (i, j, m, d), z in t.terms()
        )

    gl = gcd([ev(e, K.one, b) for e in polys])
    if case == 3 and rr in (b1, b2):
        assert gl == (L.one if rr == b1 else b**2)
        print("  ", rr, "gcd in l =", gl.degree(), "no nonzero solution")
        return
    assert gl.degree() == 1
    ll = -gl.get((0,), K.zero)
    T, v = ring("k", K)
    gk = gcd([ev(e, v, ll) for e in h])
    if rr == b1:
        assert ll == (13 * a - 51) / 56 and gk.degree() == 0
    elif rr == b2:
        assert ll == (-91 * a - 51) / 49 and gk.degree() == 1 and not ev(w, v, ll) % gk
    else:
        assert gk.degree() == 1 and ev(w, v, ll) % gk
        pair = (
            ((21 * a * a + 22 * a - 55) / 24, (553 * a * a + 206 * a - 371) / 760)
            if rr == b3
            else (
                (-437 * a * a + 682 * a - 649) / 840,
                (-8075 * a * a + 7606 * a - 5847) / 56,
            )
        )
        assert (-gk.get((0,), K.zero), ll) == (pair if case == 1 else pair[::-1])
    print("  ", rr, "degrees", gl.degree(), gk.degree(), "allowed", rr in (b3, b4))


def project(same, c):
    key = ("E" if same else "M") + str(c)
    h, w = equations(same, c)
    if key == "E1":
        assert h[0].is_constant()
        print(key, "nonzero constant")
        return
    if same:
        assert (
            h[0] / (r * k * k * l * l + r * k + r * l + k * k * l + k * l * l + 1)
        ).is_constant()
    w0 = prod(a for a, b in w.factor()[1] if a.degrees()[1] == 0)

    def pr(i):
        return rad(sat(h[0].resultant(h[i], "k"), w0))

    first, second = pr(1), pr(2)
    p = first.gcd(second)
    qs = [pr(n) for n in [4, 6]]
    # Rule out isolated common zeros away from the gcd curve.
    a, b = first / p, second / p
    if key in ["E0", "M3"]:
        assert b.is_constant()
    elif key == "M0":
        c3 = pr(3)
        assert ((c3 / c3.gcd(p)) / (l**3 - 1)).is_constant()
        cross = sat(a.subs({"l": 1}).gcd(b.subs({"l": 1})), base2)
        assert (cross / d2**2).is_constant()
    else:
        cross = rad(
            sat(
                reduce(lambda t, q: t.gcd(q), [b.resultant(t, "l") for t in [a] + qs]),
                base2,
            )
        )
        assert (cross / (d2 if key == "M2" else one)).is_constant()
    print(key, "no isolated real solutions off the gcd curve")
    polys = [p] + qs
    deg = tuple(d for t in polys for d in t.degrees()[::2])
    assert deg == results[key][:-1], (key, deg)
    print(key, deg, flush=True)

    # Multiplicativity reduces the two large resultants to smaller exact ones.
    def project_l(q):
        assert p.gcd(q).is_constant()
        return prod(
            t1.resultant(t2, "l") for t1, _ in p.factor()[1] for t2, _ in q.factor()[1]
        )

    out = rad(sat(project_l(qs[0]).gcd(project_l(qs[1])), base2))
    assert (out / results[key][-1]).is_constant()
    print("  projection degree", out.degrees()[0])
    for t, _ in sorted(out.factor()[1], key=lambda item: str(item[0])):
        s = sp.Symbol("r")
        F = sp.Poly(str(t).replace("^", "**"), s)
        assert F.is_irreducible
        n = len(F.intervals())
        assert n == (2 if t in (b1, b2) else 1 if t in (b3, b4) else 0)
        if n:
            specialize(c, polys, h, w, t, sp.QQ.alg_field_from_poly(F))


for c in (0, 1):
    project(True, c)
for c in (1, 2, 3, 0):
    project(False, c)
print("PASS")
