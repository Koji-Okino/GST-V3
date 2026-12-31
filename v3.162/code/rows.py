"""Two assignments at one index. The profile 000002322212022."""

import limit
from functools import reduce
import sympy as sp
from sympy.polys.rings import ring
from math import prod
from itertools import combinations
import flint as fl

R = fl.fmpq_mpoly_ctx.get(("r", "k", "l", "x"))
r, k, l, x = R.gens()
one = R.constant(1)


def co(p, n, i=3):
    return R.from_dict(
        {m[:i] + (0,) + m[i + 1 :]: v for m, v in p.terms() if m[i] == n}
    )


def rad(p):
    return prod((q for q, e in p.factor()[1]), start=one)


def sat(p, w):
    if not p:
        return p
    while True:
        h = p.gcd(w)
        if h.is_constant():
            return p / p.leading_coefficient()
        p = p / h


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def interp(z):
    rows = []
    for p, q, h in zip(*z):
        a, b = [det(q, h) * p[i] + x * det(p, q) * h[i] for i in range(2)]
        cm = a.gcd(b)
        assert cm.degrees()[3] == 0
        rows.append((a / cm, b / cm))
    return zip(*rows)


def model(case):
    t, u = 3 - r, 1 - 3 * r
    A, B = r * r - 1, r * r - 6 * r + 1
    a, b = (r, one) if case != 1 else (t, u)
    h, i = (r, one) if case != 2 else (t, u)
    z = [
        [(k, one), (-k * r, one), (-k, r)],
        [(one, one), (-a, b), (-b, a)],
        [(-l * h, i), (-l * i, h), (l, one)],
    ]
    g, f = map(list, interp(z))
    return f, g, A, B


def setup(f, g, A, B, double=False):
    X = [f[i - 2] * g[i - 1] - f[i - 1] * g[i - 2] for i in range(3)]
    Z = prod(X)
    S = [a * a * b * c for a, b, c in zip(X, f, g)]
    E = 2 * A * sum(S) + B * Z
    P = B * E + A * A * Z
    N = x * x if double else x * (x - 1)
    J = (P**2 - 64 * A**3 * E * prod(f + g)) / N**2
    assert J.degrees()[3] <= 6
    return P, J, N, X


from flint import fmpz_poly as P, fmpz, fmpz_mpoly_ctx
from math import factorial


def transform(f):
    d, e = list(map(int, f.degrees()))[:2]
    coeff = [[0] * (d + 1) for j in range(e + 1)]
    for (i, j, *_), v in f.terms():
        coeff[int(j)][int(i)] = v
    return [P(c) for c in coeff], d, e


def lagrange(X, Y):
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
    assert all(m[2:] == (0, 0) for a0 in (f, g) for m, c in a0.terms())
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
    return lagrange(X, Y)


def integer(f):
    from math import lcm

    den = lcm(*(int(q.denominator) for m, q in f.terms()))
    return fmpz_mpoly_ctx.get(("r", "k", "l", "x")).from_dict(
        {m: int(y * den) for m, y in f.terms()}
    )


def double_model(contact=False):
    # Match b_j(0), b_j'(0) and b_j(infinity).
    R0 = 3 * one if contact else r
    t, u = 3 - R0, 1 - 3 * R0
    A, B = R0 * R0 - 1, R0 * R0 - 6 * R0 + 1
    g = []
    f = []
    for (a, b), (c, d) in zip(
        [(one, one), (-R0, one), (-one, R0)], [(-k * t, u), (-k * u, t), (k, one)]
    ):
        D = b * c - a * d
        h = b * D + x * a * b * d
        j = a * D + x * a * b * c
        v = h.gcd(j)
        assert v.degrees()[3] == 0
        f.append(h / v)
        g.append(j / v)
    return f, g, A, B


def forbidden(f, g, X, base):
    h = prod(det([co(a, 0), co(a, 1)], [co(b, 0), co(b, 1)]) for a, b in zip(f, g))
    # All X have full degree in x because infinity is a node.
    return rad(base * h * prod(a.resultant(b, "x") for a, b in combinations(X, 2)))


def data(case, style):
    f, g, A, B = double_model() if case == 3 else model(case)
    P, J, N, X = setup(f, g, A, B, case == 3)
    U = f[0] * (f[1] if style == 1 else g[1]) * f[2] * g[2]
    a, b, c = co(U, 0), U.subs({"x": 1}), co(U, 4)
    if case == 3:
        s = a * a * c
        ip = (
            co(P, 0) * a * c
            + (co(P, 1) * a - co(P, 0) * co(U, 1)) * c * x
            + co(P, 6) * a * a * x**2
        )
    else:
        s = a * b * c
        ip = (
            co(P, 0) * (s / a) * (1 - x)
            + P.subs({"x": 1}) * (s / b) * x
            + co(P, 6) * (s / c) * (x * x - x)
        )
    K = (s * P - ip * U) / N
    D = (K * K - J * s**2) / U
    assert K.degrees()[3] <= 3 and D.degrees()[3] <= 2
    base = r * A * (r - 3) * (3 * r - 1) * k * (l if case != 3 else 1)
    W = forbidden(f, g, X, base)
    assert sat(s, W).is_constant()
    ds = [sat(p, W) for p in [D.subs({"x": 1})] + [co(D, i) for i in range(3)]]
    assert all(ds)
    return ds, W, X


def disc(a):
    return co(a, 1) ** 2 - 4 * co(a, 0) * co(a, 2)


def gcds(v):
    return reduce(lambda a, b: a.gcd(b), v)


def monic(v):
    return gcds(v).monic()


def univar(f):
    assert all(m[1:] == (0, 0, 0) for m, c in f.terms())
    return sp.Poly.from_dict(
        {(int(m[0]),): sp.Rational(str(c)) for m, c in f.terms()}, z, domain=sp.QQ
    )


z = sp.Symbol("z")


def real_factors(p):
    assert p
    out = set()
    for q, m in p.factor()[1]:
        a = univar(q)
        if a.count_roots():
            out.add(a.monic().as_expr())
    return out


def flpoly(p):
    assert p
    return R.from_dict({(i, 0, 0, 0): v for i, v in enumerate(p) if v})


def second(a, b):
    return res(integer(a), integer(b))


def solve1(p, hs, ds, W, X, bad=False):
    h = sp.Poly(p, z)
    assert h.is_irreducible
    L = sp.QQ.alg_field_from_poly(h)
    a = L.unit
    T, y = ring("k", L)
    U, b = ring("l", L)

    def ev(q, Y, V):
        return sum(
            (
                L.convert(sp.Rational(str(c))) * a ** int(i) * Y ** int(j) * V ** int(m)
                for (i, j, m, n), c in q.terms()
            ),
            L.zero * Y * V,
        )

    gk = monic([ev(q, y, L.one) for q in hs])
    if bad and gk == y * y:
        assert p == z**2 + 2*z - 7
        print("Only k=0 for", p)
        return
    assert gk.degree() == 1
    k0 = -gk.get((0,), L.zero)
    gl = monic([ev(q, k0, b) for q in ds])
    assert gl.degree() == 1
    l0 = -gl.get((0,), L.zero)
    if bad:
        assert p == 7*z**2 - 2*z - 1
        factor = r*l + 3*r - 3*l - 1
        assert not W % factor and not ev(factor, k0, l0)
        assert not ev(W, k0, l0)
        print("Forbidden lift: r*l + 3*r - 3*l - 1 vanishes for", p)
        return
    assert ev(W, k0, l0)
    D = ev(disc(X[0]), k0, l0)
    positive(h, D)
    print("Linear lifts and positive first discriminant for", p)


def positive(h, D):
    g = sp.Poly.from_list([sp.Rational(str(c)) for c in D.to_list()], z, domain=sp.QQ)
    assert g and h.count_roots()
    for (a, b), e in h.intervals(eps=sp.Rational(1, 10**24)):
        assert e == 1 and g.eval(a) > 0 and not g.count_roots(a, b)


def plug(p, num, den, i):
    d = p.degrees()[i]
    return sum(co(p, j, i) * num**j * den ** (d - j) for j in range(d + 1))


def curve(ds, W, X, cm):
    a = r * (r + 1) ** 3
    b = (r - 3) * (r - 1) ** 3
    assert sat(
        cm, (k * b - a) * (r * r - r + 1) * (3 * r * r - 2 * r + 3)
    ).is_constant()

    def replace(p):
        return plug(p, a, b, 1)

    values = [replace(q) for q in ds]
    v = gcds(values)
    line = (r * r - 3 * r) * l + 3 * r * r - 3
    assert sat(v, replace(W)) == line
    red = [q / v for q in values]
    H = gcds([a0.resultant(b0, "l") for a0, b0 in combinations(red, 2)])
    assert not real_factors(sat(H, W))
    D = plug(replace(disc(X[0])), 3 * (1 - r * r), r * (r - 3), 2)
    assert (
        D and D.leading_coefficient() > 0 and all(n % 2 == 0 for q, n in D.factor()[1])
    )
    # The multiplier used to clear both denominators has even exponents.
    assert (
        disc(X[0]).degrees()[1] % 2 == 0 and replace(disc(X[0])).degrees()[2] % 2 == 0
    )
    print("Common curve: first discriminant is a square times a positive constant.")


def exception(ds):
    p = 7 * r * r - 2 * r - 1
    c = ds[1] % p
    assert c.degrees()[1:] == (0, 0, 0) and c.gcd(p).is_constant()
    print("Leading drop excluded by constant term.")


def main(case, style):
    ds, W, X = data(case, style)
    print("Ordinary nodes, case", case, style)
    if case == 3:
        G = gcds([ds[1].resultant(d, "k") for d in ds[2:]])
        print("Double node, degrees", [d.degrees()[:2] for d in ds[1:]])
        f = real_factors(sat(G, W))
        assert f == ({z * z - 2 * z / 7 - sp.Rational(1, 7)} if style == 2 else set())
        if style == 2:
            exception(ds)
        return
    W1 = prod((p for p, e in W.factor()[1] if p.degrees()[2] == 0), start=one)
    hs = [rad(sat(ds[0].resultant(d, "l"), W1)) for d in ds[1:]]
    assert all(hs)
    expected_deg = {
        (1, 1): [(47, 15), (83, 26), (66, 19)],
        (1, 2): [(44, 12), (79, 19), (63, 16)],
        (2, 1): [(8, 2), (31, 9), (26, 6)],
        (2, 2): [(6, 0), (26, 3), (25, 2)],
    }
    assert [h.degrees()[:2] for h in hs] == expected_deg[case, style]
    print("Bidegrees", [h.degrees()[:2] for h in hs])
    s = 7 * z * z - 2 * z - 1
    if case == 2 and style == 2:
        assert real_factors(hs[0]) == {sp.Poly(s, z).monic().as_expr()}
        exception(ds)
        return
    if case == 1 and style == 2:
        cm = gcds(hs)
        curve(ds, W, X, cm)
        hs = [p / cm for p in hs]
    F = second(hs[0], hs[1])
    G = second(hs[0], hs[2])
    assert (F.degree(), G.degree()) == {
        (1, 1): (2301, 1759),
        (1, 2): (1345, 1085),
        (2, 1): (117, 86),
    }[case, style]
    print("Second degrees", F.degree(), G.degree(), flush=True)
    factors = real_factors(sat(flpoly(F.gcd(G)), W))
    expected = []
    if case == 1:
        expected = (
            [9 * z**3 - 77 * z * z + 11 * z - 31]
            if style == 1
            else [
                s,
                z * z + 2 * z - 7,
                19 * z**4 + 108 * z**3 - 78 * z * z + 108 * z + 19,
            ]
        )
    assert factors == {sp.Poly(q, z).monic().as_expr() for q in expected}, factors
    for p in expected:
        solve1(p, hs, ds, W, X, sp.degree(p, z) == 2)


for case in [3, 2, 1]:
    for style in [1, 2]:
        main(case, style)


def square(J, W):
    def eq(c):
        a, b, d, e, m, n, p = c
        u = 4 * a * d - b * b
        v = 8 * a * a * e - b * u
        return [
            u * u + 4 * b * v - 64 * a**3 * m,
            u * v - 64 * a**4 * n,
            v * v - 256 * a**5 * p,
        ]

    c = [co(J, t) for t in range(7)]
    return [sat(a, W) for a in eq(c) + eq(c[::-1])]


def double_contact():
    f, g, A, B = double_model(True)
    _, J, _, X = setup(f, g, A, B, True)
    W = forbidden(f, g, X, k)
    assert gcds(square(J, W)).is_constant()
    print("Double ordinary point, contact at infinity: unit gcd.")


def contact(i, j):
    nodes = [
        [(k, one), (-k * 3, one), (-k, 3 * one)],
        [(one, one), (-3 * i * one, one), (-one, 3 * i * one)],
        [(-l * j * 3, one), (-l, 3 * j * one), (l, one)],
    ]
    g, f = map(list, interp(nodes))
    _, J, _, X = setup(f, g, one, -one)
    W = forbidden(f, g, X, k * l)
    H = square(J, W)

    def rev(p):
        return R.from_dict({(j, m, i, n): v for (i, j, m, n), v in p.terms()})

    F, G = [second(rev(H[0]), rev(H[d])) for d in (1, 3)]
    c = F.gcd(G)
    pol = R.from_dict({(0, m, 0, 0): a for m, a in enumerate(c) if a})
    expected = (
        27 * k * k + 26 * k + 27
        if i
        else (7 * k**3 - 14 * k * k + 5 * k - 1) * (2 * k + 1)
    )
    assert rad(sat(pol, W)) == rad(expected), (pol.factor(), expected)
    print(
        "Contact labels",
        3,
        3 * i,
        3 * j,
        "degrees",
        F.degree(),
        G.degree(),
        "residue",
        expected,
    )
    for ph in (
        [27 * z * z + 26 * z + 27]
        if i
        else [7 * z**3 - 14 * z * z + 5 * z - 1, 2 * z + 1]
    ):
        h = sp.Poly(ph, z)
        assert h.is_irreducible
        L = sp.QQ.alg_field_from_poly(h) if h.degree() > 1 else sp.QQ
        a = L.unit if L != sp.QQ else L(-1, 2)
        U, b = ring("l", L)

        def ev(q):
            return sum(
                (
                    L.convert(sp.Rational(str(c))) * a ** int(j) * b ** int(m)
                    for (i1, j, m, n), c in q.terms()
                ),
                U.zero,
            )

        gl = monic([ev(q) for q in H])
        if h.degree() == 1:
            assert not i
            assert gl == ((b + 1)**2 if j else (b - L(1, 2))**2)
            assert not ev(W) % gl
            print("Forbidden double root at k=-1/2, l =", "-1" if j else "1/2")
            continue
        assert gl.degree() == 1 and gl.gcd(ev(W)).degree() == 0

        def lift(q):
            return (ev(q) % gl).get((0,), L.zero)

        if i:
            assert h.count_roots() == 0
            assert lift(disc(X[1])) / lift(co(X[1], 2) ** 2) == L.convert(
                sp.Rational(-36, 5)
            )
            print("Conjugate nodes, normalized second discriminant -36/5.")
        else:
            assert h.count_roots() == 1
            positive(h, lift(disc(X[0])))
            print("Real nodes, positive first discriminant.")


double_contact()
for i, j in [(1, 0), (0, 1), (0, 0)]:
    contact(i, j)
