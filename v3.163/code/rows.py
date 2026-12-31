"""Ordinary assignments for profile 000002223221220."""

import limit
from functools import reduce
import sympy as sp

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


def ev(p, j, f):
    a, b = co(f, 0), co(f, 1)
    return sum(co(p, i) * (-a) ** i * b ** (j - i) for i in range(j + 1))


def data(case):
    f, g, A, B = double_model() if case == 3 else model(case)
    P, J, N, X = setup(f, g, A, B, case == 3)
    a = [f[0], g[0], f[2], f[1], g[1], g[2]]
    base = r * A * (r - 3) * (3 * r - 1) * k * (l if case != 3 else 1)
    W = forbidden(f, g, X, base)
    W = rad(W * prod(ev(v, 1, y) for v in a[:3] for y in a[3:]))
    p = [ev(P, 6, y) * (1 if i < 3 else -1) for i, y in enumerate(a)]
    n = [ev(N, 3, y) for y in a]
    for i in range(6):
        h = n[i].gcd(p[i])
        n[i] = n[i] / h
        p[i] = p[i] / h
        assert sat(n[i], W).is_constant()
    return a, W, X, p, n, J


def interpolate(case, verbose=False):
    a, W, X, p, n, J = data(case)
    assert all(w.is_constant() for w in n)
    p = [x / y for x, y in zip(p, n)]
    A = [0, 1, 3, 4]
    B = [2, 5]
    g = [prod(ev(a[j], 1, a[i]) for j in A if i != j) for i in A]
    assert all(sat(z, W).is_constant() for z in g)
    d = prod(ev(a[i], 1, a[j]) for i, j in combinations(A, 2))
    K = sum(p[i] * (d / v) * prod(a[j] for j in A if i != j) for i, v in zip(A, g))
    common = gcds([d] + [co(K, i) for i in range(4)])
    K = K / common
    d = d / common
    H = []
    for i in B:
        val = ev(K, 3, a[i]) - d * p[i]
        denom = prod(ev(a[j], 1, a[i]) for j in (A[:2] if i == 2 else A[2:]))
        den = val.gcd(denom)
        assert sat(denom / den, W).is_constant()
        val = val / den
        H.append(sat(val, W))
    Q = (K**2 - J * d**2) / prod(a[j] for j in A)
    for i in range(3):
        val = sat(co(Q, i), W)
        H.append(val)
    return H, W, X, K, d


def grid(F, G):
    def array(h):
        p = integer(h)
        d, e, u, v = list(map(int, h.degrees()))
        assert v == 0
        a = [[[0] * (d + 1) for j in range(e + 1)] for i in range(u + 1)]
        for (i, j, t, _), w in p.terms():
            a[t][j][i] = w
        return [[P(v) for v in z] for z in a], d, e, u

    A, d, e, v = array(F)
    B, b, c, t = array(G)
    h = d * t + b * v
    w = e * t + c * v
    R0 = list(range(-(h // 2), h - h // 2 + 1))
    K0 = list(range(-(w // 2), w - w // 2 + 1))
    vals = []
    for i in R0:
        f, g = ([P([p(i) for p in row]) for row in a] for a in [A, B])
        Y = []
        for j in K0:
            a = P([q(j) for q in f])
            b = P([q(j) for q in g])
            u, z = a.degree(), b.degree()
            if min(u, z) < 0 or (u < v and z < t):
                y = fmpz(0)
            else:
                y = a.resultant(b)
                if u < v:
                    y *= (-1) ** ((v - u) * t) * b[z] ** (v - u)
                if z < t:
                    y *= a[u] ** (t - z)
            Y.append(y)
        vals.append(lagrange(K0, Y))
    return R.from_dict(
        {
            (i, j, 0, 0): v
            for j in range(w + 1)
            for i, v in enumerate(lagrange(R0, [y[j] for y in vals]))
            if v
        }
    )


def sf(b):
    g = b.gcd(b.derivative("r")).gcd(b.derivative("k"))
    return b / g


def remk(h, p):
    n = p.degrees()[1]
    a = co(p, n, 1)
    while h and (q := h.degrees()[1]) >= n:
        h = a * h - co(h, q, 1) * k ** (q - n) * p
    return h


ac = 21 * r**3 - 41 * r**2 + 47 * r - 19
ae = 3 * r**3 + 7 * r**2 + r + 5
bc = 19 * r**3 - 47 * r**2 + 41 * r - 21
ak = -(189 * r**2 - 246 * r + 261) / 8
al = (7 * r**2 - 2 * r - 1) / 8
ek = -(33 * r**2 - 4 * r + 21) / 2
el = l**2 + (2 * r**2 - 2 * r + 2) * l + (115 * r**2 - 20 * r + 74) / 9
bk = k**2 + (99 * r**2 - 90 * r + 65) * k + 1
bl = -(57 * r**2 - 198 * r + 169) * (k + 1) / 144
s2 = r**2 - 6 * r + 1
s9 = (
    3 * r**9
    - 22 * r**8
    + 64 * r**7
    - 97 * r**6
    + 112 * r**5
    - 61 * r**4
    + 28 * r**3
    + 5 * r**2
    + r
    - 1
)
s5 = 3 * r**5 - 13 * r**4 + 25 * r**3 - 28 * r**2 + 18 * r - 9
s4 = r**2 - 4 * r + 1
q2 = 7 * r**2 - 2 * r - 1
a, b, t = sp.symbols("a b t")


def sr(p):
    return sp.Poly.from_dict(
        {tuple(map(int, n[:3])): sp.Rational(str(c)) for n, c in p.terms()},
        a,
        b,
        t,
        domain=sp.QQ,
    ).as_expr()


# FLINT lex division for the triangular polynomials, in the order l,k,r.
U = fl.fmpq_mpoly_ctx.get(("l", "k", "r"))


def rev(h):
    return U.from_dict({(v, j, i): c for (i, j, v, _), c in h.terms()})


def undo(u):
    return R.from_dict({(i, j, v, 0): c for (v, j, i), c in u.terms()})


def reduction(G):
    Q = [
        rev(
            R.from_dict(
                {
                    tuple(i) + (0,): fl.fmpq(str(q))
                    for i, q in sp.Poly(p, a, b, t).terms()
                }
            )
        )
        for p in G
    ]

    def red(h):
        u = rev(h)
        while True:
            z = u
            for q in Q:
                u = u % q
            if u == z:
                return undo(u)

    return red


def gb(I):
    return sp.groebner(I, t, b, a, domain=sp.QQ)


def field_gcd(p, T):
    # Euclidean gcd in (Q[r]/p)[k]. Use only for the isolated projections.
    M = univar(p)

    def normalize(f):
        if not f:
            return f
        a = co(f, f.degrees()[1], 1)
        inv = sp.invert(univar(a), M)
        c = sum((r ** int(i[0]) * fl.fmpq(str(y)) for i, y in inv.terms()), one * 0)
        return (f * c) % p

    def two(f, g):
        while g:
            g = normalize(g)
            n = g.degrees()[1]
            while f and f.degrees()[1] >= n:
                q = f.degrees()[1]
                f = (f - co(f, q, 1) * k ** (q - n) * g) % p
            f, g = g, f
        return normalize(f)

    return reduce(two, [h % p for h in T])


def lift(p, T, H, W, c):
    red = reduction([sr(p)])
    gk = field_gcd(p, T)
    if p == ae:
        # Before the five H_i are imposed the k-gcd is a square.
        assert not ((gk - (k - ek) ** 2) % p)

        def exchange(h):
            return R.from_dict({(i, v, j, 0): c for (i, j, v, _), c in h.terms()})

        # Specialize k to its unique root, then take the gcd in l.
        gl = exchange(field_gcd(p, [exchange(remk(h, k - ek)) for h in H]))
        assert not ((gl - (l + r**2 - r + 1) ** 2) % p)
        print("Extra cubic in A: both successive gcds are squares of linear factors.")
    g = gb([sr(p), sr(gk)])
    if p == q2:
        assert list(g) == [1]
        return
    red = reduction(g)
    g = gb(list(g) + [sr(red(h)) for h in H])
    red = reduction(g)
    if p in (ac, bc, ae):
        if p == ac:
            basis = [l - al, k - ak, p]
        elif p == ae:
            basis = [el, k - ek, p]
        else:
            basis = [l - bl, bk, p]
        assert list(g) == list(gb(list(map(sr, basis))))
        if p == ae:
            f, h, A, B = model(c)
            _, _, N, X = setup(f, h, A, B)
            S = [q * q * u * v for q, u, v in zip(X, f, h)]
            C = [2 * A * q + A * sum(S) + B * prod(X) for q in S]
            assert not red((co(el, 1, 2) ** 2 - 4 * co(el, 0, 2)))
            # The reduced quadratic in l is a square. Test its sole root.
            specialize = reduction([sr(l + co(el, 1, 2) / 2), sr(k - ek), sr(p)])

            def image(h):
                return sum(
                    (specialize(co(h, i)) * x**i for i in range(h.degrees()[3] + 1)),
                    one * 0,
                )

            u, v = image(C[0]), image(C[2] / N)
            assert (u.degrees()[3], v.degrees()[3]) == (5, 4)
            assert not (u.resultant(v, "x") % p)
        return
    assert not red(W)


def real_candidates(h):
    assert h
    return [q for q, e in h.factor()[1] if univar(q).intervals()]


def eliminant_l(a, b):
    def swap(h):
        return R.from_dict({(i, j, 0, 0): v for (i, _, j, _), v in h.terms()})

    return flpoly(second(swap(a), swap(b)))


def exceptional(p, H, W, c, targets):
    n = p.degrees()[1]
    assert sat(co(p, n, 1), W).is_constant()
    T = [h.resultant(p, "k") for h in H]
    R0 = [remk(h, p) for h in H]
    if n == 2:
        T = [
            co(h, 1, 1) * co(j, 0, 1) - co(j, 1, 1) * co(h, 0, 1)
            for h, j in combinations(R0, 2)
        ] + T
    g = gcds(T)
    if c == 1 and p == r * (3*r - 1)*k**2 - r + 3:
        # The p1 component requires no nonzero k coefficient.
        divisor = (3*r - 1)*l**2 + r - 3
        assert not (g % divisor)
        assert all(not (co(h, 1, 1) % divisor) for h in R0)
        assert not (remk(W, p) % divisor)
    for q, j in g.factor()[1]:
        if not q.degrees()[2]:
            assert sat(q, W).is_constant() or not univar(q).intervals()
            continue
        w = remk(W, p)
        if w % q:
            assert n == 2 and c == 1 and p.degrees()[0] == 6  # Only p3 in (47).
            assert all(
                not ((co(h, 1, 1) * co(w, 0, 1) - co(w, 1, 1) * co(h, 0, 1)) % q)
                for h in R0
            )
            v = gcds([q.resultant(co(h, 1, 1), "l") for h in R0])
            assert sat(v, W).is_constant()
    S = sorted([sat(h / g, W) for h in T if h], key=lambda q: q.degrees()[2])
    v = None
    for h in S[1:]:
        u = eliminant_l(S[0], h)
        v = u if v is None else v.gcd(u)
        if v and v.degrees()[0] < 250:
            got = real_candidates(sat(v, W))
            if {univar(a0).monic() for a0 in got} == {
                univar(a0).monic() for a0 in targets
            }:
                break
    else:
        raise AssertionError("curve residual")
    print(
        "Curve",
        c,
        p.degrees()[:2],
        "real factors of degrees",
        sorted(q.degrees()[0] for q in targets),
    )
    for h in targets:
        lift(h, [p], H, W, c)


def mod47(p, T, H):
    v = univar(p).clear_denoms(convert=True)[1]
    assert v.degree() == 112 and len(v.intervals()) == 6
    assert int(v.LC()) % 47 and not int(v(36)) % 47

    def val(q, j=0, h=1):
        v = [0] * (q.degrees()[h] + 1)
        for m, c in integer(q).terms():
            v[m[h]] += int(c) * 36 ** m[0] * (j ** m[1] if h == 2 else 1)
        return fl.nmod_poly([w % 47 for w in v], 47)

    ax = [val(q) for q in T]
    assert all(v.degree() == q.degrees()[1] for q, v in zip(T, ax))
    assert gcds(ax) == fl.nmod_poly([36, 1], 47)
    yy = [val(q, 11, 2) for q in H]
    assert all(v.degree() == q.degrees()[2] for q, v in zip(H, yy))
    assert gcds(yy) == fl.nmod_poly([1], 47)
    print("Degree 112, six real roots: reduction (r,k)=(36,11) at 47, unit gcd in l.")


def ordinary(c):
    H, W, X, K, d = interpolate(c)
    print("Branch", c, "degrees", [tuple(map(int, q.degrees()[:3])) for q in H])
    if c == 3:
        h = gcds([H[0].resultant(q, "k") for q in H[1:]])
        assert sat(h, W).is_constant()
        print("Double node excluded.")
        return
    T = [sf(sat(grid(H[1], H[i]), W)) for i in [0, 2, 4]]
    cm = gcds(T)
    print("First degrees", [tuple(map(int, q.degrees()[:2])) for q in T])
    A = [h / cm for h in T]
    p1 = r * (3 * r - 1) * k**2 - r + 3
    p2 = r**2 * (r - 3) * k + 3 * r - 1
    p3 = (
        r * (r - 3) * (r + 1) ** 2 * k**2
        - 2 * r**2 * (3 * r**3 + 5 * r**2 + r - 1) * k
        + 9 * r**6
        - 42 * r**5
        + 88 * r**4
        - 109 * r**3
        + 82 * r**2
        - 45 * r
        + 9
    )
    if c == 1:
        curves = [(p1, [s2]), (p2, [s2, s9]), (p3, [s5, s9, s4])]
        cm0 = r * r - r + 1
    else:
        curves = [(k + 1, [s4]), (r**2 * (r - 3) + (3 * r - 1) * k, [s4]), (p2, [s4])]
        cm0 = one
    assert (cm / (cm0 * prod(p for p, _ in curves))).is_constant()
    for p, targets in curves:
        exceptional(p, H, W, c, targets)
    aa, bb = [second(A[0], q) for q in A[1:]]
    print("Second degrees", aa.degree(), bb.degree())
    got = real_candidates(sat(flpoly(aa.gcd(bb)), W))
    if c == 1:
        assert len(got) == 3
        mod47(next(q for q in got if q.degrees()[0] == 112), A, H)
        got = [q for q in got if q.degrees()[0] < 112]
        targets = [ac, ae]
    else:
        targets = [bc, q2]
    assert {univar(q).monic() for q in got} == {univar(q).monic() for q in targets}
    for p in targets:
        lift(p, A, H, W, c)
    print("After lifting, one cubic branch remains:", targets[0])


for case in [3, 2, 1]:
    ordinary(case)
