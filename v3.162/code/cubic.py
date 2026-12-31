"""Cubic images for 000003222222120 and 000002232210222. All polynomial tests use rational arithmetic."""

import limit
import sympy as s
from sympy.polys.matrices import DomainMatrix
from itertools import product

r, u, x, y, z, m, n, p = s.symbols("r u x y z m n p")
t = (3 - r) / (1 - 3 * r)
a = 1 - 3 * r
b = r * (r - 3)
A = r**2 - 1
B = r**2 - 6 * r + 1
xyz = x, y, z
uvw = u, s.Integer(1), -1 - u
cyc = [(i, (i + 1) % 3, (i + 2) % 3) for i in range(3)]
mon = [
    x * x * y,
    x * x * z,
    x * y * y,
    x * z * z,
    y * y * z,
    y * z * z,
    x * y * z,
    z**3,
]


def node(i, h):
    return tuple([1, -h, -1 / h][(j - i) % 3] for j in range(3))


def ev(f, pt):
    return f.xreplace(dict(zip(xyz, pt)))


def row(i, h, d=None):
    raw = [s.together(ev(s.diff(M, d) if d else M, node(i, h))) for M in mon]
    den = s.lcm([a.as_numer_denom()[1] for a in raw])
    return [s.cancel(c * den) for c in raw]


def safe(f):
    # Check nonvanishing on the entire real parameter domain.
    num, den = s.cancel(f).as_numer_denom()
    for g in [num, den]:
        assert g != 0
        for h, _ in s.factor_list(g)[1]:
            f0 = s.Poly(h, r)
            assert f0.count_roots() == 0 or (
                f0.degree() == 1
                and s.cancel(-f0.nth(0) / f0.nth(1)) in [-1, 0, s.Rational(1, 3), 1, 3]
            )


def null(rows):
    M = DomainMatrix.from_Matrix(s.Matrix(rows))
    k = len(rows)
    safe(M.extract(range(k), range(k)).det().as_expr())
    N = (
        M.to_field()
        .nullspace(divide_last=True)
        .clear_denoms(convert=True)[1]
        .to_Matrix()
    )
    ans = []
    for col in N.tolist():
        h = s.gcd_list(col)
        ans.append([s.cancel(h0 / h) for h0 in col])
    return ans


def disc(L):
    a, b, c, d, e, f, g, h = L
    A, B, C, D = a + c, b + e + g, d + f, h
    J = (
        B * B * C * C
        - 4 * A * C**3
        - 4 * B**3 * D
        - 27 * A * A * D * D
        + 18 * A * B * C * D
    )
    return [
        (c + d + g) ** 2 - 4 * (a + b) * (e + f + h),
        (a + f + g) ** 2 - 4 * (c + e) * (b + d + h),
        J,
    ]


def poly(f):
    return s.Poly(f, u, r, domain=s.ZZ)


nu = [s.expand((uvw[j] * uvw[k] * (a * uvw[j] + b * uvw[k])) ** 2) for i, j, k in cyc]
U = {}
for i, j, k in cyc:
    for h in (r, t):
        d = s.gcd(
            *[
                s.together(c).as_numer_denom()[0]
                for c in (nu[i] * h + nu[j], nu[i] + h * nu[k])
            ]
        )
        g = poly(s.cancel(d / (r + 1 if h == r else r - 1)))
        assert g.degree() == 2
        safe(s.discriminant(g.as_expr(), u))
        for j0 in [0, 1, 2]:
            safe(s.resultant(g.as_expr(), nu[j0], u))
        U[i, h] = g
for i, j, k in cyc:
    assert (
        s.expand(
            U[i, r].as_expr()
            - (
                r * (r + 1) * uvw[j] ** 2
                + 4 * r * uvw[j] * uvw[k]
                + (r + 1) * uvw[k] ** 2
            )
        )
        == 0
    )


# The normalized sextic.
def sextic(X):
    l = [X[k] - X[j] for i, j, k in cyc]
    S = [X[i] * l[i] ** 2 for i in range(3)]
    E = 2 * poly(A) * sum(S) + poly(B) * s.prod(l)
    P = poly(B) * E + poly(A) ** 2 * s.prod(l)
    return P**2 - 64 * poly(A) ** 3 * E * s.prod(X)


assert sextic(list(map(poly, nu))).is_zero
assert (
    s.factor(
        s.gcd(nu[0] - nu[1], nu[1] - nu[2]) ** 2
        - ((r - 1) * (r + 1) * (u * u + u + 1)) ** 2
    )
    == 0
)
points = [node(i, h) for i in range(3) for h in (r, t)] + [(1, 1, 1)]
for i, pt in enumerate(points):
    for prev in points[:i]:
        safe(sum(c**2 for c in s.Matrix(pt).cross(s.Matrix(prev))))
print("Sextic parametrization and distinct node pairs verified.")
monnu = [poly(ev(q, nu)) for q in mon]


def basis(h):
    rows = [row(1, r), row(1, t), row(2, r)]
    divisor = poly(u * u) * U[1, r] * U[1, t] * U[2, r]
    if h is None:
        rows += [row(0, r), row(0, t)]
        divisor *= U[0, r] * U[0, t]
    else:
        rows += [row(0, h), row(0, h, y), row(0, h, z)]
        divisor *= U[0, h] ** 2
    L = null(rows)
    C = []
    for w in L:
        L0 = sum(poly(k) * v for k, v in zip(w, monnu))
        Q = L0.exquo(divisor)
        assert Q.degree() <= 4
        C.append([s.Poly(Q.as_expr(), u).nth(i) for i in range(5)])
    R = null(C)
    d = len(L)
    assert d == (3 if h is None else 2)
    safe(s.Matrix(R)[:, d:].det(method="domain-ge"))
    W = s.Matrix([1, 2 * m, m**2 + 2 * n, 2 * m * n, n**2])
    G = s.Matrix(R) * W
    return s.Matrix(L), s.Matrix(C)[:, :d], list(G)


L, C, G = basis(None)
# Homogenize in the square root's constant coefficient and set it to zero.
# The two resulting binary quadratics have no common projective root.
top = [s.Poly(g.subs({m: p*m, n: p*n}), p).nth(2) for g in G]
assert s.expand(top[0] + 2*(3*r-1)*m*((r-1)*m-(r+1)*n)) == 0
assert s.expand(top[1] + (r-1)**2*m**2 - r*(r+1)*n**2) == 0
elim = s.resultant(*[g.subs(n, 1) for g in top], m)
assert s.expand(elim + 4*r*(r**2-1)**2*(3*r-1)**2) == 0
safe(elim)
safe(top[1].subs({m: 1, n: 0}))
print("Distinct nodes: zero constant term of the square root excluded.")
for g in G:
    print(s.factor(g))
q0 = (1 - 3 * r) * m**2 + (2 * r**2 + 6 * r - 4) * m - 3 * r**2 + 3
q1 = (3 * r**2 - 4 * r + 1) * m**2 + (-4 * r**2 + 12 * r) * m - 4 * r - 4
safe(s.cancel(s.resultant(*G, n) / (q0 * q1)))
for q in (q0, q1):
    safe(s.discriminant(q, m))
    safe(s.Poly(q, m).LC())
    d = s.diff(G[0], n)
    safe(s.resultant(q, d, m))
    v = s.Matrix([d, 2 * m * d, m * m * d - 2 * G[0].subs(n, 0)])
    D = v.T * C.adjugate() * L
    den = s.gcd_list([s.expand(z0) for z0 in D])
    safe(s.resultant(q, den, m)) if den.has(m) else safe(den)
    D = [s.cancel(z0 / den) for z0 in D]
    for delta in disc(D):
        a0 = s.Poly(s.expand(delta), m, r)
        b0 = s.Poly(q, m, r)
        disc_res = a0.resultant(b0).as_expr()
        safe(disc_res)
        for r0 in [-2, s.Rational(-1, 2), s.Rational(1, 4), s.Rational(1, 2), 2, 4]:
            for root in s.solve(q.subs(r, r0), m):
                assert s.simplify(delta.subs({r: r0, m: root})).is_positive
    print("Distinct nodes, all three line discriminants positive for", q)
for h in [r, t]:
    L, C, G = basis(h)
    f = s.resultant(*[s.resultant(G[0], z0, n) for z0 in G[1:]], m)
    R = 21 * r**3 - 41 * r**2 + 47 * r - 19
    safe(s.cancel(f / R))
    H = s.groebner(G + [R], m, n, r, domain=s.QQ)
    assert [z0.LM().exponents for z0 in H.polys] == [(1, 0, 0), (0, 1, 0), (0, 0, 3)]
    a0 = -H[0].subs(m, 0)
    D = [s.rem(s.expand(c), R, r) for c in (s.Matrix([[1, 2 * a0]]) * C.adjugate() * L)]
    assert s.Poly(R, r).count_roots() == 1
    lo, hi = s.Rational(65026455041764634956, 10**20), s.Rational(
        65026455041764634957, 10**20
    )
    assert s.Poly(R, r).count_roots(lo, hi) == 1
    for delta in disc(D):
        g = s.Poly(s.rem(delta, R, r), r)
        assert g.eval(lo) > 0 and g.count_roots(lo, hi) == 0
    print("Double node", h, "all three line discriminants positive.")

# Shift the prescribed linear N from 3 to 2.
from itertools import combinations


def shifted(ii, h):
    rows = [row(1, r)]
    divisor = poly(u * u) * U[1, r]
    for i in [0, 2]:
        if ii != i:
            rows += [row(i, r), row(i, t)]
            divisor *= U[i, r] * U[i, t]
        else:
            rows += [
                row(i, h),
                row(i, h, xyz[(i + 1) % 3]),
                row(i, h, xyz[(i + 2) % 3]),
            ]
            divisor *= U[i, h] ** 2
    if h is None:
        # Choose a pivot working on the full real domain.
        for perm in [(0, 1, 2, 3, 5)]:
            G0 = DomainMatrix.from_Matrix(s.Matrix(rows)[:, perm]).det().as_expr()
            if not G0:
                continue
            try:
                safe(G0)
            except AssertionError:
                continue
            break
        else:
            raise AssertionError("No global pivot")
        print("Pivot columns", perm)
        P = list(perm) + [i for i in range(8) if i not in perm]
        L = [
            [a[P.index(i)] for i in range(8)]
            for a in null([[a[i] for i in P] for a in rows])
        ]
    else:
        L = null(rows)
    C = []
    for l in L:
        W = sum(poly(k) * v for k, v in zip(l, monnu)).exquo(divisor)
        assert W.degree() <= 4
        C.append([s.Poly(W.as_expr(), u).nth(i) for i in range(5)])
    return s.Matrix(L), s.Matrix(C)


# A solution of the original linear equations annihilates every polynomial
# relation below because the columns span at each allowed r.
Z = s.symbols("Z")
V = s.Matrix([Z**2, 2 * Z * m, m**2 + 2 * Z * n, 2 * m * n, n**2])
L, C = shifted(-1, None)


# First relation is formed explicitly below.
def relations(C, R):
    assert (C * s.Matrix(R).T).applyfunc(s.expand) == s.zeros(C.rows, len(R))
    return [s.expand(H) for H in s.Matrix(R) * V]


R0 = [
    [r, -(r + 1) / 2, 1, (r - 3) / 2, 2 - r],
    [-r * r - 3 * r, r + 1, r - 1, 0, r * r - 4 * r + 1],
]
# (m-n-Z)(m+n*r-2n-rZ) expands with Zn coefficient 2.
G = relations(C, R0)
assert s.expand(G[0] - (m - n - Z) * (m + n * r - 2 * n - r * Z)) == 0
for alpha in [n + 1, r + (2 - r) * n]:
    q = s.expand(G[1].subs({Z: 1, m: alpha}))
    safe(s.Poly(q, n).LC())
    assert (
        s.expand(s.discriminant(q, n) - 4 * (r**4 - 3 * r**3 + 8 * r**2 - 3 * r + 1))
        == 0
    )
    safe(s.discriminant(q, n))
    C0 = C[:, :3]
    col = s.Matrix([1, 2 * alpha, alpha**2 + 2 * n])
    vec = col.T * C0.adjugate() * L
    vec = [s.rem(s.expand(z0), q, n) for z0 in vec]
    den = C0.det(method="domain-ge")
    vec = [s.cancel(z0 / den) for z0 in vec]
    d = s.lcm([c.as_numer_denom()[1] for c in vec])
    safe(d)
    vec = [s.cancel(z0 * d) for z0 in vec]
    # Confirm the restriction identically, including at vanishing pivots.
    RR = sum(poly0.as_expr() * c for poly0, c in zip(monnu, vec))
    target = (
        d
        * (1 + alpha * u + n * u**2) ** 2
        * u**2
        * s.prod(U[i, h].as_expr() for i, h in [(0, r), (0, t), (1, r), (2, r), (2, t)])
    )
    assert s.rem(s.expand(RR - target), q, n) == 0
    for delta in disc(vec)[:2]:
        safe(s.Poly(s.expand(delta), n, r).resultant(s.Poly(q, n, r)).as_expr())
        for r0 in [-2, s.Rational(-1, 2), s.Rational(1, 4), s.Rational(1, 2), 2, 4]:
            for root in s.solve(q.subs(r, r0), n):
                assert s.simplify(delta.subs({r: r0, n: root})).is_positive
    print("Shifted nodes, two positive quadratic discriminants for m =", alpha)
for i, h in [(0, r), (2, t)]:
    L, C = shifted(i, h)
    rel = null(C.tolist())
    g = [H.subs(Z, 1) for H in relations(C, rel)]
    safe(s.resultant(*[s.resultant(g[0], k, n) for k in g[1:]], m))
    print("Shifted repeated point excluded", i + 1, h)
for i, h in [(0, t), (2, r)]:
    L, C = shifted(i, h)
    rel = [
        [3 - r, r - 1, 0, 0, 0],
        [3 - r, 0, 3 * r - 1, 4, r - 19],
        [-(r**2) + 2 * r + 3, 0, 3 * r**2 + 2 * r - 1, 0, r**2 - 14 * r + 1],
    ]
    G = relations(C, rel)
    safe(s.resultant(*[k.subs({Z: 0, n: 1}) for k in G[1:]], m))
    safe(s.resultant(*[s.resultant(G[0], k, m).subs(Z, 1) for k in G[1:]], n))
    print("Shifted repeated point excluded", i + 1, h)
# Normalize the contact parameter to -1 by exchanging indices 1 and 2.
nu3 = [s.expand(c.subs(r, 3) / 64) for c in nu]
U3 = [U[i, r].as_expr().subs(r, 3) for i in range(3)]
for i in range(3):
    assert s.discriminant(U3[i], u) != 0
    for d0 in [nu3[i] * 3 + nu3[(i + 1) % 3], nu3[i] + 3 * nu3[(i + 2) % 3]]:
        assert s.rem(d0, U3[i], u) == 0
assert all(s.rem(nu3[i] - nu3[0], u * u + u + 1, u) == 0 for i in [1, 2])
extra = s.symbols("q")
for sig in [(2, 2, 1), (2, 1, 2), (1, 2, 2)]:
    for c2, c3 in product([0, 1], repeat=2):
        k = [sig[0], sig[1] - c2, sig[2] - c3]
        if k.count(2) > 1:
            continue
        rows = [row(i, r) for i in range(3) if k[i]]
        for i in range(3):
            if k[i] == 2:
                rows += [row(i, r, xyz[(i + 1) % 3]), row(i, r, xyz[(i + 2) % 3])]
        if c2:
            rows.append([int(M == x * x * y) for M in mon])
        if c3:
            rows.append([int(M == y * y * z) for M in mon])
        mat = s.Matrix(rows).subs(r, 3)
        basis = mat.nullspace()
        assert len(basis) == (3 if k == [1, 1, 1] else 2)
        assert basis[-1][-1] == 1 and all(v[-1] == 0 for v in basis[:-1])
        vec = basis[-1] + p * basis[0]
        if len(basis) == 3:
            vec += extra * basis[1]
        D = sum(q * M for q, M in zip(vec, mon))
        common = s.gcd_list([sum(q * M for q, M in zip(col, mon)) for col in basis])
        if s.Poly(common, x, y, z).total_degree() > 0:
            print("Contacts", sig, c2, c3, "fixed component", s.factor(common))
            continue
        assert c2 == c3 == 1
        if sig == (2, 2, 1):
            check = [
                0,
                3 * p - s.Rational(53, 9),
                -s.Rational(1, 9),
                9 * p - s.Rational(79, 3),
                0,
                3 * p - 6,
                p,
                1,
            ]
        else:
            assert sig == (1, 2, 2)
            check = [
                0,
                p - 3,
                (p - 3 * extra) / 26,
                (75 * p + 9 * extra) / 26 - s.Rational(26, 3),
                0,
                p,
                extra,
                1,
            ]
        assert all(not s.expand(a - b) for a, b in zip(vec, check, strict=True))
        divisor = u ** (2 + 2 * c2) * s.prod(U3[i] ** k[i] for i in range(3))
        quartic = s.cancel(ev(D, nu3) / divisor)
        assert s.Poly(quartic, u).degree() <= 4
        equations = s.Poly(quartic - (m + n * u + x * u**2) ** 2, u).all_coeffs()
        G = s.groebner(equations, m, n, x, p, extra, domain=s.QQ)
        if sig == (2, 2, 1):
            assert list(G) == [1]
            print("Contacts", sig, c2, c3, "unit ideal")
        else:
            assert k == [1, 1, 1]
            assert (
                G.reduce(p - s.Rational(287, 96))[1]
                == G.reduce(extra - s.Rational(35, 96))[1]
                == 0
            )
            Ds = D.subs({p: s.Rational(287, 96), extra: s.Rational(35, 96)})
            assert s.discriminant(s.discriminant(Ds.subs(z, 1), x), y) != 0
            assert disc(vec.subs({p: s.Rational(287, 96), extra: s.Rational(35, 96)}))[
                :2
            ] == [s.Rational(7, 16), s.Rational(175, 16)]
            print("Contacts", sig, c2, c3, "positive discriminants 7/16, 175/16")
