"""Conics through vertex 3. Exact elimination and reconstruction over cubic fields."""

import limit
import sympy as s
from itertools import combinations

r, v, u, a, b, d = s.symbols("r v u a b d")
w = -u - v
z = [u, v, w]
M = [
    z[j] * z[k] * ((1 - 3 * r) * z[j] + r * (r - 3) * z[k])
    for i in range(3)
    for j, k in [((i + 1) % 3, (i + 2) % 3)]
]
T = [x**2 for x in M]
U = [
    r * (r + 1) * z[j] ** 2 + 4 * r * z[j] * z[k] + (r + 1) * z[k] ** 2
    for i in range(3)
    for j, k in [((i + 1) % 3, (i + 2) % 3)]
]


def mat(i):
    node = ([1, -r, -1 / r], [-1 / r, 1, -r], [-r, -1 / r, 1])[i]
    A, B, C = T
    c = [node[0] ** 2, node[1] ** 2, node[0] * node[2], node[1] * node[2]]
    D = [A * A, B * B, A * C, B * C]
    L = [
        s.cancel((p - k * A * B / (node[0] * node[1])) / (w**2 * U[i]))
        for p, k in zip(D, c)
    ]
    L = s.Matrix([[s.expand(p.subs(u, 1)).coeff(v, j) for p in L] for j in range(9)])
    f = s.factor(L[7, 0] / (2 * L[8, 0]))
    g = s.factor(L[1, 1] / (2 * L[0, 1]))
    assert all(
        s.cancel(L[7, j] - 2 * f * L[8, j]) == 0
        and s.cancel(L[1, j] - 2 * g * L[0, j]) == 0
        for j in range(4)
    )
    assert all(L[8, j] == 0 for j in [1, 2, 3]) and all(L[0, j] == 0 for j in [0, 2, 3])
    for c in [L[8, 0], L[0, 1], f, g, *L]:
        num, den = s.cancel(c).as_numer_denom()
        assert safe(den)
        if c in [L[8, 0], L[0, 1]]:
            assert safe(num)
    G = a * v**4 + a * f * v**3 + d * v**2 + b * g * v + b
    V = s.Matrix([s.expand(G**2).coeff(v, l) for l in range(9)])
    return L, V


import flint as fl
from itertools import combinations_with_replacement


def det(M):
    return M.det(method="domain-ge")


def equations(i):
    pivot = [0, 8, 2, 3]
    L, V = mat(i)
    for z0 in [3, s.Rational(1, 3)]:
        L0 = L.subs(r, z0)
        V0 = V.subs(r, z0)
        rows = list(L0.T.rref()[1])
        assert rows == [0, 2, 4, 6 if z0 == 3 else 5]
        C = L0[rows, :].inv() * V0[rows, :]
        eq = [s.expand(y.subs(b, 1)) for y in L0 * C - V0]
        assert list(s.groebner(eq, a, d, order="lex")) == [1]
        print("Special", z0, rows, "unit ideal")
    expected_minor = (
        2
        * (r - 3)
        * (3 * r - 1)
        / r
        * (
            -((r - 1) ** 12) * (r + 1) ** 11
            if i == 0
            else (r - 1) ** 14 * (r + 1) ** 10
        )
    )
    assert s.cancel(det(L[pivot, :]) - expected_minor) == 0
    assert safe(det(L[pivot, :]), True)
    Q = L.row_join(V)
    print("minor", s.factor(det(L[pivot, :])), flush=True)
    out = []
    for j in range(2, 7):
        if j in pivot:
            continue
        E = s.factor(det(Q[pivot + [j], :]))
        num, den = s.cancel(E).as_numer_denom()
        c0, E = s.Poly(num, a, b, d).primitive()
        assert safe(den, True) and safe(c0, True), (s.factor(den), s.factor(c0))
        E = E.as_expr()
        print("Row", j, "degree in r", s.degree(E, r))
        out.append(E)
    assert [s.degree(z, r) for z in out] == ([12, 13, 12] if i == 0 else [12, 10, 9])
    return out, L, V


def t(deg):
    return [s.prod(z) for z in combinations_with_replacement((a, b, d), deg)]


def matrix(out, k=4):
    monos = t(k)
    return s.Matrix(
        [
            [s.Poly(z, a, b, d).coeff_monomial(m) for m in monos]
            for z in [p * g for g in out for p in t(k - 2)]
        ]
    )


def minors(M, expected):
    n = M.cols
    R = fl.fmpz_poly
    rows = [
        [R(list(map(int, s.Poly(q, r, domain=s.ZZ).all_coeffs()[::-1]))) for q in line]
        for line in M.tolist()
    ]

    h = R([])
    degrees = []
    # Bareiss elimination over ZZ[r]. Row swaps affect only a unit.
    for omit in [(10, 14, 16), (0, 12, 13), (1, 2, 16), (1, 7, 15)]:
        m = [row[:] for ix, row in enumerate(rows) if ix not in omit]
        v = R([1])
        for j in range(n - 1):
            d = next(i for i in range(j, n) if m[i][j])
            m[j], m[d] = m[d], m[j]
            for i in range(j + 1, n):
                for k2 in range(j + 1, n):
                    m[i][k2] = (m[i][k2] * m[j][j] - m[i][j] * m[j][k2]) / v
            v = m[j][j]
        h = h.gcd(m[-1][-1])
        degrees.append(h.degree())
        print("Omit", omit, "gcd degree", h.degree())
    assert degrees == (
        [173, 151, 150, 146]
        if s.expand(expected - F * G) == 0
        else [154, 130, 130, 126]
    )
    common = sum(int(x) * r**j for j, x in enumerate(h.coeffs()))
    q = s.div(common, expected, r)
    assert q[1] == 0 and safe(q[0], True), s.factor(common)
    print("Residual", s.factor(expected))


from sympy.polys.rings import ring
from functools import reduce
from math import prod

F = 5 * r**3 + r**2 + 7 * r + 3
G = 15 * r**3 - 29 * r**2 + 37 * r - 7
H = 3 * r**3 + 7 * r**2 + r + 5


def elim(A, n):
    m = len(A)
    piv = []
    for i in range(n):
        k = len(piv)
        if k >= m:
            break
        cand = next((j for j in range(k, m) if A[j][i]), None)
        if cand is None:
            continue
        piv.append(i)
        A[k], A[cand] = A[cand], A[k]
        t = A[k][i]
        A[k] = [x / t for x in A[k]]
        for j in range(m):
            if k != j and A[j][i]:
                p = A[j][i]
                A[j] = [x - p * y for x, y in zip(A[j], A[k])]
    return piv


def test(i, Fo, out, L, V, expected):
    assert s.Poly(Fo, r).is_irreducible
    (lo, hi), multiplicity = s.Poly(Fo, r).intervals(eps=s.Rational(1, 10**30))[0]
    assert s.Poly(Fo, r).count_roots(-s.oo, s.oo) == 1 and multiplicity == 1
    t0 = s.Symbol("t")
    T0 = (
        2401 * t0**3 - 24500 * t0**2 - 6712 * t0 - 484
        if Fo == G
        else 5041 * t0**3 + 940 * t0**2 + 8 * t0 - 4
    )
    assert s.Poly(T0, t0).is_irreducible
    assert s.resultant(
        Fo, t0 * (r**2 - 6 * r + 1) ** 2 - (r**2 - 1) ** 2, r
    ) == s.expand(4096 * T0)
    assert s.discriminant(Fo, r) == (-840448 if Fo == G else -11008)
    K = s.QQ.alg_field_from_poly(s.Poly(Fo, r))
    h = K.unit

    def sub(q):
        return sum((K.convert(y) * h**j for (j,), y in s.Poly(q, r).terms()), K.zero)

    def ev(q):
        u, v = q.as_numer_denom()
        return sub(u) / sub(v)

    def rep(z):
        return s.Poly.from_list(z.to_list() or [0], r).as_expr()

    M = matrix(out)
    B = [[ev(x) for x in line] for line in M.tolist()]
    I = elim(B, 15)
    print("m, cubic, rank, pivot columns", i + 1, Fo, len(I), I)
    assert len(I) == 14
    j = next(j for j in range(15) if j not in I)
    sol = [-B[I.index(k)][j] if k in I else K.one for k in range(15)]
    mo = t(4)

    def val(m):
        return sol[mo.index(m)]

    assert val(b**4)
    a1 = val(a * b**3) / val(b**4)
    d1 = val(d * b**3) / val(b**4)
    print("ad", rep(a1), rep(d1))
    assert a1
    V = V.subs({a: rep(a1), b: 1, d: rep(d1)})
    B = [[ev(x) for x in line] for line in L.row_join(V).tolist()]
    assert elim(B, 5) == [0, 1, 2, 3]
    A, C, D, E = [B[i][4] for i in range(4)]
    node = [[K.one, -h, -K.one / h], [], [-h, -K.one / h, K.one]][i]
    u, v, w = node
    J = -(A * u * u + C * v * v + D * u * w + E * v * w) / (u * v)
    print("coeff", [rep(y / C) for y in (A, C, D, E, J)])
    T, x = ring("x", K)
    f = D * x + E
    g = -A * x * x - J * x - C
    assert g.gcd(f).degree() == 0 and g.degree() == 2
    X = [g - f, x * f - g, 1 - x]
    print(
        "disc",
        [
            rep(
                z.get((1,), K.zero) ** 2 - 4 * z.get((0,), K.zero) * z.get((2,), K.zero)
            )
            for z in X[:2]
        ],
    )
    S = [X[0] ** 2 * x, X[1] ** 2, X[2] ** 2 * f * g]
    A = h**2 - 1
    B = h**2 - 6 * h + 1
    U = prod(X)
    E0 = 2 * A * sum(S) + B * U
    P = B * E0 + A * A * U
    Cs = [2 * A * y + A * sum(S) + B * U for y in S]
    N = [T.one] * 3
    N[i] = x - u / v
    W = [Cs[j].exquo(N[j - 1] * N[j - 2]) for j in range(3)]
    print("deg", [(z.degree()) for z in X + W])
    assert (
        prod(X + W).degree() == 18
        and prod(X + W).gcd(prod(X + W).diff(x)).degree() == 0
    )
    J = (P * P - 64 * A**3 * E0 * x * f * g).exquo(N[i] ** 2)
    k0 = P[(0,)] / N[i][(0,)]
    assert k0 and J.degree() == 8
    k = T(k0)
    for j in range(1, 5):
        k += x**j * ((J.get((j,), K.zero) - (k * k).get((j,), K.zero)) / (2 * k0))
    assert k * k == J
    Ps = [W[j - 1] * W[j - 2] * N[j] for j in range(3)]
    for sg in (1, -1):
        H = U * k * sg
        ff = [(sum(Ps) - 2 * z + H) / 2 for z in Ps] + [H, T.zero]

        order = [1, 3, 0, 2, 4] if i == 0 else [2, 0, 1, 3, 4]
        fs = [ff[j] for j in order]

        def gcd(fs):
            return reduce(lambda a, b: a.gcd(b), fs).monic()

        splits = [
            gcd(
                [
                    fs[j] - fs[k2]
                    for j, k2 in combinations(range(5), 2)
                    if (j in pair) == (k2 in pair)
                ]
            )
            for z in [1, 2]
            for pair in combinations(range(5), z)
        ]
        word = "".join(str(z.degree()) for z in splits)
        valid = sg == (-1 if i == 0 else 1)
        assert (
            word
            == (
                {0: "000002122320222", 2: "000002232122220"}
                if valid
                else {0: "000002122220232", 2: "000002223122220"}
            )[i]
        )
        products = [(p - q) * (q - z) * (z - p) for p, q, z in combinations(fs, 3)]
        assert (
            gcd(fs) == T.one
            and len(products) == 10
            and all(products)
            and max(p.degree() for p in products) == 27
        )
        D = gcd(products)
        assert (
            D.degree() == 18
            and D == prod(splits) == prod(X + W).monic()
            and D.gcd(D.diff(x)).degree() == 0
        )
        mask = 0
        for j, z in enumerate(q for q in splits if q.degree() >= 2):
            p, q, m, n = [z.get((l,), K.zero) for l in range(4)]
            delta = (
                q * q - 4 * p * m
                if z.degree() == 2
                else m * m * q * q
                - 4 * n * q**3
                - 4 * m**3 * p
                - 27 * n * n * p * p
                + 18 * n * m * q * p
            )
            rem = s.Poly(rep(delta), r, domain=s.QQ)
            assert rem and rem.count_roots(lo, hi) == 0 and rem.eval(lo) != 0
            if rem.eval(lo) < 0:
                mask |= 1 << j
        if valid:
            assert mask == expected
        print("sign, profile, mask, rho", sg, word, mask, 18 - 2 * mask.bit_count())


def safe(q, extra=False):
    num, den = s.cancel(q).as_numer_denom()
    for l in [num, den]:
        assert l != 0
        for p, _ in s.factor_list(l, r)[1]:
            if p in ([r, r - 1, r + 1] + ([r - 3, 3 * r - 1] if extra else [])):
                continue
            if s.Poly(p, r).count_roots(-s.oo, s.oo):
                return False
    return True


def contact():
    t, k, z, aa, bb, cc = s.symbols("t k z aa bb cc")
    T3 = [s.expand(y.subs({r: 3, v: 1, u: t}) / 64) for y in T]
    X, Y, Z = T3
    R0 = s.cancel((aa * X**2 + bb * X * Y + cc * Y**2 - Y * Z) / (cc * (1 + t) ** 4))
    R1 = t**4 * (1 + t) ** 4 + bb / cc * t**2 * (1 + t) ** 2 + aa / cc - t**6 / cc
    assert s.cancel(R0 - R1) == 0
    diff = s.expand(R1 - (t**4 + 2 * t**3 + k * t**2 + z) ** 2)
    assert diff.coeff(t, 5) == 4 - 4 * k and diff.coeff(t, 6).subs(k, 1) == -1 / cc
    print("Contact excluded by coefficients 5 and 6")


if __name__ == "__main__":
    assert s.expand(H - r**3 * F.subs(r, 1 / r)) == 0
    contact()
    for i, polys in [(0, [(F, 1), (G, 0)]), (2, [(F, 38), (H, 133)])]:
        print("m =", i + 1)
        out, L, V = equations(i)
        minors(matrix(out), prod(q for q, _ in polys))
        for q, mask in polys:
            test(i, q, out, L, V, mask)
    print("PASS")
