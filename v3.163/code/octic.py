"""Classify profile 110002011322221 from the quartic in w.

In the elimination, t denotes z in the paper, the variables A,b,C,d
stand for alpha,beta,gamma,delta and X,T,L for U,V,ell.
In reconstruction Z is the source coordinate.
"""

import limit
from itertools import combinations
from functools import reduce
from math import prod, factorial, perm
import flint as F
import sympy as s

# Solve the linear equation. Check that solving does not drop a common factor.
h, t, b, a, c, x = s.symbols("h t b a c x")
L = 2 - t + h * (t - 1)
B = (2 * L + t - 2) / L
a1 = (h * b * B - t) / (h - 1)
c1 = (t - a1) / 2
D = s.factor((1 - h) * b + L * (1 - 1 / h) + a1 * (t - 2) + c1 * (t - 1))
coefficients = s.Poly(s.fraction(D)[0], b).all_coeffs()
assert len(coefficients) == 2 and s.gcd(*coefficients) == 1
b1 = s.factor(s.solve(D, b)[0])
a2 = s.factor(a1.subs(b, b1))
c2 = s.factor(c1.subs(b, b1))
A, C, b, d = (a2, c2, b1, h * b1)
X = s.factor(b * L)
T = s.factor(b + L + A * (t - 2))
K0 = b * d
K1 = A * d + C * b
K2 = b + d + A * C
K3 = A + C


def num(q):
    return s.fraction(s.cancel(q))[0]


# Reduce both plus conditions by the quadratic in x.
G = x * x + T * x + X
U = s.factor(2 * K3 - 1 - K2 + 2 * T)
f1 = (2 * X - U * T) * x + K0 - U * X
V = s.factor(2 * K1 - K2 - K0 - X + T * T)
f2 = V * x + T * X - 2 * K0
p, q, r = [num(z) for z in (G, f1, f2)]
ctx = F.fmpq_mpoly_ctx.get(("x", "t", "h"))


def fp(e):
    return ctx.from_dict({k: F.fmpq(str(v)) for k, v in s.Poly(e, x, t, h).terms()})


def sp(e):
    return s.Poly.from_dict(
        {k: s.Rational(str(v)) for k, v in e.terms()}, (x, t, h)
    ).as_expr()


p, q, r = [fp(k) for k in (p, q, r)]

# Take the three pairwise resultants and retain only the allowed large factors.
L1 = []
for i, j in [(p, q), (p, r), (q, r)]:
    z = i.resultant(j, 0)
    allowed = fp(h * L * (h * (t - 1) + 1) * prod(s.fraction(b1)))
    assert all(
        (not allowed % f or (f.degrees()[1] > 3 and w == 1) for f, w in z.factor()[1])
    )
    assert sum((int(f.degrees()[1] > 3) for f, w in z.factor()[1])) == 1
    L1.append(max([f for f, w in z.factor()[1]], key=lambda z: z.degrees()[1]))
P, Q, R = L1
E = P.resultant(Q, 1).gcd(P.resultant(R, 1)).gcd(Q.resultant(R, 1))
assert [z.degrees()[1:] for z in L1] == [(13, 17), (13, 17), (11, 15)]
assert not fp(num(C)) % fp(h * (t - 1) + 1)
K2 = s.factor(K2)
K0 = s.factor(K0)

# The minus condition determines x directly.
x0 = -K2 / 2
M1 = fp(num(K2 * K2 - 4 * K0))
M2 = fp(num(x0 * x0 + T * x0 + X))
E6 = M1.resultant(M2, 1)


def basis(ff, vv):
    return list(s.groebner(ff, *vv, domain=s.QQ, order="lex"))


# Test the singular locus of the linear equation before dividing.
def singular():
    B0, z = s.symbols("b z")
    f = h**2 - h + 1
    assert basis([*s.fraction(b1), z * h * (h - 1) * L - 1], [z, t, h])[1:] == [
        t**2 - 3 * t + 2,
        f,
    ]
    a0, c0, b0, d0 = (a1, c1, B0, h * B0)
    X0 = b0 * L
    T0 = b0 + L + a0 * (t - 2)
    k0 = b0 * d0
    k1 = a0 * d0 + c0 * b0
    k2 = b0 + d0 + a0 * c0
    k3 = a0 + c0
    for j in [1, 2]:

        def sub(e):
            return s.rem(num(e.subs(t, j)), f, h)

        for plus in [True, False]:
            eqs = [x * x + T0 * x + X0]
            eqs += (
                [
                    x * x * (2 * k3 - 1 - k2 - 2 * x) + k0,
                    x * (2 * k1 - k2 + x * x - k0) - 2 * k0,
                ]
                if plus
                else [x * x - k0, 2 * x + k2]
            )
            bs = basis(
                [f, *map(sub, eqs), z * sub(B0 * (1 - a0 - c0) * a0 * c0) - 1],
                [z, x, B0, h],
            )
            if j == 1 and plus:
                assert bs[1:] == [x - h + 1, B0 + 1, f]
                assert not s.rem((x * x + k0).subs({x: h - 1, B0: -1}), f, h)
            else:
                assert bs == [1]
    print("Singular linear equation verified. Only u=-1 remains, impossible.")


singular()


# Separate the irreducible factors and test the small ones by saturation.
def exceptions(E, plus):
    z = s.Symbol("z")
    bads = [s.fraction(s.factor(u))[0] for u in (A, C, b1, 1 - A - C, L)] + [
        s.fraction(b1)[1]
    ]
    large = []
    for f, n in E.factor()[1]:
        F0 = sp(f)
        if s.degree(F0, h) > 2:
            assert n == 1
            large.append(f)
            continue
        assert not s.rem(
            h
            * (h - 1)
            * (h + 1)
            * (h - 2)
            * (2 * h - 1)
            * (h * h - h + 1)
            * (h * h + h + 1)
            * (h * h - 4 * h + 1),
            F0,
            h,
        )
        if F0 in (h, h - 1):
            continue
        elems = list(map(sp, L1 if plus else [M1, M2])) + [F0]
        for bad in bads:
            bs = basis(elems + [z * bad - 1], [z, t, h])
            if bs == [1]:
                break
            assert (
                s.degree(bs[0], z) == 1
                and s.LC(bs[0], z) == 1
                and (not any((u.has(z) for u in bs[1:])))
            )
            elems = bs[1:]
        else:
            assert F0 == h * h - h + 1
            if plus:
                elems = basis(elems + [sp(p), sp(q), sp(r)], [x, t, h])
                assert elems == [
                    x - h * t + 4 * h - t,
                    -3 * h * t + 7 * h + t * t - 3 * t,
                    F0,
                ]
            else:
                assert elems == [-2 * h * t + 4 * h + t * t - 2 * t - 1, F0]
            xx = x if plus else x0
            dx = num(xx**2 + s.factor(2 * d - C * C) * xx + s.factor(d * d))
            assert s.groebner(elems, x, t, h, domain=s.QQ).reduce(dx)[1] == 0
    print("Small factors checked. The last lift has d(x)=0.")
    assert len(large) == 1
    return large[0]


P18 = exceptions(E, True)
P6 = exceptions(E6, False)


# Arithmetic in Q[h]/(M) with the two auxiliary variables.
def coeff(pol, i, k):
    return ctx.from_dict(
        {
            tuple((0 if j == i else n for j, n in enumerate(v))): z
            for v, z in pol.terms()
            if v[i] == k
        }
    )


def un(pol):
    assert pol.degrees()[:2] == (0, 0)
    return F.fmpq_poly([pol[0, 0, i] for i in range(pol.degrees()[2] + 1)])


def inv(pol):
    assert pol
    g0, u0, _ = un(pol).xgcd(un(M))
    assert g0 == 1
    return ctx.from_dict({(0, 0, i): v for i, v in enumerate(u0.coeffs())})


def monic(pol, i):
    return pol * inv(coeff(pol, i, pol.degrees()[i])) % M


def qr(a, b, i):
    a = a % M
    n = b.degrees()[i]
    assert coeff(b, i, n) == 1
    v = ctx.constant(0)
    while a and a.degrees()[i] >= n:
        u = a.degrees()[i]
        w = coeff(a, i, u) * ctx.gens()[i] ** (u - n)
        v += w
        a = (a - w * b) % M
    return (v, a)


def gcd(a, b, i):
    a, b = (a % M, b % M)
    while b:
        a, b = (b, qr(a, monic(b, i), i)[1])
    return monic(a, i)


def lift(e):
    a1, b2 = s.fraction(s.cancel(e))
    return ev(fp(a1)) * inv(ev(fp(b2))) % M


def ev(poly):
    return qr(qr(poly, W, 1)[1], U0, 0)[1]


Z, T0, H = ctx.gens()


# Primitive pseudo-remainders in z. All removed contents are units modulo M.
def primitive(a, b):
    while b.degrees()[1] > 1:
        deg = b.degrees()[1]
        while a and a.degrees()[1] >= deg:
            n = a.degrees()[1]
            a = a * coeff(b, 1, deg) - b * coeff(a, 1, n) * T0 ** (n - deg)
        w = coeff(a, 1, 0)
        for i in range(1, a.degrees()[1] + 1):
            w = w.gcd(coeff(a, 1, i))
        assert w % M
        a = a / w
        a /= a.leading_coefficient()
        a, b = (b, a)
    return monic(b % M, 1)


# Recover the split factors and the labelled tuple using exact divisions.
def reconstruct():
    g = (1 - A1 - C1) % M
    k0 = B1 * D1 % M
    k1 = (A1 * D1 + C1 * B1) % M
    k2 = (B1 + D1 + A1 * C1) % M
    u = k0 * inv(x1) ** 2 % M
    j = (T1 + x1) % M
    y = X1 * (1 - k1 * inv(k0)) * inv(g) % M
    a = Z - x1
    if plus:
        bplus = a**2 * (Z + u) % M
        bminus = (Z - 1) * (Z**2 + k2 * Z + k0) % M
    else:
        bplus = (
            Z**3 + (1 - 2 * x1 - 2 * (A1 + C1)) * Z**2 + (k0 - 2 * x1 - 2 * k1) * Z + k0
        ) % M
        bminus = (Z - 1) * a**2 % M
    b = (bplus + bminus) / (2 * Z)
    c = (bplus - bminus) / 2
    c0 = c * inv(g) % M
    n = (Z + u) * (Z**2 + k2 * Z + k0) % M if plus else bplus
    e = 2 * (Z + y)
    J = (Z + j) * inv(g) ** 2 % M
    S = (Z**2 + (2 * B1 - A1**2) * Z + B1**2) % M
    d = (Z**2 + (2 * D1 - C1**2) * Z + D1**2) % M
    assert (a**2 * n - Z * b**2 - d * S) % M == 0
    assert ((Z * b + c) * (Z * b - c) - (Z - 1) * a**2 * n) % M == 0
    assert (D1 - H * B1) % M == 0
    w = T0
    Kw = (w * w + A1 * w + B1) * (w * w + C1 * w + D1)
    assert (
        c.compose(w * w, T0, H) - w * b.compose(w * w, T0, H) - (1 - w) * Kw
    ) % M == 0
    assert (Z + j).degrees()[0] == 1 and j and y
    assert all((coeff(z, 0, z.degrees()[0]) == 1 for z in [a, b, c0, d, S, n]))
    assert not qr(g * c * e - 2 * (Z + j) * a * b, Z, 0)[1]
    assert not qr(g * c * e + 2 * (Z + j) * a * b, d, 0)[1]

    def exact(poly):
        u, v = qr(poly, S, 0)
        assert not v
        return u

    p = exact((Z + j) * b * c0 - a * n * e)
    q = exact((Z + j) * a * c0 - Z * b * e)
    r = exact((Z + j) * a * b - g * c * e)
    assert coeff(p, 0, 3) == -1 and coeff(q, 0, 2) == -1 and (coeff(r, 0, 2) == 1)
    AA, BB, CC = [v % M for v in (a * p, b * q, c0 * r)]
    assert (BB - AA - d * e) % M == 0 and (CC - AA - Z * d * e) % M == 0
    XX, YY, ZZ = [v % M for v in (CC * (AA + BB), BB * (AA + CC), AA * (BB + CC))]
    HH = (J * XX + p * q * c0 * e) % M
    assert (HH - J * YY - Z * p * b * r * e * inv(g) ** 2) % M == 0 and (
        HH - J * ZZ - a * q * r * e * n * inv(g) ** 2
    ) % M == 0
    ff = [HH, ctx.constant(0), J * ZZ % M, J * XX % M, J * YY % M]
    fac = dict(
        zip("1 45 23 34 25 35 24 12 2 15".split(), [J, a, p, b, q, c0, r, d, e, Z])
    )
    print(
        [(k, z.degrees()[0]) for k, z in fac.items()],
        [z.degrees()[0] for z in ff],
        flush=True,
    )
    return (ff, fac)


# Certify both branches, then isolate all real embeddings and their masks.
for plus, M, head, prime, root, expected in [
    (
        True,
        P18,
        [
            20736,
            -356544,
            2612272,
            -10676804,
            26697952,
            -40998380,
            31176205,
            15808498,
            -77531709,
            106421820,
        ],
        1033,
        284,
        [1, 1, 18, 34],
    ),
    (False, P6, [4, -16, 24, -33], 1009, 35, [0, 0]),
]:
    assert M == sum((v * H**i for i, v in enumerate(head + head[-2::-1])))
    print("Irreducible reciprocal degree", M.degrees()[2])
    if plus:
        W = primitive(P, Q)
        assert all((not qr(Y, W, 1)[1] for Y in (P, Q, R)))
        U0 = monic(qr(q, W, 1)[1], 0)
        assert U0.degrees()[0] == 1 and (not ev(r)) and (not ev(p))
        x1 = ev(Z)
    else:
        W = gcd(M1, M2, 1)
        U0 = Z
        x1 = -lift(K2) / 2
    assert W.degrees()[1] == 1
    A1, B1, C1, D1, X1, T1 = map(lift, [A, b, C, d, X, T])
    assert A1 and B1 and C1 and D1 and X1 and x1
    assert not (x1**2 + T1 * x1 + X1) % M
    ff, fac = reconstruct()
    tags = list("12345") + ["".join(z) for z in combinations("12345", 2)]
    word = "110002011322221"
    assert (
        (ff[3] - ff[2]) * (ff[3] + ff[2] - ff[4])
        - Z * (ff[4] - ff[2]) * (ff[4] + ff[2] - ff[3])
    ) % M == 0
    for tag, n in zip(tags, map(int, word)):
        ds = [
            ff[i] - ff[j]
            for i, j in combinations(range(5), 2)
            if (str(i + 1) in tag) == (str(j + 1) in tag)
        ]
        assert min((9 - v.degrees()[0] for v in ds)) == int(tag == "14")
        if tag in fac:
            m = monic(fac[tag], 0)
            assert n == m.degrees()[0] and all((not qr(v, m, 0)[1] for v in ds))
        else:
            assert n == int(tag == "14")

    def spec(e):
        p = F.nmod_poly([], prime)
        for (i, j, k), v in e.terms():
            assert not j
            p[i] = (
                int(p[i])
                + int(v.numerator)
                * pow(int(v.denominator), -1, prime)
                * pow(root, k, prime)
            ) % prime
        return p

    assert s.isprime(prime) and (not spec(M)) and spec(M.derivative(2))
    print("specialization", prime, root)
    f0 = list(map(spec, ff))
    assert reduce(lambda i, j: i.gcd(j), f0).degree() == 0
    assert all(
        (
            (i - j).degrees()[0] == (spec(i) - spec(j)).degree()
            for i, j in combinations(ff, 2)
        )
    )
    assert all((v.degrees()[0] == spec(v).degree() for v in fac.values()))
    ps = [(i - j) * (j - k) * (k - i) for i, j, k in combinations(f0, 3)]
    gg = reduce(lambda i, j: i.gcd(j), ps)
    print([i.degree() for i in ps], gg.degree(), gg.gcd(gg.derivative()).degree())
    assert (
        all(ps)
        and max((i.degree() for i in ps)) == 26
        and (gg.degree() == 17)
        and (gg.gcd(gg.derivative()).degree() == 0)
    )
    print("all 15 splits, max degree 26, squarefree degree 17+1")

    def disc(v):
        a, b, c, d = [coeff(v, 0, i) for i in range(3, -1, -1)]
        val = (
            b * b * c * c
            - 4 * a * c**3
            - 4 * b**3 * d
            - 27 * a * a * d * d
            + 18 * a * b * c * d
            if a
            else c * c - 4 * b * d
        )
        return s.Poly(sp(val % M), h)

    ds = [disc(fac[k]) for k, n in zip(tags, word) if n >= "2"]
    masks = []
    for (lo, hi), mu in s.Poly(sp(M), h).intervals(eps=s.Rational(1, 10**125)):
        assert mu == 1
        for poly in ds:
            bound = sum(
                (
                    abs(i * z) * max(1, abs(lo), abs(hi)) ** (i - 1)
                    for (i,), z in poly.terms()
                    if i
                )
            )
            assert abs(poly.eval(lo)) > bound * (hi - lo)
        masks.append(sum((1 << i for i, z in enumerate(ds) if z.eval(lo) < 0)))
    print("masks", masks, "rho", [18 - 2 * m.bit_count() for m in masks])
    assert masks == expected


# Galois groups on reciprocal pairs.
def modular_pattern(poly, prime):
    u = poly.set_modulus(prime)
    assert u.degree() == poly.degree() and u.is_sqf
    return sorted((v.degree() for v, e in u.factor_list()[1]))


def trace(poly, n):
    R = s.Poly(sp(poly), h, domain=s.ZZ)
    T = s.Poly(
        R.nth(n)
        + sum((R.nth(n + i) * 2 * s.chebyshevt(i, h / 2) for i in range(1, n + 1))),
        h,
        domain=s.ZZ,
    )
    assert s.cancel(h**n * T.as_expr().subs(h, h + 1 / h) - R.as_expr()) == 0
    return (R, T)


R18, T9 = trace(P18, 9)
R6, T3 = trace(P6, 3)
for R, T, prime, expected_pairs, expected_roots in [
    (R18, T9, 7, [9], [18]),
    (R18, T9, 5, [1, 8], [2, 16]),
    (R18, T9, 67, [2, 7], [2, 2, 14]),
    (R6, T3, 5, [3], [3, 3]),
    (R6, T3, 23, [1, 2], [1, 1, 2, 2]),
    (R6, T3, 17, [1, 1, 1], [1, 1, 2, 2]),
]:
    assert modular_pattern(T, prime) == expected_pairs
    assert modular_pattern(R, prime) == expected_roots
assert T3.discriminant() == 16 * 389 and s.isprime(389)
assert s.integer_nthroot(R6.discriminant(), 2)[1]
assert T9.discriminant() * R18.discriminant() % 389
for i in range(10):
    for j in range(4):
        index = 2**i * perm(9, i) * 2 ** min(j, 2) * perm(3, j)
        stabilizer = (
            2 ** (9 - i) * factorial(9 - i) * 2 ** max(0, 2 - j) * factorial(3 - j)
        )
        assert index * stabilizer == 2**11 * factorial(9) * factorial(3)
assert 2**2 * 9 * 8 * 2 * 3 == 1728
print("Reciprocal pair groups B9 and D3. Joint minimum for six real classes: 1728.")
assert s.isprime(43)
assert T9.discriminant() % 43 == 39 and R18.discriminant() % 43 == 30
assert T3.discriminant() % 43
assert 1728 * 3 == 5184
print(
    "The discriminants of the three sign characters are units at 43. Joint degree: 5184."
)
