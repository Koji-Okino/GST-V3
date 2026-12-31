"""The profile 200002222032102. Quartic classification in the split-45 coordinate."""

import limit
from functools import reduce
from itertools import combinations
from math import prod

import sympy as s
from sympy.polys.rings import ring

word = "200002222032102"
tags = list("12345") + ["".join(i) for i in combinations("12345", 2)]
weights = dict(zip(tags, map(int, word), strict=True))
for i, j, marks, left in [
    ("2", "5", "1 13 14 25 34", 0),
    ("3", "5", "1 12 14 24", 0),
    ("2", "4", "1 13 15 24", 0),
    ("3", "4", "1 12 15 25 34", 0),
    ("2", "3", "1 14 15 45", 1),
    ("4", "5", "1 12 13 45", 1),
    ("1", "3", "13 24 25 45", 0),
]:
    hit = {k for k in tags if weights[k] and (i in k) == (j in k)}
    assert hit == set(marks.split()) and sum(weights[k] for k in hit) + left == 9
print("Seven split products and all residual degrees verified.")

x, M, N, l, w, v = s.symbols("x M N l w v")
U = x - 1
L = l * U + w
mu = M * U + 1
nu = N * U + 1
b = L + mu * x
p = L - mu * x
c = x * L + nu
d = nu - x * L
R = nu + mu * x * x
G = nu - mu * x * x
D = 1 - w
Z = c * d - D * x * b
B = d * Z - 2 * D * L * x * G
for poly in [
    R - c + x * p,
    R - d - x * b,
    G - c + x * b,
    G - d - x * p,
    b * G - p * R - 2 * mu * d * x,
    b * R - p * G - 2 * mu * c * x,
    c * G - d * R - 2 * nu * p * x,
    c * R - d * G - 2 * nu * b * x,
    R**2 - G**2 - 4 * mu * nu * x**2,
]:
    assert s.expand(poly) == 0
assert Z.subs(x, 1).expand() == 0
der = s.diff(B, x).subs(x, 1)
f = -3 * M * w + M + 2 * N * w - 2 * N + l * w + l + w**2 - 5 * w + 2
assert s.expand(der - (w - 1) * f) == 0
N0 = s.solve(f, N)[0]


def num(poly):
    a, h = s.cancel(poly.subs(N, N0)).as_numer_denom()
    assert h in (s.expand(4 * (w - 1) ** 2), 4 * w - 4)
    return a


P = num(s.resultant(Z, L, x) / (l * w**2))
assert s.denom(s.cancel(s.resultant(Z, L, x).subs(N, N0) / (l * w**2))).subs(w, 0) != 0
assert s.cancel((P - 2 * l * s.diff(B, x, 2).subs(x, 1).subs(N, N0)).subs(w, 0)) == 0
r = s.prem(Z - 2 * D * x * L, p, x)
assert s.cancel(r - (-M) ** 3 * s.rem(Z - 2 * D * x * L, p, x)) == 0
eq = [P, num(r.coeff(x, 0)), num(r.coeff(x, 0) + r.coeff(x, 1))]
assert [s.Poly(e, M, l, w).total_degree() for e in eq] == [5, 7, 6]
for a in [0, s.Rational(1, 3), 3]:
    basis = s.groebner(
        [e.subs(w, a) for e in eq] + [v * M * l * (l - a) - 1], v, M, l, domain=s.QQ
    )
    assert list(basis) == [1]
print("Derivative, w=0 and three special fibers verified. Equation degrees 5, 7, 6.")


def strip(f, d):
    return (
        s.Poly(f, l, w, domain=s.QQ)
        .exquo(s.Poly(d, l, w, domain=s.QQ))
        .monic()
        .as_expr()
    )


# Leave one copy of l-1 in C3, even when l=1.
base = l**2 * (w + 1) * (3 * w - 1) ** 2 * (w - 1) ** 4
divisors = [
    base * (l - w) ** 2,
    base,
    base**2 * l**2 * w * (w - 1) ** 4 * (l - 1) ** 2 / (w + 1),
]
divisors[-1] = s.cancel(divisors[-1])
C1, C2, C3 = [
    strip(s.resultant(i, j, M), h)
    for (i, j), h in zip(combinations(eq, 2), divisors, strict=True)
]
assert s.expand(C3.subs(l, 1)) == 0
assert [s.Poly(z, l, w).total_degree() for z in [C1, C2, C3]] == [18, 15, 12]
A1 = w**4 - 6 * w**3 + 6 * w**2 - 6 * w + 1
A2 = 169 * w**4 - 428 * w**3 + 442 * w**2 - 216 * w + 41
res = [s.resultant(C2, z, l) for z in [C1, C3]]
target = w**12 * (w - 3) ** 2 * (w - 1) ** 27 * (w + 1) ** 7 * A1**2 * A2
assert (
    s.Poly(s.gcd(*res), w, domain=s.QQ).monic()
    == s.Poly(target, w, domain=s.QQ).monic()
)
print("Degrees 18, 15, 12. Final resultant degrees", *[s.degree(f, w) for f in res])
print("Gcd and two quartic factors verified.")


def gcd(*f):
    return reduce(lambda x, y: x.gcd(y), f).monic()


def check(factor):
    F = s.Poly(factor, w, domain=s.QQ)
    assert F.is_irreducible
    B0 = s.groebner([*eq, factor, v * l - 1], v, M, l, w, domain=s.QQ)
    assert len(B0) == 4 and B0[3] == F.monic().as_expr()
    for i, variable in enumerate([v, M, l]):
        assert (B0[i] - variable).free_symbols <= {w}
    K = s.QQ.alg_field_from_poly(F)
    n = K.unit

    def ev(f):
        p0, p1 = f.as_numer_denom()

        def elt(q):
            return sum(
                (
                    K.convert(c0) * n**i
                    for (i,), c0 in s.Poly(B0.reduce(s.expand(q))[1], w).terms()
                ),
                K.zero,
            )

        return elt(p0) / elt(p1)

    m, t, j = ev(M), ev(N0), ev(l)
    assert m * j * (j - n) * (n * n - 1) * (t - 1)
    RR, X = ring("x", K)
    U = X - 1
    mu = m * U + 1
    nu = t * U + 1
    L = j * U + n
    b, p = L + mu * X, L - mu * X
    c, d = nu + X * L, nu - X * L
    R, G = nu + mu * X * X, nu - mu * X * X
    q = X
    g = G.exquo(U)
    a = (c * d - (1 - n) * X * b).exquo(2 * (1 - n) * L * U)
    f3 = a * c * p * R
    f1 = f3 + b * R * g * q
    f2 = a * b * c * G
    f4 = 2 * nu * a * b * p * q
    forms = (f1, f2, f3, f4, RR.zero)
    assert [z.degree() for z in forms[:4]] == [9, 9, 9, 8]
    if factor == A1:
        assert gcd(*forms).degree() == 3
        print("First quartic: common factor degree 3.")
        return
    assert gcd(*forms) == RR.one
    assert f2 - f4 == a * b * d * R and f3 - f4 == a * d * p * G
    assert f2 - f3 == 2 * mu * a * c * d * q
    ts = [(i - j) * (j - k) * (k - i) for i, j, k in combinations(forms, 3)]
    E = gcd(*ts)
    assert len(ts) == 10 and all(ts) and max(z.degree() for z in ts) == 26
    assert E.degree() == 17 and gcd(E, E.diff(X)) == RR.one
    facs = dict(
        zip(
            "1 12 13 14 15 24 25 34 45".split(),
            [a, p, b, c, d, R, g, U, q],
            strict=True,
        )
    )
    assert prod(facs.values()).monic() == E
    for tag in tags:
        ds = [
            forms[i] - forms[j]
            for i, j in combinations(range(5), 2)
            if (str(i + 1) in tag) == (str(j + 1) in tag)
        ]
        fin = gcd(*ds)
        inf = min(9 - z.degree() for z in ds)
        assert (
            fin == facs.get(tag, RR.one).monic()
            and inf == int(tag == "45")
            and fin.degree() + inf == weights[tag]
        )
    print(word, "primitive, maximum degree 26, squarefree gcd 17 + 1.")

    def disc(f):
        v, w0, z, l = [f.get((i,), K.zero) for i in (3, 2, 1, 0)]
        value = (
            w0 * w0 * z * z
            - 4 * v * z * z * z
            - 4 * w0 * w0 * w0 * l
            - 27 * v * v * l * l
            + 18 * v * w0 * z * l
            if v
            else z * z - 4 * w0 * l
        )
        return s.Poly.from_list(value.to_list(), w, domain=s.QQ)

    ds = [disc(f) for f in [a, p, b, c, d, R, g]]
    roots = F.intervals(eps=s.Rational(1, 10**40))
    assert len(roots) == 2
    for (lo, hi), mult in roots:
        assert mult == 1 and all(f.count_roots(lo, hi) == 0 for f in ds)
        signs = [int(s.sign(f.eval(lo))) for f in ds]
        mask = sum(2**i for i, v in enumerate(signs) if v < 0)
        assert signs == [1, 1, 1, 1, 1, 1, -1] and mask == 64
        print("mask", mask, "signs", signs, "rho", 18 - 2 * mask.bit_count())


for factor in (A1, A2):
    check(factor)
for prime, pattern in [(5, [4]), (11, [1, 3])]:
    f = s.Poly(A2, w, modulus=prime)
    assert (
        f.degree() == 4
        and f.is_sqf
        and sorted(g.degree() for g, m in f.factor_list()[1]) == pattern
    )
assert s.discriminant(A2, w) == -(2**8) * 3**6 * 1187
print("Classes C 4, R 2, Q 0. Degree 4, S4, square class -1187.")
