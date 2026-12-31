import limit
import sympy as S

v, X, d = S.symbols("v X d")
t = v - 1
q = v * (v - 2)
f = (d * (1 + d) * X + S.Rational(1, 2)) / (X * (1 + d * X))
s = 1 - (1 + d) * v + f * v * v
k = 4 * f * d * v + 2 / X


def red(a):
    n, b = S.cancel(a).as_numer_denom()
    return S.cancel(S.rem(n, S.together(s).as_numer_denom()[0], v) / b)


def ev(a, val):
    return S.factor(a.subs(v, val))


def divlin(a, c):
    return S.cancel((a - ev(a, c) * s / ev(s, c)) / (v - c))


R0 = divlin(divlin(-q, 1), X)
R = S.cancel(R0 + (-X * ev(k, X) - ev(R0, X)) * s / ev(s, X))
B = (v - X) * R
p = S.cancel((t * B + q) / s)
T = red(3 * p * (v - 2) - 4 * B * v * (1 + d * v))
e1, e2 = [S.factor(z) for z in S.Poly(T.as_numer_denom()[0], v).all_coeffs()]
res = S.resultant(e1, e2, d)
M = X**5 - 5 * X**4 + 12 * X**3 - 18 * X**2 + 9 * X + 9
assert S.expand(res + 2**70 * 27 * X**57 * (X - 2) ** 17 * (X + 1) * M) == 0
assert S.Poly(M, X, modulus=5).is_irreducible
assert sorted(z.degree() for z, n in S.Poly(M, X, modulus=13).factor_list()[1]) == [
    2,
    3,
]
assert S.Poly(M, X).count_roots(-S.oo, S.oo) == 1 and M.subs(X, -1) < 0 < M.subs(X, 0)
assert S.cancel(k * v * (v - X) - 2 * (v - 2) - 4 * s * (1 + d * v)) == 0
print(S.factor(res))
bad = X * (X - 2) * (1 + d * X) * f * ev(s, 1) * ev(s, X)
bad = (
    S.prod(S.cancel(bad).as_numer_denom())
    * X
    * (1 + d * X)
    * S.together(f).as_numer_denom()[0]
)
for m, exp in S.factor_list(res, X)[1]:
    if m in [X, X - 2]:
        continue
    K = S.QQ.alg_field_from_poly(S.Poly(m, X), alias="a")
    a = K.unit

    def pol(expr, var):
        return S.Poly(expr, var, X, domain=S.QQ)

    def cv(expr, var):
        out = S.Poly(0, var, domain=K)
        for (i, j), z in pol(expr, var).terms():
            out += S.Poly.from_dict({(i,): a**j * K.convert(z)}, var, domain=K)
        return out

    g = cv(e1, d).gcd(cv(e2, d))
    h = g.gcd(cv(bad, d) ** g.degree())
    print(m, "degrees", g.degree(), h.degree(), S.Poly(m, X).count_roots(-S.oo, S.oo))
    if g.degree() > h.degree():
        print("remaining", g.exquo(h))
    if g.degree() == h.degree():
        assert m == X + 1
        assert S.Poly(
            S.gcd(e1.subs(X, -1), e2.subs(X, -1)), d
        ).monic().as_expr() == d - S.Rational(1, 2)
        continue
    assert g.degree() == 1
    from sympy.polys.rings import ring

    ringV, u = ring("u", K)
    D = -g.rep.to_list()[-1]
    one = K.one
    assert D == (-a * a + 2 * a - 3) / 6
    F = (D * (1 + D) * a + one / 2) / (a * (1 + D * a))
    ss = 1 - u * (1 + D) + u**2 * F
    kk = u * (4 * F * D) + 2 * one / a
    qq = u * (u - 2)

    def div(A, c):
        return (A - ss * (A.evaluate(u, c) / ss.evaluate(u, c))).exquo(u - c)

    rr = div(div(-qq, one), a)
    rr += ss * ((-a * kk.evaluate(u, a) - rr.evaluate(u, a)) / ss.evaluate(u, a))
    bb = (u - a) * rr
    aa = (u - 1) * bb + qq
    pp = aa.exquo(ss)
    cc, ee = bb - qq, bb + qq
    jj = (cc * kk - 2 * rr * (u - 2)).exquo(ss)
    factors = {
        "1": pp,
        "34": ss,
        "3": u - a,
        "14": rr,
        "45": cc,
        "24": ee,
        "25": jj,
        "12": u - 2,
        "15": u,
    }
    print("degrees", [(i, r.degree()) for i, r in factors.items()])
    prod = ringV.one
    for i, r in factors.items():
        for j, y in factors.items():
            if i < j:
                assert r.gcd(y).degree() == 0
        prod *= r
    assert prod.degree() == 17 and all(
        r.degree()
        == int(
            dict(
                zip(["1", "34", "3", "14", "45", "24", "25", "12", "15"], "221233211")
            )[i]
        )
        for i, r in factors.items()
    )
    from itertools import combinations

    xx = bb * (bb + (u - 1) * qq)
    yy = qq * aa
    zz = aa * bb
    H = pp * rr * ee * (u - 2) + jj * yy
    forms = [jj * xx, H + jj * zz, jj * yy, ringV.zero, H]
    values = [
        (forms[i] - forms[j]) * (forms[j] - forms[l]) * (forms[l] - forms[i])
        for i, j, l in combinations(range(5), 3)
    ]
    from functools import reduce

    assert len(values) == 10 and all(values)
    assert max(z.degree() for z in forms) == 9 and max(z.degree() for z in values) == 26
    assert reduce(lambda x, y: x.gcd(y), forms).degree() == 0
    assert reduce(lambda x, y: x.gcd(y), values).monic() == prod.monic()
    assert [z.coeff(u**9) != K.zero for z in forms] == [
        False,
        True,
        False,
        False,
        False,
    ]
    print(
        "max degrees", max(z.degree() for z in forms), max(z.degree() for z in values)
    )
    print(
        "gcd",
        reduce(lambda x, y: x.gcd(y), forms).degree(),
        reduce(lambda x, y: x.gcd(y), values).monic() == prod.monic(),
    )
    for i, r in factors.items():
        for j, l in combinations(range(5), 2):
            if (str(j + 1) in i) == (str(l + 1) in i):
                assert not (forms[j] - forms[l]) % r, (i, j, l)
        if r.degree() > 1:
            disc = r.discriminant()
            coeff = disc.to_list()
            assert len(coeff) == 5
            sign = 1 if i in ["34", "25"] else -1
            assert all(c * sign * (-1) ** j > 0 for j, c in enumerate(coeff))
            # Keep the log identical for the Python and FLINT rational backends.
            print(i, [S.QQ.to_sympy(c) for c in coeff], sign)
    print(
        "extra",
        S.factor(T.as_numer_denom()[1]),
        S.factor(e1.subs(X, -1)),
        S.factor(e2.subs(X, -1)),
    )
    print("gcd at -1", S.gcd(e1.subs(X, -1), e2.subs(X, -1)))
    print("bidegrees", [(S.degree(r, X), S.degree(r, d)) for r in [e1, e2]])
    for name, r in [("s", ss), ("R", rr), ("p", pp), ("J", jj)]:
        print(name, [[S.QQ.to_sympy(c) for c in r[(i,)].to_list()] for i in range(2, -1, -1)])

    # Recover the exact integer matrices printed in the source.
    import re
    from pathlib import Path

    src = (Path(__file__).resolve().parents[1] / "paper.tex").read_text()
    raw = re.findall(r"\\begin\{smallmatrix\}(.*?)\\end\{smallmatrix\}", src)
    assert len(raw) == 4
    for poly, scale, entry in zip([ss, rr, pp, jj], [72, 54, 27, 27], raw):
        for power, row in zip([2, 1, 0], entry.split(r"\\")):
            coeff = (poly[(power,)] * scale).to_list()
            assert [0] * (5 - len(coeff)) + coeff == list(map(int, row.split("&")))
    print("60 matrix entries recovered.")
assert (
    S.expand(
        T.as_numer_denom()[1]
        - (2 * X * d**2 + 2 * X * d + 1) ** 2 * (2 * X**2 * d**2 - 2 * X * d**2 - 1)
    )
    == 0
)
