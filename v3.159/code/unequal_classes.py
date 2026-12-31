"""Contact equations, exact reconstruction and root counts for 000002122322220."""

import limit
import sympy as s

x, a, b, c, d = s.symbols("x a b c d")
p = a * x * x + b * x
q = c * x * x + d * x + 1
D = s.solve([(3 * q + p).subs(x, s.Rational(1, 9)), (q - 9 * p).subs(x, -3)], (c, d))
q = q.subs(D)
z = q - p
X1 = x * p - q
X2 = 1 - x
X = X1 * X2 * z
S = [X1**2, X2**2 * p * q, z**2 * x]
E = 2 * sum(S) + X
P = E + X
N = x * (9 * x - 1) * (x + 3)
J = s.Poly(s.cancel((P * P - 64 * E * x * p * q) / N**2), x)
k3 = s.expand(P).coeff(x, 6) / 9
assert s.expand(k3 * k3 - J.nth(6)) == 0
k2 = s.cancel(J.nth(5) / (2 * k3))
k1 = s.cancel((J.nth(4) - k2 * k2) / (2 * k3))
k0 = s.cancel((J.nth(3) - 2 * k2 * k1) / (2 * k3))
H = [
    s.cancel(i).as_numer_denom()[0]
    for i in [
        k0 * k0 - J.nth(0),
        2 * k0 * k1 - J.nth(1),
        2 * k0 * k2 + k1 * k1 - J.nth(2),
    ]
]

G = s.groebner(H + [a * c - 1], c, b, a, order="lex", domain=s.QQ)
assert [g.as_expr() for g in G.polys] == [c + s.Rational(1, 9), b + 26, a + 9]
print("Finite contact: a=-9, b=-26.")

x, a, b, c, d = s.symbols("x a b c d")
p = a * x * x + b * x + c
q = d * x + 1
D = s.solve([(3 * q + p).subs(x, s.Rational(1, 9)), (q - 9 * p).subs(x, -3)], (b, d))
q = q.subs(D)
p = p.subs(D)
z = q - p
X1 = x * p - q
X2 = 1 - x
X = X1 * X2 * z
S = [X1**2, X2**2 * p * q, z**2 * x]
E = 2 * sum(S) + X
P = E + X
N = (9 * x - 1) * (x + 3)
J = s.Poly(s.cancel((P * P - 64 * E * x * p * q) / N**2), x)
k3 = s.expand(P).coeff(x, 0) / 3
assert s.expand(k3 * k3 - J.nth(0)) == 0
k2 = s.cancel(J.nth(1) / (2 * k3))
k1 = s.cancel((J.nth(2) - k2 * k2) / (2 * k3))
k0 = s.cancel((J.nth(3) - 2 * k2 * k1) / (2 * k3))
H = [
    s.cancel(i).as_numer_denom()[0]
    for i in [
        k0 * k0 - J.nth(6),
        2 * k0 * k1 - J.nth(5),
        2 * k0 * k2 + k1 * k1 - J.nth(4),
    ]
]

G = s.groebner(H + [a * c * b - 1], b, c, a, order="lex", domain=s.QQ)
assert [g.as_expr() for g in G.polys] == [s.S.One]
print("Contact at infinity: unit ideal.")
import sympy as s
from sympy.polys.rings import ring
from functools import reduce
from itertools import combinations
from math import prod

u = s.Symbol("r")
F = s.Poly(21 * u**3 - 41 * u**2 + 47 * u - 19, u)


def test(contact):
    K = s.QQ if contact else s.QQ.alg_field_from_poly(F)
    T, x = ring("x", K)
    if contact:
        p = -9 * x * x - 26 * x
        q = -3 * x * x + x * K(1, 3) + 1
        A = B = K.one
        N = [x, 9 * x - 1, x + 3]
    else:
        r = K.unit
        A = r * r - 1
        B = r * r - 6 * r + 1
        a = (-11655 * r * r + 15174 * r - 16219) / 8
        b = (21254415 * r * r - 27670966 * r + 29581307) / 104576
        U = x * r + 1
        V = x - r * r
        W = x * (3 - r) + (1 - 3 * r)
        N = [W, V, U]
        # solve the two equations in the paper
        from unequal import simple

        hh, dd, _ = simple(2)

        def ev(f):
            return sum(
                T(
                    K.convert(s.Rational(str(v)))
                    * r ** int(j)
                    * a ** int(k)
                    * b ** int(l)
                )
                * x ** int(d)
                for (j, k, l, d), v in f.terms()
            )

        p, q = map(ev, dd[:2])
    z = q - p
    X = [x * p - q, 1 - x, z]
    U = prod(X)
    S = [X[0] ** 2, X[1] ** 2 * p * q, z**2 * x]
    E = sum(S) * (2 * A) + U * B
    P = E * B + U * A**2
    C = [(2 * g + sum(S)) * A + U * B for g in S]
    W = [C[i].exquo(N[i - 1] * N[i - 2]) for i in range(3)]
    assert prod(X + W).gcd(prod(X + W).diff(x)).degree() == 0
    J = (P**2 - E * x * p * q * (64 * A**3)).exquo(prod(N) ** 2)
    k3 = P[(6,)] / prod(N)[(3,)]
    assert k3
    k2 = J[(5,)] / (2 * k3)
    k1 = (J[(4,)] - k2**2) / (2 * k3)
    k0 = (J[(3,)] - 2 * k2 * k1) / (2 * k3)
    root = x**3 * k3 + x**2 * k2 + x * k1 + k0
    assert root * root == J
    Y = [W[i - 1] * W[i - 2] * N[i] for i in range(3)]
    for sg in [1, -1]:
        H = U * root * sg
        fs = [(sum(Y) - 2 * f + H).exquo(T(2)) for f in Y] + [H, T.zero]
        gcd = lambda seq: reduce(lambda a, b: a.gcd(b), seq).monic()
        assert gcd(fs).degree() == 0
        triples = [(m - n) * (m - o) * (n - o) for m, n, o in combinations(fs, 3)]
        assert (
            len(triples) == 10
            and all(triples)
            and max(t.degree() for t in triples) == 27
        )
        assert gcd(triples) == prod(X + W).monic() and gcd(triples).degree() == 18
        assert 5 * H**2 - 5 * sum(y * y for y in Y) + 6 * sum(
            y * z for y, z in combinations(Y, 2)
        ) == prod(W) * U * (8 * B)
        assert all(fs[i] * (fs[i] - H) == prod(W) * S[i] * (2 * A) for i in range(3))
        if not contact:
            theta = A**2 / B**2
            assert 5041 * theta**3 + 940 * theta**2 + 8 * theta - 4 == K.zero
            assert s.Poly(5041 * u**3 + 940 * u**2 + 8 * u - 4, u).is_irreducible
        profile = ""
        signs = []
        for pair in [(i,) for i in range(5)] + list(combinations(range(5), 2)):
            h = gcd(
                [
                    fs[i] - fs[j]
                    for i, j in combinations(range(5), 2)
                    if (i in pair) == (j in pair)
                ]
            )
            profile += str(h.degree())
            if h.degree() < 2:
                continue
            z0, z1, z2, z3 = [h.get((i,), K.zero) for i in range(4)]
            disc = (
                z1**2 - 4 * z2 * z0
                if h.degree() == 2
                else z2**2 * z1**2
                - 4 * z3 * z1**3
                - 4 * z2**3 * z0
                - 27 * z3**2 * z0**2
                + 18 * z3 * z2 * z1 * z0
            )
            if contact:
                signs.append(int(s.sign(s.Rational(disc))))
            else:
                g = s.Poly.from_list(disc.to_list(), u, domain=s.QQ)
                (((lo, hi), order),) = F.intervals(eps=s.Rational(1, 10**40))
                assert order == 1 and g.count_roots(lo, hi) == 0
                signs.append(int(s.sign(g.eval(lo))))
        assert profile == "000002122322220" and len(signs) == 8 and all(signs)
        mask = sum(1 << i for i, v in enumerate(signs) if v < 0)
        assert mask == (
            (156 if sg == 1 else 106) if contact else (128 if sg == 1 else 64)
        )
        print(
            profile,
            "rational" if contact else "cubic",
            sg,
            "mask",
            mask,
            "rho",
            18 - 2 * mask.bit_count(),
        )


test(True)
test(False)
