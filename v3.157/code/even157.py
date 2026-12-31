"""Reciprocal specialization over Q and real-root certificates.
The source variable is x. Substitution k=l imposes reciprocity.
Every calculation including the sign tests uses exact rational arithmetic.
"""

import limit
from collections import Counter
from itertools import combinations
from functools import reduce

records = Counter()
survivors = []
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
    P = B * E + A * A * U
    J = (P**2 - 64 * A**3 * E * prod(f + g)) / (x**2 * (x - 1) ** 2)
    assert J.degrees()[3] == 6
    return f, g, X, P, J


def pseudo(f, g):
    m = g.degrees()[1]
    assert m >= 0
    while f.degrees()[1] >= m:
        n = f.degrees()[1]
        f = coef(g, 1, m) * f - coef(f, 1, n) * k ** (n - m) * g
    return f


def gcdmod(a, b, p):
    a, b = a % p, b % p
    while b:
        a, b = b, pseudo(a, b) % p
    return a


def reciprocal(same, X, J):
    X = [p.compose(r, k, k, x) for p in X]
    J = J.compose(r, k, k, x)
    w = (base if not same else r * A * B) * prod(
        p.resultant(X[i - 1], "x") for i, p in enumerate(X)
    )
    h = [coef(J, 3, i) for i in range(7)]
    assert h == h[::-1]
    a, b, c = h[6], h[5], h[4] - 3 * h[6]
    for t in (2, -2):
        F0 = J.subs({"x": t // 2})
        G0 = (b + t * a) ** 2 - 4 * a * (c + t * b + t * t * a)
        F, G = sat(F0, w), sat(G0, w)
        for p, _ in sorted(F.factor()[1], key=lambda p: str(p[0])):
            res = sat(p.resultant(G, "k"), (base if not same else r * A * B))
            for u, _ in sorted(res.factor()[1], key=lambda p: str(p[0])):
                T = sp.Symbol("r")
                pol = sp.Poly(str(u).replace("^", "**"), T)
                bounds = pol.intervals(eps=sp.Rational(1, 10**75))
                if not bounds:
                    continue
                v = gcdmod(p, G, u)
                assert v.degrees()[1] == 1
                m, n = -coef(v, 1, 0), coef(v, 1, 1)

                def uni(z):
                    return fl.fmpq_poly(
                        [fl.fmpq(str(coef(z, 0, j))) for j in range(z.degrees()[0] + 1)]
                    )

                um = uni(u)
                g0, inv, _ = uni(n % u).xgcd(um)
                assert g0 == 1
                k0 = uni(m % u) * inv % um
                if not k0:
                    continue
                ki = sum(r**j * d for j, d in enumerate(k0.coeffs()))
                assert p.compose(r, ki, ki, x) % u == G.compose(r, ki, ki, x) % u == 0
                for interval, _ in bounds:
                    proof(same, t, u, k0, ki, interval)


def proof(same, t, u, k0, ki, interval):
    f, g, X, P, J = model(same)
    f, g, X = [[p.compose(r, ki, ki, x) % u for p in vec] for vec in (f, g, X)]
    S = [(p**2 * a * b) % u for p, a, b in zip(X, f, g)]
    ax = prod(X)
    C = [(A * (2 * s + sum(S)) + B * ax) % u for s in S]
    W = [C[0] / (x - 1), C[1] / x, C[2] / (x * (x - 1))]
    lo, hi = interval

    def sign(z):
        z = z % u
        if not z:
            return 0
        a = b = sp.Rational(0)
        for j in range(z.degrees()[0], -1, -1):
            h = sp.Rational(str(coef(z, 0, j)))
            row = [a * lo, a * hi, b * lo, b * hi]
            a, b = min(row) + h, max(row) + h
        assert a * b > 0
        return 1 if a > 0 else -1

    # Divide these integer separators by 100.
    grid = [
        -20000,
        -3000,
        -2000,
        -1500,
        -1000,
        -500,
        -300,
        -200,
        -100,
        -50,
        -25,
        -10,
        -6,
        -2,
        0,
        3,
        4,
        5,
        6,
        10,
        20,
        50,
        100,
        200,
        300,
        500,
        1000,
        1500,
        2000,
        2300,
        2500,
        3000,
        4000,
        4500,
        6000,
    ]
    assert all(h.degrees()[3] == j for h, j in zip(X + W, [2] * 3 + [4] * 3))
    counts = []
    for h in X + W:
        signs = [sign(h.subs({"x": fl.fmpq(t, 100)})) for t in grid]
        signs = [s for s in signs if s]
        counts.append(sum(a != b for a, b in zip(signs, signs[1:])))
    collision = [
        (i, j)
        for i, h in enumerate(X + W)
        for j, v in enumerate((X + W)[:i])
        if not h.resultant(v, "x") % u
    ]
    degree = int(u.degrees()[0])
    # Separators on the rational grid give lower bounds even at collisions.
    records[same, t, degree, bool(collision)] += 1
    if collision:
        assert sum(counts) >= 12 and any(i >= 3 and j >= 3 for i, j in collision)
        print(
            "equal" if same else "mixed",
            t,
            u,
            "k",
            ki,
            "discarded, W collision",
            collision,
            "root lower bounds",
            counts,
        )
        return
    assert t == -2 and not same and degree == 3
    assert counts in ([0, 2, 0, 4, 4, 4], [2, 2, 2, 4, 4, 4])
    assert all(
        sign(h.discriminant("x")) == (-1 if not n else 1) for h, n in zip(X, counts)
    )
    print("mixed", t, u, "k", ki, "real roots", counts)

    def field_poly(z):
        return fl.fmpq_poly(
            [fl.fmpq(str(coef(z, 0, j))) for j in range(z.degrees()[0] + 1)]
        )

    def remainder(a, b):
        # Make the divisor monic over Q[r]/(u). Its remainder is unchanged.
        m = b.degrees()[3]
        gm, iv, _ = field_poly(coef(b, 3, m)).xgcd(field_poly(u))
        assert gm == 1
        b = (b * sum(r**j * d for j, d in enumerate(iv.coeffs()))) % u
        while a and a.degrees()[3] >= m:
            i = a.degrees()[3]
            a = (a - coef(a, 3, i) * x ** (i - m) * b) % u
        return a

    def gcdx(a, b):
        a, b = a % u, b % u
        while b:
            a, b = b, remainder(a, b)
        return a

    def sturm(h):
        seq = [h, h.derivative("x")]
        while seq[-1].degrees()[3] > 0:
            p = -remainder(seq[-2], seq[-1])
            assert p
            seq.append(p)

        def variations(side):
            signs = []
            for p in seq:
                d = p.degrees()[3]
                signs.append(sign(coef(p, 3, d)) * side**d)
            return sum(a != b for a, b in zip(signs, signs[1:]))

        return variations(-1) - variations(1)

    assert [sturm(h) for h in X + W] == counts
    J = J.compose(r, ki, ki, x) % u
    t0 = coef(J, 3, 6)
    t1 = coef(J, 3, 5) - 2 * t0
    K = (x + 1) * (2 * t0 * (x * x + 1) + t1 * x)
    assert not (K**2 - 4 * t0 * J) % u
    # Determine scale of K by evaluating on the root of f1.
    a = -f[0].subs({"x": 0})
    b = f[0].derivative("x")

    def atv(h, n):
        return sum(coef(h, 3, j) * a**j * b ** (n - j) for j in range(n + 1)) % u

    num = atv(P.compose(r, ki, ki, x) % u, 6)
    den = atv(K * x * (x - 1), 6)
    assert b and a and (a - b) % u and atv(K, 3)
    assert not (den - b * a * (a - b) * atv(K, 3)) % u
    print("Sturm counts agree. Linear coefficient of f1, N(xi), K(xi) nonzero.")
    assert num and den and not (num**2 * (4 * t0) - den**2) % u
    H = (num * ax * K) % u
    ng = [x, x - 1, one]
    Pu = [(den * W[i - 2] * W[i - 1] * ng[i]) % u for i in range(3)]
    yz = [
        (gcdx(y, h + H).degrees()[3], gcdx(y, h - H).degrees()[3])
        for y, h in zip(W, Pu)
    ]
    print("SPLIT", yz)
    assert all(d == (2, 2) for d in yz)
    forms = [(Pu[i - 1] + Pu[i - 2] - Pu[i] + H) % u for i in range(3)] + [
        (2 * H) % u,
        R.constant(0),
    ]
    assert max(p.degrees()[3] for p in forms) == 9
    assert reduce(gcdx, forms).degrees()[3] == 0
    triples = [((a - b) * (b - d) * (d - a)) % u for a, b, d in combinations(forms, 3)]
    assert all(triples) and max(p.degrees()[3] for p in triples) == 27
    D = (ax * prod(W)) % u
    assert D.degrees()[3] == 18 and gcdx(D, D.derivative("x")).degrees()[3] == 0
    assert reduce(gcdx, triples).degrees()[3] == 18
    assert all(gcdx(D, p).degrees()[3] == 18 for p in triples)
    sy = sum([(2 * forms[i] - forms[3]) for i in range(3)])
    Q = (
        sy**2
        - 2 * sum([(2 * forms[i] - forms[3]) ** 2 for i in range(3)])
        + 5 * forms[3] ** 2
    ) % u
    d = [(4 * h * (h - forms[3])) % u for h in forms[:3]]
    delta = (2 * sum(p * p for p in d) - sum(d) ** 2) % u
    assert Q and not (B**2 * delta - A**2 * Q**2) % u
    assert (A**2 % u).derivative("r") * (B**2 % u) != (B**2 % u).derivative(
        "r"
    ) * (A**2 % u)
    detX = sum(
        coef(X[i], 3, 0)
        * (
            coef(X[i - 2], 3, 1) * coef(X[i - 1], 3, 2)
            - coef(X[i - 1], 3, 1) * coef(X[i - 2], 3, 2)
        )
        for i in range(3)
    )
    assert detX % u
    for i, h in enumerate(X):
        assert gcdx(h, forms[i]).degrees()[3] == 2
        assert gcdx(h, forms[3]).degrees()[3] == 2
        assert gcdx(h, forms[(i + 1) % 3] - forms[(i + 2) % 3]).degrees()[3] == 2
    for i, w in enumerate(W):
        assert gcdx(w, Pu[i]).degrees()[3] == 0
        for j in range(3):
            if i != j:
                assert gcdx(w, Pu[j]).degrees()[3] == 4
    print(
        "Square, primitive tuple, 10 products, 18 simple roots, rank 3, cubic invariant verified."
    )
    survivors.append((u, ki, sum(counts)))


for same in (True, False):
    f, g, X, P, J = model(same)
    reciprocal(same, X, J)

assert records == Counter(
    {
        (True, -2, 3, True): 2,
        (False, 2, 7, True): 2,
        (False, -2, 3, True): 2,
        (False, -2, 3, False): 4,
    }
)
for h, j, n in [
    (9 * r**3 - 77 * r**2 + 11 * r - 31, (-117 * r * r + 1082 * r + 103) / 616, 14),
    (21 * r**3 - 41 * r**2 + 47 * r - 19, (57 * r * r - 2 * r - 19) / 56, 18),
]:
    assert any(not h % u and not (v - j) % u and m == n for u, v, m in survivors)
    rh = sum(coef(h, 0, i) * r ** (3 - i) for i in range(4))
    rj = sum(coef(j, 0, i) * r ** (2 - i) for i in range(3))
    inverse_k = (
        (31 * r**2 + 82 * r + 107) / 168
        if n == 14
        else (209 * r**2 - 178 * r + 133) / 24
    )
    assert not (inverse_k * rj - r**2) % rh
    assert any(
        not rh % u and not (v - inverse_k) % u and m == n
        for u, v, m in survivors
    )
    print("Reciprocal parameter and scale verified for rho", n)
print("10 real records, 6 excluded by collisions, 2 inverse pairs remain.")

# The invariant theta detects the minimum field separately for each tuple.
u, z = sp.symbols("u z")
for h, disc, minimal in [
    (
        9 * u**3 - 77 * u**2 + 11 * u - 31,
        -53788672,
        2401 * z**3 - 24500 * z**2 - 6712 * z - 484,
    ),
    (
        21 * u**3 - 41 * u**2 + 47 * u - 19,
        -704512,
        5041 * z**3 + 940 * z**2 + 8 * z - 4,
    ),
]:
    assert sp.Poly(h).is_irreducible and sp.discriminant(h, u) == disc
    assert sp.Poly(minimal).is_irreducible
    assert (
        sp.resultant(h, (u**2 - 1) ** 2 - z * (u**2 - 6 * u + 1) ** 2, u)
        == -262144 * minimal
    )
    print("Cubic discriminant", disc, "invariant polynomial", minimal)

# Verify the scale identity used after (29) independently of the interpolation.
# A_i = 2 F_i - H. In normalized rows the discriminant of S equals X^2.
s1, s2, s3, xx, aa, bb = sp.symbols("s1 s2 s3 xx aa bb")
ss = [s1, s2, s3]
e = sum(ss)
Cs = [aa * (2 * si + e) + bb * xx for si in ss]
Ms = [Cs[i - 1] * Cs[i - 2] for i in range(3)]
E0 = 2 * aa * e + bb * xx
lhs = (Ms[1] + Ms[2] - Ms[0]) ** 2 - 8 * aa * s1 * prod(Cs)
rhs = xx**2 * (bb * E0 + aa**2 * xx) ** 2 - 64 * aa**3 * E0 * prod(ss)
assert sp.rem(sp.expand(lhs - rhs), xx**2 - 2 * sum(si**2 for si in ss) + e**2, xx) == 0
print("Scale identity after (29) verified modulo Phi(S) - X^2.")
