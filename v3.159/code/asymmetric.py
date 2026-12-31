"""Profile 000000223221222. Four residual factors determine the square root."""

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
base = r * A * (r - 3) * (3 * r - 1)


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


def calc(same, c):
    f, g, X, P, J = model(same)
    d = [i for i in range(3) if i != c]
    U = prod(f[i] * g[i] for i in d)
    V = f[c] * g[c]
    w = rad(base * k * l * prod(p.resultant(q, "x") for p, q in zip(f, g)))
    H = base**3 * k**3 * l**3
    P *= H
    J *= H**2
    R = (
        coef(P, 3, 0) * (1 - x) / coef(U, 3, 0)
        + P.subs({"x": 1}) * x / U.subs({"x": 1})
        + coef(P, 3, 6) * (x * x - x) / coef(U, 3, 4)
    )
    K = (P - R * U) / (x * (x - 1))
    D = (K**2 - J) / U
    assert K.degrees()[3] <= 3 and D.degrees()[3] <= 2
    if same:
        assert sat(coef(D, 3, 0), w) == 46656 * (r * r - r + 1) ** 3
        print(
            "Equal ratios: constant coefficient after stripping",
            46656,
            "times (r^2-r+1)^3.",
        )
        return
    w *= (r * r - r + 1) * (7 * r * r - 2 * r + 7) * (3 * r * r - 2 * r + 3)
    h = [sat(coef(D, 3, i), w) for i in range(3)] + [sat(D.subs({"x": 1}), w)]
    w1 = prod(u for u, t in w.factor()[1] if u.degrees()[1] == 0)
    hs = [rad(sat(h[0].resultant(t, "k"), w1)) for t in h[1:]]
    b0 = base * (r * r - r + 1) * (7 * r * r - 2 * r + 7) * (3 * r * r - 2 * r + 3)

    def res(f, g):
        return prod(
            a.resultant(b, "l") for a, m in f.factor()[1] for b, n in g.factor()[1]
        )

    deg = tuple((a.degrees()[0], a.degrees()[2]) for a in hs)
    assert deg == (
        ((44, 15), (48, 14), (58, 18)) if c == 2 else ((32, 11), (47, 15), (48, 14))
    )
    first = res(hs[0], hs[1])
    second = res(hs[0], hs[2])
    raw = (first.degrees()[0], second.degrees()[0])
    assert raw == ((1249, 1550) if c == 2 else (979, 960))
    q = rad(sat(first.gcd(second), b0))
    print("Mixed, special row", c + 1, "bidegrees", deg, "resultant degrees", raw)
    b1 = r * r + 2 * r - 7
    b2 = 7 * r * r - 2 * r - 1
    b3 = r * r + 1 if c == 2 else r * r + r + 1
    b4 = 19 * r**4 + 108 * r**3 - 78 * r * r + 108 * r + 19
    common = (r * r - r + 2) * (2 * r * r - r + 1) * b1 * b2 * b3
    expected = (
        common
        if c == 1
        else common
        * (r * r - 2 * r + 5)
        * (5 * r * r - 2 * r + 1)
        * (r**4 + 6 * r * r + 1)
        * b4
    )
    assert (q / expected).is_constant()
    # Specialization uses only the admitted real or unit-circle factors.
    for i, b in enumerate([b1, b2, b3, b4][: 4 if c == 2 else 3], 1):
        x1 = sp.Symbol("r")
        equation = sp.Poly(str(b).replace("^", "**"), x1)
        assert equation.is_irreducible
        K = sp.QQ.alg_field_from_poly(equation)
        a = K.unit
        U, y = ring("l", K)
        V, z = ring("k", K)

        def ev(t, k, l):
            return sum(
                (
                    K.convert(sp.Rational(str(v)))
                    * a ** int(i)
                    * k ** int(j)
                    * l ** int(m)
                    for (i, j, m, d), v in t.terms()
                ),
                K.zero * k * l,
            )

        def gcd(polys):
            return reduce(lambda p, q: p.gcd(q), polys).monic()

        gl = gcd([ev(e, K.one, y) for e in hs])
        if i == 3:
            target = (
                (y**2 - 3 * (a - 1) * y / 2 - a)
                if c == 2
                else (y**2 - 28 * a * y / 13 + a * a)
            )
            assert gl == target
            if c == 2:
                # Norm of the quadratic. Neither factor has a unit-circle root.
                t = sp.Symbol("t")
                assert (
                    sp.expand(
                        2
                        * sp.resultant(
                            t**2 - 3 * (x1 - 1) * t / 2 - x1, equation.as_expr(), x1
                        )
                        - (t**2 + 2 * t + 2) * (2 * t**2 + 2 * t + 1)
                    )
                    == 0
                )
            print("Unit-circle case: discarded by quadratic in l.")
        elif c == 2 and i in (1, 2):
            assert gl == (U.one if i == 1 else y**3)
            print("Factor", i, "degree in l", gl.degree(), "no nonzero solution.")
        else:
            assert gl.degree() == 1
            ll = -gl.get((0,), K.zero)
            gk = gcd([ev(e, z, ll) for e in h])
            assert gk.degree() == 1
            assert bool(ev(w, z, ll) % gk) == (i == 4)
            if i == 4:
                assert ll == (2147 * a**3 + 9677 * a * a - 16319 * a - 13161) / 29184
                assert (
                    -gk.get((0,), K.zero)
                    == (57 * a**3 + 495 * a * a + 35 * a + 45) / 512
                )
            print("Factor", i, "both gcds linear, allowed", i == 4)


for case in [(True, 2), (False, 2), (False, 1)]:
    calc(*case)

# Exact descent to the quadratic subfield, followed by real sign tests.
s = sp


def gcd(fs):
    return reduce(lambda a, b: a.gcd(b), fs).monic()


z = s.Symbol("z")
Q = s.Poly(19 * z**4 + 108 * z**3 - 78 * z**2 + 108 * z + 19, z)
K = s.QQ.alg_field_from_poly(Q)
R, x = ring("x", K)
r = K.unit
u = r + K.one / r
k = (57 * r**3 + 495 * r * r + 35 * r + 45) / 512
l = (2147 * r**3 + 9677 * r * r - 16319 * r - 13161) / 29184
y, z0 = 1 - 3 * r, 3 - r
a, b, c, d = l * y - r * z0, y + k * z0, k * y - r * z0, y + l * z0
f = [a - l * b * x, r * l * (1 + r * k) * x - (1 + r * l), r * d + l * c * x]
g = [k * a + r * b * x, r * k * (1 + r * l) - (1 + r * k) * x, c * x - k * d]
N = [x, x - 1, R.one]
X = [f[i - 2] * g[i - 1] - g[i - 2] * f[i - 1] for i in range(3)]
A = r * r - 1
B = r * r - 6 * r + 1
S = [X[i] ** 2 * f[i] * g[i] for i in range(3)]
C = [A * (2 * v + sum(S)) + B * prod(X) for v in S]
W = [C[i].exquo(N[i - 2] * N[i - 1]) for i in range(3)]
P = [W[i - 2] * W[i - 1] * N[i] for i in range(3)]
D = B * (2 * A * sum(S) + B * prod(X)) + A * A * prod(X)
U = f[0] * g[0] * f[1] * g[1]
I = (
    D[(0,)] / U[(0,)] * (1 - x)
    + D.evaluate(x, K.one) / U.evaluate(x, K.one) * x
    + D[(6,)] / U[(4,)] * (x * x - x)
)
H = prod(X) * (D - U * I).exquo(prod(N))
t = H.LC
F = [((sum(P) - 2 * v + H) / 2).quo_ground(t) for v in P] + [H.monic(), R.zero]
F = [F[i] for i in [3, 4, 0, 1, 2]]
assert Q.is_irreducible and 19 * u * u + 108 * u - 116 == K.zero
assert 361 * A**4 - 46 * A * A * B * B - 11 * B**4 == K.zero
assert A**2 / B**2 == -K.convert(221) / 2888 - 15 * u / 304
assert det([[v.get((i,), K.zero) for i in range(3)] for v in X])
assert all(v.degree() == 4 for v in W)
assert H.degree() == 9
for i in range(3):
    assert (sum(P) - 2 * P[i] + H) * (sum(P) - 2 * P[i] - H) == 8 * A * prod(W) * S[i]
assert 5 * H**2 - 5 * sum(v**2 for v in P) + 6 * sum(
    P[i] * P[i - 1] for i in range(3)
) == 8 * B * prod(X + W)


def desc(t):
    v = (
        K.convert(t.to_list()[0]) / K.convert(u.to_list()[0])
        if len(t.to_list()) == 4
        else K.zero
    )
    c = t - v * u
    assert len(c.to_list()) <= 1
    return (
        s.Rational(c.to_list()[0]) if c else 0,
        s.Rational(v.to_list()[0]) if v else 0,
    )


def simplify(q):
    return [desc(q.get((i,), K.zero)) for i in range(q.degree() + 1)]


assert all(len(simplify(v)) == 10 for v in F if v)
assert gcd(F) == R.one
ts = [(a - b) * (a - c) * (b - c) for a, b, c in combinations(F, 3)]
G = gcd(ts)
assert len(ts) == 10 and all(ts) and max(t.degree() for t in ts) == 27
assert G.degree() == 18 and gcd([G, G.diff(x)]) == R.one
labels = list("12345") + list(map("".join, combinations("12345", 2)))


def check(F):
    splits = {}
    for m in labels:
        splits[m] = gcd(
            [
                F[i] - F[j]
                for i, j in combinations(range(5), 2)
                if (str(i + 1) in m) == (str(j + 1) in m)
            ]
        )
    assert "".join(str(v.degree()) for v in splits.values()) == "000000223221222"
    assert prod(splits.values()) == G
    return splits


splits = check(F)
for i, tag in enumerate(["45", "35", "34"]):
    assert splits[tag] == X[i].monic()
    assert W[i].monic() == splits["1" + str(i + 3)] * splits["2" + str(i + 3)]
    assert P[i] == W[i - 2] * W[i - 1] * N[i]
assert [v.degree() for v in N] == [1, 1, 0]
print(
    "Descent to Q(sqrt(5)), independence, primitivity, all splits and a squarefree gcd of degree 18 verified."
)
for sg in [-1, 1]:
    vv = (-54 + sg * 32 * s.sqrt(5)) / 19
    mask = 0
    for j, v in enumerate(q for q in splits.values() if q.degree() >= 2):
        co = [a + b * vv for a, b in simplify(v)]
        D = s.simplify(s.discriminant(sum(c * z**i for i, c in enumerate(co)), z))
        assert s.sign(D) in (-1, 1)
        if D < 0:
            mask += 2**j
    assert mask == (1 if sg < 0 else 60)
    print("Embedding sign", sg, "mask", mask, "rho", 18 - 2 * mask.bit_count())
# Intrinsic linear node coordinates recover the exceptional index.
for i, n in enumerate([K.zero, K.one, None]):

    def value(p):
        return p.evaluate(x, n) if n is not None else p.get((6,), K.zero)

    ratio = value(S[i]) / value(prod(X))
    assert (K.one - ratio) / (K.one + ratio) == (r if i != 1 else z0 / y)
    assert r != z0 / y
assert check([F[0], F[1], F[3], F[2], F[4]])
print("Exceptional middle index and label interchange verified.")
