"""Eliminate profile 111102000223122 and verify the nonreal decic.
Symbolic variables a,b,s are alpha,beta,sigma. In the elimination P,Q
are the projective numerator pair u,v' and H,K are alpha,kappa.
In rec, the incoming U equals twice the U of the formulas.
"""

import limit
from sympy.polys.rings import ring
from functools import reduce
from itertools import combinations

labels = list("12345") + ["".join(i) for i in combinations("12345", 2)]

import sympy as S, flint


def common(fs):
    return reduce(lambda a, b: a.gcd(b), fs).monic()


def verify(word, F, factors, infinity):
    assert len(F) == 5 and any(not f for f in F) and common(F).degree() == 0
    assert set(factors) | {infinity} == {l for l, w in zip(labels, word) if int(w)}
    assert word[labels.index(infinity)] == "1"
    for name, g in factors.items():
        assert g.degree() == int(word[labels.index(name)])
        for i, j in combinations(range(5), 2):
            df = F[i] - F[j]
            if (str(i + 1) in name) == (str(j + 1) in name):
                assert not df % g
            else:
                assert df.gcd(g).degree() == 0
    assert [i + 1 for i, f in enumerate(F) if f.degree() == 9] == list(
        map(int, infinity)
    )
    assert len({f.LC for f in F if f.degree() == 9}) == 1
    V = [(a - b) * (b - c) * (c - a) for a, b, c in combinations(F, 3)]
    assert len(V) == 10 and all(V) and max(a.degree() for a in V) == 26
    G = common(V)
    assert G.degree() == 17 and G == S.prod(factors.values()).monic()
    assert G.gcd(G.diff(G.ring.gens[0])).degree() == 0
    print(word, "primitive, 10 nonzero products, max 26, squarefree gcd 17 + 1")


a, b, s = S.symbols("a b s")
H = a
K = 1 - 2 * a - b
E = 1 + b
P = 2 * s * b - K
Q = 2 * H + s * E
M = s * b * Q - H * P
L = P * H + Q * K - M
R = S.expand(M - L)
# Normalized by L
G = (1 + s) * (P - Q) * L - s * P * Q * (H * b + K * E)
U = (P + Q - (P * H + Q * K) / 2) * L + P * Q * (H * K - (H + K) / 2)
V = P * Q * (H + K - 2)
W = (P - s * Q) * L - P * H * s * b * Q
# x=U/(R*L); x²=V/RL ; j−x=W/L²
f = 4 * (U**2 - R * V * L)
g = 2 * (s * P * Q * R * L - U * W - V * L**2)


def check(subs, xyz, nonzero):
    t = S.Symbol("t")
    polys = [S.cancel(v.subs(subs)).as_numer_denom()[0].expand() for v in [G, f, g]]
    d = S.cancel((nonzero * H * K).subs(subs)).as_numer_denom()[0]
    for i, v in enumerate(polys):
        while True:
            va = S.gcd(v, d)
            if va.is_number:
                break
            v = S.cancel(v / va)
        polys[i] = v
    print("Unit ideal:", subs)
    assert list(S.groebner(polys + [d * t - 1], t, *xyz, order="grevlex")) == [1]


for sub, xyz in [
    ({b: 0}, (a, s)),
    ({b: 1}, (a, s)),
    ({b: -1}, (a, s)),
    ({b: 3}, (a, s)),
    ({s: -1}, (a, b)),
    ({s: 1 / b}, (a, b)),
]:
    check(sub, xyz, s * P * Q * M * L * R * V * (U - R * L))
keep = (P, Q, M, L, R, G, U, V, W, f, g)
P = 1
Q = S.Symbol("q")
M = s * b * Q - H * P
L = P * H + Q * K - M
R = S.expand(M - L)
# Normalized by L
G = (1 + s) * (P - Q) * L - s * P * Q * (H * b + K * E)
U = (P + Q - (P * H + Q * K) / 2) * L + P * Q * (H * K - (H + K) / 2)
V = P * Q * (H + K - 2)
W = (P - s * Q) * L - P * H * s * b * Q
# x=U/(R*L); x²=V/RL ; j−x=W/L²
f = 4 * (U**2 - R * V * L)
g = 2 * (s * P * Q * R * L - U * W - V * L**2)
for sub, xyz in [({b: 1, a: -s}, (s, Q)), ({s: -1, a: (b + 1) / 2}, (b, Q))]:
    check(sub, xyz, s * P * Q * M * L * R * V * (U - R * L))
P, Q, M, L, R, G, U, V, W, f, g = keep
ctx = flint.fmpz_mpoly_ctx.get(("a", "b", "s"))


def fl(f):
    terms = S.Poly(f, a, b, s, domain=S.ZZ).terms()
    return ctx.from_dict({k: int(v) for k, v in terms})


def show(v):
    return [
        (x.degrees(), e, x if len(str(x)) < 120 else len(str(x)))
        for x, e in v.factor()[1]
    ]


F0, F1, F2 = [fl(i) for i in (G / s, f, g / s)]
r1 = F0.resultant(F1, "a")
r2 = F0.resultant(F2, "a")
r3 = F0.resultant(F1 + F2, "a")
A, B, Z = ctx.gens()


def clean(f):
    assert f
    for h in [B, B - 1, B + 1, B * Z - 1, Z + 1]:
        while not f % h:
            f = f // h
    return f


R1, R2, R3 = map(clean, [r1, r2, r3])
D = R2.resultant(R1, "s").gcd(R2.resultant(R3, "s"))
assert D.degrees() == (0, 94, 0)
print("Elimination factors", sorted(show(D), key=str))


def co(f, z):
    return S.Poly.from_list(
        [int(f[0, i, 0]) for i in reversed(range(f.degrees()[1] + 1))], z
    )


def solve(i):
    poly = co(i, b)
    print(poly)
    L = S.QQ.alg_field_from_poly(poly)
    y = L.unit
    T, u = ring("s", L)

    def val(f):
        return sum(
            int(c) * y ** int(j) * u ** int(k) for (_, j, k), c in f.to_dict().items()
        )

    d = val(R2).gcd(val(R1)).monic()
    print("s degree", d.degree())
    if d.degree() != 1:
        assert d.degree() == 0 and poly.LC() == 7
        return
    z = -d.get((0,), L.zero)
    T, v = ring("a", L)

    def vv(f):
        return sum(
            int(c) * y ** int(j) * z ** int(k) * v ** int(i)
            for (i, j, k), c in f.to_dict().items()
        )

    e = vv(F0).gcd(vv(F1)).gcd(vv(F2)).monic()
    print("a degree", e.degree())
    assert e.degree() == 1
    x0 = -e.get((0,), L.zero)

    def va(f):
        return sum(
            int(c) * y ** int(j) * z ** int(k) * x0 ** int(i)
            for (i, j, k), c in fl(f).to_dict().items()
        )

    vals = [va(v) for v in [P, Q, M, L0, R, 2 * U, V, W]]
    print("Nonzero flags (u, v-prime, M, L, R, 2U, V, W)", [bool(v) for v in vals])
    print("bs=1?", y * z == L.one, "s=-1?", z == -L.one)
    return L, y, z, x0, vals


L0 = L


def rec(l, y, z, x0, vals):
    P, Q, M, L, R, U, V, W = vals
    m = M / L
    p = P / L
    q = Q / L
    h = p * x0
    k = q * (1 - 2 * x0 - y)
    x = U / (2 * R * L)
    j = x + W / L**2
    w = x * j * (x0 + 1 - 2 * x0 - y - 1) / m
    T, t = ring("t", l)
    a = t - x
    N0 = t * (m + 1) + (h * q + k * p)
    N = N0 * (m - 1)
    b = ((t - 1) * N0 + a**2 * (m - 1)).exquo(T(2 * m))
    c = ((t - 1) * N0 - a**2 * (m - 1)).exquo(T(2))
    d = (t + p) ** 2 - t * h**2
    e = 2 * (t - w)
    Y = -((t + q) ** 2 - t * k**2)
    J = t + j
    assert h and k and p and q and x != l.one
    assert 1 - 2 * h / p - k / q == y
    assert not (c - b * m) % a
    assert not ((t + p) * c - b * m * h) % d and not ((t + q) * c - b * m * k) % Y
    assert d * Y == a**2 * N - c * c
    assert not (b[(0,)] * w * m * m - c[(0,)] * x * j)
    p = (J * b * c - a * t * N * e).exquo(Y)
    q = (J * a * c - b * e * m**2).exquo(Y)
    r = (J * a * b - t * c * e).exquo(Y)
    A = a * p
    B = b * q
    C = c * r

    X = C * (A + B)
    Y = B * (A + C)
    Z = A * (B + C)
    H = t * p * q * c * e + J * X
    assert H.degree() == 8 and not H % (a * b * c * d * t)
    assert H - J * Y == p * b * r * e * m**2 and H - J * Z == a * q * r * e * t * N
    assert A[(0,)] == -B[(0,)] and C - A == t * d * e and B - A == d * e

    return H, X, Y, Z, A, B, C, J, d, e, t, a, b, c, p, q, r


seen = []
for i, _ in sorted(D.factor()[1], key=lambda p: str(p[0])):
    if i.degrees()[1] <= 1:
        assert i in [B, B - 1, B + 1, B - 3]
        continue
    poly = co(i, b)
    assert poly.is_irreducible
    seen.append(int(poly.LC()))
    u = solve(i)
    if u is None:
        continue
    _P, _Q, _M, _L, _R, _2U, _V, _W = u[-1]
    if poly.degree() == 2 and poly.LC() == 1:
        assert _L and _R and _2U == 2 * _R * _L
        y = u[1]
        if list(poly.all_coeffs()) == [1, 1, 1]:
            assert _R == u[0].one
            print("First factor of (62): R = 1, RL nonzero, x = 1.")
        else:
            assert list(poly.all_coeffs()) == [1, 3, 3]
            assert _R == -15 - 6 * y
            print("Second factor of (62): R = -15 - 6 beta, RL nonzero, x = 1.")
    elif poly.degree() != 10:
        assert not _L
    else:
        field, beta, sigma, alpha, _ = u
        kappa = 1 - 2 * alpha - beta
        assert all((_P, _Q, _M, _L, _R, _V, alpha, kappa, sigma, _2U - 2 * _R * _L))
        assert not poly.intervals()
        assert list(map(int, poly.all_coeffs())) == [
            37,
            382,
            1528,
            4569,
            14997,
            30597,
            36603,
            25875,
            10674,
            2385,
            225,
        ]
        H1, X1, Y1, Z1, _, _, _, J1, d1, e1, t1, a1, b1, c1, p1, q1, r1 = rec(*u)
        verify(
            "111102000223122",
            [H1, t1.ring.zero, J1 * X1, J1 * Y1, J1 * Z1],
            {
                "1": J1,
                "2": e1,
                "4": t1,
                "12": d1,
                "23": r1,
                "24": q1,
                "25": p1,
                "34": a1,
                "35": b1,
                "45": c1,
            },
            "3",
        )
assert sorted(seen) == [1, 1, 2, 7, 12, 37]

# Cycle types for the normal closure. The source polynomial is primitive.
cs = [225, 2385, 10674, 25875, 36603, 30597, 14997, 4569, 1528, 382, 37]
for prime, degs in [(11, [10]), (7, [4, 6]), (59, [1, 1, 2, 3, 3])]:
    v = flint.nmod_poly(cs, prime)
    assert v.degree() == 10 and v.gcd(v.derivative()).degree() == 0
    factors = v.factor()[1]
    assert sorted(g.degree() for g, e in factors) == degs
    print("Prime", prime, "degrees", degs)
