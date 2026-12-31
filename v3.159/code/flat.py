"""The zero invariant with a cubic and a linear split in the same row."""

import limit
import flint as fl
from math import prod

R = fl.fmpq_mpoly_ctx.get(("u", "v", "x"))
u, v, x = R.gens()
one = R.constant(1)


def cf(p, n):
    return R.from_dict({(m[0], m[1], 0): z for m, z in p.terms() if m[2] == n})


def model(s):
    rows = []
    for j, t in enumerate([0 * one, u, v]):
        rows.append(
            [(1, 0), (t, 1), (t + 4, 1)] if j < s else [(t, 1), (t + 4, 1), (t - 4, 1)]
        )
    f = []
    g = []
    for i in range(3):
        p, q, r = [rows[j][(i - j) % 3] for j in range(3)]
        det = lambda a, b: a[0] * b[1] - a[1] * b[0]
        a, b = [det(q, r) * p[z] + x * det(p, q) * r[z] for z in range(2)]
        g.append(a)
        f.append(b)
    X = [f[i - 2] * g[i - 1] - g[i - 2] * f[i - 1] for i in range(3)]
    Z = prod(X)
    S = [(X[i] * f[i]) ** 2 for i in range(3)]
    C = [t + (sum(S) + Z) / 2 for t in S]
    if s == 1:
        assert f[1] == f[2]
        print("One pole: the second and third denominators coincide.")
        return

    N = [x, x - 1, one]

    W = [C[i] / (N[i - 1] * N[i - 2]) for i in range(3)]
    P = [N[i] * W[i - 2] * W[i - 1] for i in range(3)]
    J = ((sum(P) - 2 * P[0]) ** 2 - 4 * prod(W) * S[0]) / Z**2
    assert J.degrees()[2] == 6
    assert all(q.degrees()[2] <= 4 for q in W)
    w = prod(
        f[i].resultant(g[i], "x") * X[i].resultant(X[i - 1], "x") for i in range(3)
    )

    def sat(p):
        assert p
        while True:
            g = p.gcd(w)
            if g.is_constant():
                return p
            p = p / g

    def constraints(h):
        a, b, c, d, e, f, g = h
        m = 4 * a * c - b**2
        n = 8 * a * a * d - b * m
        return [sat(m * m + 4 * b * n - 64 * a**3 * e), sat(m * n - 64 * a**4 * f)]

    if s in (0, 2):
        h = [cf(J, i) for i in range(7)]
        d = constraints(h) + constraints(h[::-1])
        deg = [t.degrees()[:2] for t in d[:3]]
        assert deg == (
            [(4, 4), (5, 4), (4, 4)] if s == 0 else [(3, 7), (4, 10), (8, 8)]
        )
        gcd = d[0].resultant(d[1], "v").gcd(d[0].resultant(d[2], "v"))
        assert sat(gcd).is_constant()
        print("Poles", s, "bidegrees", deg, "stripped gcd constant.")
        return
    Ds = [sum(P) - 2 * q for q in P]

    def jet(q, a):
        if a == 0:
            return cf(q, 0), cf(q, 1)
        if a == 1:
            return q.subs({"x": 1}), q.derivative("x").subs({"x": 1})
        n = 6 if q == Z else 9
        return cf(q, n), cf(q, n - 1)

    H = prod(jet(Z, i)[0] ** 2 for i in range(3))
    jets = []
    for i, p in enumerate(Ds):
        y0, y1 = jet(Z, i)
        t0, t1 = jet(p, i)
        jets.append((t0 * H / y0, (t1 * y0 - t0 * y1) * H / (y0 * y0)))
    a, b = jets[0]
    d, c = jets[2]
    d = -d
    c = -c
    e, f = jets[1]
    A = sat(a + b + c + d - e)
    B = sat(b + 2 * c + 3 * d - f)
    assert A.degrees()[:2] == (2, 2) and B.degrees()[:2] == (3, 2)
    G = sat(A.resultant(B, "v"))
    K = a + b * x + c * x * x + d * x**3
    for i in [2, 3, 4]:
        t = sat(cf(K**2 - J * H * H, i))
        G = G.gcd(A.resultant(t, "v"))
    assert G.is_constant() and G
    print("Three poles: interpolation and square test give constant gcd.")


for i in range(4):
    model(i)
