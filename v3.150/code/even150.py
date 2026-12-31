"""Exact identities for the all-even criterion. No existence claim."""

import limit
import sympy as sp


def zero(expr):
    assert sp.cancel(expr) == 0


# (3), (5) and (6), both root choices and the order of each ratio.
h, t, b, r = sp.symbols("h t b r")
g = h / (h**2 - 2)
for tau in (1 / (h**2 - 2), -(h**2) / (2 * (h**2 - 2))):
    zero(tau * (2 * tau + 1) - g**2)
    rho = (g - tau) / (g + tau)
    zero(g * (1 - rho) / (1 + rho) - tau)
    a, b, c = t, -r * t, -t / r
    zero(a * (c - b) / ((a - c) * (b - a)) - (1 - r) / (1 + r))
    zero(b * (a - c) ** 2 - c * (b - a) ** 2)

# (7), including the point at infinity.
p, r, s, u, v = sp.symbols("p r s u v")
f = (r - p) * u + (s - r) * v
d = s * (r - p) * u + p * (s - r) * v
for x, y, z in ((0, 1, p), (1, 1, r), (1, 0, s)):
    zero((d - z * f).subs({u: x, v: y}))
zero(
    sp.diff(d, u) * sp.diff(f, v)
    - sp.diff(d, v) * sp.diff(f, u)
    - (r - p) * (s - r) * (s - p)
)

# Cross products with kappa = 1 give Delta = X^2.
f, g = sp.symbols("f:3"), sp.symbols("g:3")
cyc = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
X = [f[j] * g[k] - f[k] * g[j] for i, j, k in cyc]
S = [X[i] ** 2 * f[i] * g[i] for i in range(3)]
for i, j, k in cyc:
    zero(S[i] - S[j] - S[k] - X[j] * X[k] * (f[j] * g[k] + f[k] * g[j]))
zero((S[0] - S[1] - S[2]) ** 2 - 4 * S[1] * S[2] - sp.prod(X) ** 2)

# (9) and (10) as polynomial identities in independent S_i and q.
S = sp.symbols("S:3")
q = sp.Symbol("q")
e = sum(S)
E = 2 * e + q
Delta = e**2 - 4 * sum(S[j] * S[k] for i, j, k in cyc)
C = [x + (e + q) / 2 for x in S]
M = [C[j] * C[k] for i, j, k in cyc]
P = sp.symbols("P:3")
H = sp.Symbol("H")
a = [P[j] + P[k] - P[i] for i, j, k in cyc]
Q = sum(a) ** 2 - 2 * sum(x**2 for x in a) + 5 * H**2
for i, j, k in cyc:
    zero(Q + 5 * (a[i] ** 2 - H**2) + 4 * P[i] * (P[j] + P[k]) - 16 * P[j] * P[k])
    zero(q + 5 * S[i] + C[j] + C[k] - 4 * C[i])
    zero(
        (M[j] + M[k] - M[i]) ** 2
        - 4 * S[i] * sp.prod(C)
        - (q * E + Delta) ** 2 / 16
        + 4 * E * sp.prod(S)
    )

# Automatic divisions at n_i and label equations in the converse.
t = sp.Symbol("tau")
for i, j, k in cyc:
    n = {S[i]: t * q, S[j]: -(1 + t) * q / 4, S[k]: -(1 + t) * q / 4}
    zero(Delta.subs(n) - t * (2 * t + 1) * q**2)
    zero(C[j].subs(n))
    zero(C[k].subs(n))
    zero((M[j] - M[k]).subs({S[i]: 0, S[j]: S[k]}))
assert sp.Matrix([[-1, 1, 1], [1, -1, 1], [1, 1, -1]]).inv() * sp.ones(3, 1) == sp.ones(
    3, 1
)
print("Both root choices, cyclic ratios and fractional linear interpolation verified.")
print(
    "Cross products, quartic reconstruction, square identity and label counts verified."
)
# Exact rational examples in each sign and threshold range.
from math import prod


def example(h, t2, t3):
    gamma = h / (h * h - 2)
    plus = (h - 1) / (h + 1)
    minus = (2 + h) / (2 - h)
    if h < -2:
        rho = [plus] * 3
        t = [-1, t2, t3]
    else:
        rho = [minus, plus, minus] if h < 0 else [plus, minus, plus]
        t = [1, t2, t3]
    V = [[None] * 3 for _ in range(3)]
    for i, j, k in cyc:
        V[i][i] = t[i]
        V[j][i] = -t[i] * rho[i]
        V[k][i] = -t[i] / rho[i]
    assert all(len(set(row)) == 3 for row in V)

    def poly(p):
        return sp.Poly(p, u, domain=sp.QQ)

    f = [poly((s - r) + (r - p) * u) for p, r, s in V]
    g = [poly(p * (s - r) + s * (r - p) * u) for p, r, s in V]
    X = [f[j] * g[k] - f[k] * g[j] for i, j, k in cyc]
    S = [x * x * a * b for x, a, b in zip(X, f, g)]
    x = prod(X)
    e = sum(S)
    q = x.mul_ground(1 / gamma)
    C = [s + (e + q).mul_ground(sp.Rational(1, 2)) for s in S]
    N = [poly(u), poly(u - 1), poly(1)]
    W = [C[i].exquo(N[j] * N[k]) for i, j, k in cyc]
    assert [z.degree() for z in X + W] == [2] * 3 + [4] * 3
    E = 2 * e + q
    phi = (E + gamma * x) ** 2 - 64 * (gamma**2) * E * prod(f) * prod(g)
    J = phi.exquo(prod(N) ** 2)
    for p, n in ((x * prod(W), 18), (J, 6)):
        assert p.degree() == n and p.LC() > 0
        assert p.gcd(p.diff()).degree() == 0
        assert p.count_roots(-sp.oo, sp.oo) == 0


for data in [
    ("-3", "-7/9", "-5/6"),
    ("-3/2", "-3/2", "5/2"),
    ("3/2", "-3/2", "7/3"),
    ("3", "-9/7", "9/4"),
]:
    example(*map(sp.Rational, data))
print("Four rational triples: XT and J positive and squarefree in every case.")
