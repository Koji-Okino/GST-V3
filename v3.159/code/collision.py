"""Profile 000000223221222. Exclude coincident nodes for nonzero kappa."""

import limit
from math import prod
import sympy as sp
import flint as fl

# Work with j^2=-3 and omega a specified primitive cube root of unity.
j = sp.sqrt(-3)
omega = (j - 1) / 2
assert sp.expand(omega**3) == 1
assert sp.expand((omega - 1) ** 3) == 3 * j
assert sp.expand(omega**2 * (omega - 1) ** 2) == -3
assert sp.expand(j * (omega + 1) - (omega - 1)) == 0
r = -omega
r3 = (3 - r) / (1 - 3 * r)
assert sp.simplify((r**2 - 6 * r + 1) / (r**2 - 1) + 5 * j / 3) == 0
h = sp.Symbol("h")
t = (h - j) / (h + j)
for sign, q in [(1, -(omega**2) * r3 * t), (-1, -omega * t / r3)]:
    assert sp.simplify(j * (1 + q) / (1 - q) - (sign * 9 * h - 3) / (h + sign * 9)) == 0

R = fl.fmpq_mpoly_ctx.get(("b", "d", "x"))
b, d, x = R.gens()
one = R.constant(1)


def cf(p, n):
    return R.from_dict({(m[0], m[1], 0): v for m, v in p.terms() if m[2] == n})


def data(u, v):
    Y = [
        u[i - 2] * u[i - 1]
        + 3 * v[i - 2] * v[i - 1]
        + v[i - 2] * u[i - 1]
        - v[i - 1] * u[i - 2]
        for i in range(3)
    ]
    X = prod(Y)
    M = [p * p + 3 * z * z for p, z in zip(u, v)]
    S = [Y[i] ** 2 * M[i] for i in range(3)]
    C = [-18 * t - 9 * sum(S) + 45 * X for t in S]
    E = -18 * sum(S) + 45 * X
    P = -5 * E + 27 * X
    return M, C, P, -3 * P**2 - 64 * 27 * E * prod(M)


M, C, P, J = data([x + b, x + d, x], [one] * 3)
assert all(p.degrees()[2] <= 4 for p in C) and J.degrees()[2] <= 6
U = M[0] * M[1]
K = P
# Divide in x. U is monic quartic.
for n in (6, 5, 4):
    K -= cf(K, n) * x ** (n - 4) * U
assert K.degrees()[2] <= 3
assert (-3 * K**2 - J) / U == -124416 * b * d * (b - d) * (x * x + 3)
print("Three coincident nodes: required product b*d*(b-d)=0.")
v = [d * (b + 9), d * (b - 9), one]
u = [(b + 9) * x + d * (9 * b - 3), (b - 9) * x + d * (-9 * b - 3), x + b]
M, C, P, num = data(u, v)
assert [p.degrees()[2] for p in C] == [5, 5, 4] and not cf(C[0], 0) and not cf(C[1], 0)
J = num / (x * x)
assert J.degrees()[2] <= 6
W = (b * b + 3) * d * (b * b - 81)


def strip(p):
    assert p
    while True:
        v = p.gcd(W)
        if v.is_constant():
            return p
        p = p / v


for pos in range(3):
    U = M[pos - 1] * M[pos - 2]
    f = cf(U, 4)
    e = cf(U, 0)
    h = f * f * e
    assert strip(h).is_constant()
    I = (
        cf(P, 6) * x * x * f * e
        + (cf(P, 5) * f - cf(P, 6) * cf(U, 3)) * e * x
        + cf(P, 0) * f * f
    )
    K = (P * h - U * I) / x
    D = (-3 * K * K - J * h * h) / U
    assert K.degrees()[2] <= 3 and D.degrees()[2] <= 2
    T = [strip(cf(D, i)) for i in range(3)]
    assert strip(T[0].resultant(T[1], "d").gcd(T[0].resultant(T[2], "d"))).is_constant()
    print(
        "Two coincident nodes, special row", pos + 1, "stripped resultant gcd constant."
    )
