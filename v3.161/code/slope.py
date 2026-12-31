"""The two outer rows of (8). Check modular equalities including leading terms."""

import limit
from itertools import combinations
import sympy as s

labels = list("12345") + ["".join(z) for z in combinations("12345", 2)]
for w, outer in [("200002222021212", "45"), ("200002222221210", "23")]:
    f = dict(zip(labels, map(int, w), strict=True))
    assert {k for k in f if f[k] == 2} == set("1 12 13 14 15 24 34".split() + [outer])
    assert {k for k in f if f[k] == 1} == {"25", "35"}
    agree = lambda i, j, u: (i in u) == (j in u)
    assert all(agree("1", "5", u) for u in ["15", "24", "34"])
    assert all(agree("1", "4", u) for u in ["25", "35"])
    assert all(agree("1", k, "1" + k) for k in "23")
    assert agree("1", "2" if outer == "45" else "5", outer)
    print(w, "split products and endpoint", outer)
a, b, p, c, d, r, g, W, L, x, U, V, mu, nu = s.symbols("a b p c d r g W L x U V mu nu")
F1 = d * r * g * W
F2 = a * b * c * U * g
F3 = a * c * p * V * r
F4 = 2 * nu * a * b * p * x
T = d * W - 2 * L * a * U * V


def zero(z, sub):
    assert not s.expand(z.subs(sub, simultaneous=True))


zero(F1 - F2 - r * g * T, {b: 2 * L, c: V * r})
zero(F1 - F3 - r * g * T, {p: 2 * L, c: U * g})
zero(F1 - F4 + x * p * r * (g * W + a * b * V), {d: -x * p, nu: V * r / 2})
zero(F1 - F4 + x * b * g * (r * W + a * p * U), {d: -x * b, nu: U * g / 2})
zero(T + b * p * W / b, {U: 0, x: 1, d: -p})
zero(T + b * p * x * W / p, {V: 0, d: -x * b})
print("Congruences at p,b and evaluations at U,V verified.")
M, h, A = s.symbols("M h A", positive=True)
ell = s.symbols("ell", nonzero=True)
lead = {L: ell, a: A, b: M, p: -M, c: ell, d: -ell, r: M, g: -M, U: 1, V: 1}
for value, multiplier in [(F2, 1), (s.S.Zero, 2)]:
    w3 = s.solve((F1 - value).subs(lead), W)[0]
    assert w3 == (-A if multiplier == 1 else 0)
    slope = s.cancel((T / (b * p)).subs(lead).subs(W, w3))
    assert slope == multiplier * ell * A / M**2
    print("Cubic coefficient", w3, "slope factor", multiplier)
# At t<0, V(1)>0 and U(t)<0. Quadratic signs follow from definiteness.
r0, g0 = s.symbols("r0 g0", positive=True)
assert (-A * (1 + h) / (-g0)).is_positive and (-A * (-h - 1) / r0).is_positive
print("Both slope formulae and endpoint signs verified.")
