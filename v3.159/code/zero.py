"""Exact checks for the zero invariant obstruction."""

import limit
from itertools import permutations
import sympy as s

# Polynomial identities behind the two pencil relations, with
# D=X_j X_k, E=Y_j Y_k, F=Z_j Z_k.  Xi,Yi,Zi are the ith factors.
Xi, Yi, Zi, D, E, F, a, b, u, v, h, k, l, m = s.symbols(
    "Xi Yi Zi D E F a b u v h k l m"
)
relation = k * Yi * E - l * Zi * F - 2 * h * Xi * D
left = 2 * (F - a * Xi * Zi) - k * Yi * m
right = 2 * (E - b * Xi * Yi) - l * Zi * m
first = 2 * h * D - k * b * Yi**2 + l * a * Zi**2
second = 4 * h * Xi - k * v * Yi + l * u * Zi
assert s.expand(k * Yi * right - l * Zi * left - 2 * relation - 2 * Xi * first) == 0
assert (
    s.expand(
        k * Yi * (E + b * Xi * Yi - v * D)
        - l * Zi * (F + a * Xi * Zi - u * D)
        - relation
        + Xi * first
        - D * second
    )
    == 0
)
print("Both pencil relations verified.")

# In S3 the three reflections act on the three labels by j -> 2i-j.
for i in range(3):
    j, k = (i + 1) % 3, (i + 2) % 3

    def ref(a, b):
        return (2 * a - b) % 3

    for t in range(3):
        assert ref(j, ref(i, ref(k, t))) == ref(i, t)
rainbow = [
    perm
    for perm in permutations(range(3))
    if len({(u + v) % 3 for u, v in enumerate(perm)}) == 3
]
assert len(rainbow) == 3
assert all(len({(v - u) % 3 for u, v in enumerate(perm)}) == 1 for perm in rainbow)
print("Three pairings on a free orbit, all cyclic.")

# Work in homogeneous variables on the unit circle, with q_0=x0^2-y0^2.
x0, y0, t, x, y, z = s.symbols("x0 y0 t x y z")
r2 = x0**2 + y0**2
q0 = x0**2 - y0**2
q1, q2 = [-q0 / 2 + e * s.sqrt(3) * x0 * y0 for e in (-1, 1)]
assert (
    s.expand(
        (z * r2 + q1) * (z * r2 + q2)
        - (q0**2 - z * r2 * q0 + (z**2 - s.Rational(3, 4)) * r2**2)
    )
    == 0
)
assert (
    s.expand(
        (-y0 / 2 - s.sqrt(3) * x0 / 2) * (-y0 / 2 + s.sqrt(3) * x0 / 2)
        + (q0 + r2 / 2) / 2
    )
    == 0
)
print("Quadratic product and node product verified.")


def P(z):
    return t**2 - z * t + z**2 - s.Rational(3, 4)


def U(z):
    return 4 * x**2 + 16 * x * z + 4 * z**2 + 3


def V(z):
    return 2 * x**2 + 2 * x * z + 3 * x + 2 * z**2 + 3 * z


eq = P(z) + a * (t + x) * (t + z) - u * P(x)
assert eq.expand().coeff(t, 2) == 1 + a - u
assert s.expand(eq.subs(u, 1 + a)).coeff(t, 1) == a * 2 * x + a * z + x - z
d = 2 * x + z
alpha = (z - x) / d
assert s.cancel(4 * d * eq.subs({a: alpha, u: 1 + alpha}) - (z - x) * U(z)) == 0
at = (P(z) - alpha * (t + x) * (t + z)).subs(t, -s.Rational(1, 2))
assert s.cancel(4 * d * at - (2 * z - 1) * V(z)) == 0
assert s.expand(U(z) - 2 * V(z) - U(y) + 2 * V(y) - 6 * (2 * x - 1) * (z - y)) == 0
print("The two residual equations force 6(2x-1)(z-y)=0.")
