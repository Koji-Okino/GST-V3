"""Chart coverage and exceptional values for the pair grids and singleton conic."""

import limit
import sympy as s

a, h, r, t, k, c, d, u, v = s.symbols("a h r t k c d u v")


def check(z):
    assert s.factor(z) == 0, s.factor(z)


b = 2 + a * h - a - h
e = a * h / (a + h - b)
J = a * r + 2 * a - 3 * r
H = -r * (r - 3 * a + 2) / J
K = -a * a * r + 4 * a * a + a * r * r - 4 * a - 2 * r * r + 2 * r
check((J * (a + h - b)).subs(h, H) - K)
check(H.subs(r, 4) - 2)
check(H.subs(r, 2 * a) - 1)
check(J.subs(r, 3 * a - 2) - 3 * (a - 1) * (a - 2))
for last, sg in [(a * h / 2, -1), (r, 1)]:
    R = (t - b) * (t - e) * (t - last)
    F = R / (t * (t - 1))
    # Evaluate (x-R)/q at a by differentiation.
    A_a = s.factor(
        a
        * (a - 1)
        * ((F.subs(t, a) - F.subs(t, h)) / (a - h) - F.diff(t).subs(t, a))
        / (h - a)
    )
    row = s.factor(R.subs(t, a) + sg * A_a * a * (a - b))
    if sg == 1:
        L = r * (-2 * a * r + 5 * a + r**2 - 2 * r - 2)
        check(row.subs(h, H) - L * a * a * (r - a) * (a - 1) ** 2 * (r - 4) / (J * K))
        check((L / r).subs(a, -2 / (r - 3)) * (r - 3) - (r - 2) ** 2 * (r - 1))
    else:
        L = (h - 1) * (a * h + 2 * h - 8)
        check(
            row - L * a * a * (a - 1) ** 2 * (h - 2) / (2 * (a * h - 2 * a - 2 * h + 2))
        )
        check(
            (3 * a * h * h - 4 * a * h - 8 * h + 8).subs(a, (8 - 2 * h) / h)
            + 6 * (h - 2) ** 2
        )
g = (
    2 * a * a * h * h
    - 3 * a * a * h
    - a * h * h
    - 8 * a * h
    + 12 * a
    - 4 * h * h
    + 20 * h
    - 16
)
check(g.subs(h, s.Rational(3, 2)) - (5 - 9 * a / 4))
h0 = -12 * (k + 5) / (k * k - 33)
a0 = 4 * (k + 6) * (k + 9) / (3 * (k + 5) * (k + 7))
check(g.subs({a: a0, h: h0}))
check((s.diff(g, a)).subs({a: a0, h: h0}) - (h0 - 2) * (6 + k * h0))
print(
    "Grid row multipliers, exceptional parameters and rational conic branch verified."
)
D = u - v
A = u * v * (2 - u - v)
B = (u - 1) * (v - 1) * (u + v)
U = t * (t - D) + A * (t - D) + B * t
V = t * (t - D) - A * (t - D) - B * t
W = -t * (t - D) - A * (t - D) + B * t
check(U - (t - D * u) * (t + v * (2 - u - v)))
check(V - (t - D * v) * (t - u * (2 - u - v)))
check(W + t**2 - (D - A + B) * t - A * D)
for p, vec in [(0, [-A * D, A * D, A * D]), (D, [B * D, -B * D, B * D])]:
    for z, q in zip((U, V, W), vec):
        check(z.subs(t, p) - q)
print("The singleton conic, six paired slots and simple values verified.")

# Type II. Check numerator of the leading coefficient before solving at e.
K = (1 + c + c / d - d) / 2
u = c / K
b = 1 + c - K
p = t * (t - b)
q = K * t - c
x = t * (t - 1) * (t - d)
A2 = sum(
    s.factor((x / v).subs(t, m) / ((m - j) * (m - h)))
    for m, j, h, v in [(u, b, c, p / 2), (b, c, u, q), (c, u, b, q)]
)
J = (
    5 * c**2 * d**2
    + 4 * c**2 * d
    - c**2
    - 6 * c * d**3
    + 2 * c * d**2
    + d**2 * (d - 1) ** 2
)
check(1 - K * A2 + 2 * d**2 * J / (c * (c - d) ** 2 * (c + d) * (d + 1) ** 3))
print("Leading coefficient in case II verified before solving the linear equation.")
# Check the ten-mark grid and the ordinary flex formulas.
import json
from pathlib import Path

grid = {(0, 0, 1)} | {
    (x, y, z) for x, y in [(1, 0), (0, 1), (1, 1)] for z in (-1, 0, 1)
}
rows = [
    m
    for m in map(
        json.loads,
        (Path(__file__).resolve().parents[1] / "data" / "choices149.jsonl")
        .read_text()
        .splitlines(),
    )
    if len(m["marks"]) == 10 and m["result"] == "open"
]
assert len(rows) == 7 and all(
    {tuple(q) for q, *_ in m["marks"]} == grid
    and all(j == 1 for q, j, *_ in m["marks"])
    for m in rows
)
p, n, v, w = s.symbols("p n v w")
f = t**3 - p * t + a * p + n
z = 3 * t**2 - 2 * p + (p + v) * t
R = 3 * p**2 - 9 * (p + v) * (a * p + n) + p * (p + v) ** 2
ch = s.Poly(s.resultant(f, w - z, t), w)
check(ch.nth(2))
check(ch.nth(1) + R)
check(ch.nth(0) + s.resultant(f, z, t))
check(-f.diff(t).subs(t, a) / f.subs(t, a) - (p - 3 * a * a) / (a**3 + n))
print(
    "All seven grids and the trace, variance and norm formulas at an ordinary flex verified."
)
