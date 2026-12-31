import limit
import sympy as s

x, w, t = s.symbols("x w t")
y = (1 + 2 * x - x**2) / 2
g = (x**2 + 2 * x - 1) / 2
z = x**2 / g
a, b, c = t - x, t - y, t - z
N, e, J = t + x**2, 2 * (t - w), t + x * g * w / y
assert (
    s.cancel(t * b - g * c - a**2) == 0 and s.cancel(t * b + g * c - (t - 1) * N) == 0
)
d = s.expand(a**2 * N - b**2 * t)
assert d.coeff(t, 2) == 1 and d.subs(t, 0) == x**4
p = J * b * c - a * N * e
assert s.cancel(x * p.subs(t, 0) + x**4 * w) == 0
num, den = s.fraction(s.cancel(g**2 * c * e / 2 + J * a * b))
print("W denominator:", den)
assert s.cancel(den / y).is_Integer
rem = s.rem(num, d, t)
u, v = rem.coeff(t), rem.subs(t, 0)
assert s.degree(u, w) == s.degree(v, w) == 1
assert s.factor(s.resultant(u, v, w)) == -6 * x**4 * (x - 1) ** 2 * (x + 1) ** 4 * (
    x**2 - 2 * x - 1
) * (x**2 + 2 * x - 1)
print("110002011333111: two linear equations have no admissible common root.")
assert s.expand(den + 8 * y) == 0
