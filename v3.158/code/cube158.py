"""Exact algebra for the cube obstruction. All polynomial checks use Q."""

import limit
import sympy as sp


def zero(expr):
    assert sp.cancel(expr) == 0


z, W, T, a, N, R = sp.symbols("z W T a N R")
t = z**2
U, V = (1 + z) / 2, (1 - z) / 2
lam = a - 2
L = a + 2 - lam * t
k = L - 1 - t
b = (a + 1) / (a - 1)
A, B = W**2 - T**2, W**2 - t * T**2
q = V * (W**2 + z * T**2) / 2
r = U * (W**2 - z * T**2) / 2
zero(q - r + z * A / 2)
zero(q + r - B / 2)
C2 = 16 * ((U * V * W * T) ** 2 + (U**2 + a * U * V + V**2) * A * B / 4)
zero(C2 - B**2 - k * A * B - t * A**2)
zero(k**2 - 4 * t - (a - 1) ** 2 * (t - 1) * (t - b**2))
zero((3 - b) / (b - 1) - lam)

d = ((b + 1) * N + (t - 1) * R) / lam
n = (t - b**2) * N - b * d
eA = d * ((a - 1) * d + 2 * N)
eB = (d + b * N) ** 2 - t * N**2
zero((2 * n - k * d) * d - (t - b**2) * eA)
zero(t * d**2 - n**2 - (t - b**2) * eB)
eT2 = (eB - eA) / (1 - t)
eW2 = eA + eT2
X = lam * N + 2 * R
Z = (a + 2) ** 2 * N + ((3 * a - 2) * t - (a + 2)) * R
zero(X**2 - lam**2 * eT2 - L * R**2)
zero(Z**2 - (a + 2) ** 2 * lam**2 * eW2 - lam**2 * t * L * R**2)
c2 = (a + 2) / lam
zero(Z / lam - c2**2 * X - ((c2 + 2) * t - c2 - 2 * c2**2) * R)
print("Cube chart, conic, divisors and two completed squares verified.")

c, x, y, m, eps, p, q = sp.symbols("c x y m eps p q")
h, s, f = sp.symbols("h s f")
D1, E1 = h * (c**2 + 2), h * (1 + 2 * c**2)
P, Q = p * (z - x), q * (z - y)
H, K = eps * c**4 * p / q, eps * c**4 * q / p
left = (
    H * (c + z) * (z - x) ** 2
    + K * (c - z) * (z - y) ** 2
    + (D1 * t - c**2 * E1) * (z - x) * (z - y)
)
numerator = (
    eps * c**4 * ((c + z) * P**2 + (c - z) * Q**2)
    + h * ((c**2 + 2) * t - c**2 - 2 * c**4) * P * Q
)
zero(numerator - p * q * left)
zero(H * K - eps**2 * c**8)
factors1 = (m * (z - x) ** 2 * (z - y) ** 2, t * (c**2 - t) / m)
factors2 = (m * t * (z - x) ** 2, (c**2 - t) * (z - y) ** 2 / m)
for pair in (factors1, factors2):
    zero(pair[0] * pair[1] - t * (c**2 - t) * (z - x) ** 2 * (z - y) ** 2)
    zero(sp.expand(left - sum(pair)).coeff(z, 4) - (D1 - m + 1 / m))
diff = factors2[0] - factors2[1]
zero(m * diff.subs(z, 0) + c**2 * y**2)
zero(m * diff.subs(z, y) - m**2 * y**2 * (y - x) ** 2)
print("Normalized quartics, both products and opposite signs in II verified.")


# Divide Case I by c^4 and multiply by m, using z/c as the variable.
# h1=mH/c and k1=mK/c are fixed by the two evaluations.
u, v = (s + f) / 2, (s - f) / 2
h1 = v**2 * (1 - v) / f**2
k1 = u**2 * (1 + u) / f**2
zero((h1 - k1).subs(s, 0))
lhs = (
    h1 * (1 + z) * (z - u) ** 2
    + k1 * (1 - z) * (z - v) ** 2
    + ((m**2 - 1) * z**2 - m * E1) * (z - u) * (z - v)
)
rhs = m**2 * (z - u) ** 2 * (z - v) ** 2 + z**2 * (1 - z**2)
quotient = sp.cancel((lhs - rhs) / ((z - u) * (z - v)))
s2 = (4 * m**2 + 1) * f**2 - 4 * f
zero(quotient.diff(z) + s * (s**2 - s2) / (4 * f**2))
F = f**3 * m**4 - 2 * f**2 * m**2 + (m * E1 - 2 * m**2 + 1) * f + 2
G = (
    f**4 * m**6
    - 4 * f**3 * m**4
    + (c**6 * m**2 + 5 * m**2 - m**4) * f**2
    + (2 * m**2 - 2) * f
    - 1
)
zero(quotient.subs(z, 0).expand().subs(s**2, s2) + F / f)
zero((h1 * k1 - m**2 * c**6).expand().subs(s**2, s2) + G / f**2)
print("Case I cubic coefficient, constant term and product HK verified.")

M, F, G = [p.expand().subs(c**2, 1 + h**2).expand() for p in (m**2 - D1 * m - 1, F, G)]
J = 2 * h**3 - 2 * h**2 + 2 * h - 3
Jplus = 2 * h**3 + 2 * h**2 + 2 * h + 3
result = sp.resultant(M, sp.resultant(F, G, f), m)
zero(result + J**3 * Jplus**3)
assert all(coeff > 0 for coeff in sp.Poly(Jplus, h).all_coeffs())
basis = sp.groebner([M, F, G, J], f, m, h, order="lex", domain=sp.QQ)
expected = (3 * f - 4 * h**2 - 4 * h, 6 * m + 2 * h**2 - 4 * h + 3, J)
assert len(basis) == len(expected)
for value, target in zip(basis, expected):
    zero(value - sp.Poly(target, f, m, h, domain=sp.QQ).monic().as_expr())
assert basis.reduce(s2)[1] == 0
print("Resultant:", sp.factor(result))
print("Lexicographic basis up to scale:", expected)
print("Squared sum s^2 reduces to zero. Both cases excluded.")
