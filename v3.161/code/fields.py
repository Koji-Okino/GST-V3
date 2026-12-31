"""Reciprocal polynomial, even signed permutations and field degrees."""

import limit
from math import factorial
import sympy as s
from pathlib import Path

k, z = s.symbols("k z")
B = s.Poly.from_list(
    [
        int(i)
        for i in (Path(__file__).resolve().parents[1] / "data" / "trace161.txt")
        .read_text()
        .split()
    ],
    z,
    domain=s.ZZ,
)
P = s.Poly(s.cancel(k**17 * B.as_expr().subs(z, k + 1 / k)), k, domain=s.ZZ)
assert B.degree() == 17 and P.degree() == 34 and P.all_coeffs() == P.all_coeffs()[::-1]
assert B.is_irreducible and P.is_irreducible
assert [B.count_roots(lo, hi) for lo, hi in [(-s.oo, -2), (-2, 2), (2, s.oo)]] == [
    1,
    2,
    2,
]
assert P.all_coeffs()[:18] == [
    int(n)
    for n in (Path(__file__).resolve().parent / "octic.py")
    .read_text()
    .split("leading = [")[1]
    .split("]")[0]
    .split(",")
    if n.strip()
]
assert P.count_roots() == 6
assert B.eval(2) * B.eval(-2) == (2**24 * 3 * 5 * 29 * 43) ** 2
print("Trace coefficients", *B.all_coeffs())
print("Reciprocal coefficients through the middle", *P.all_coeffs()[:18])
print("Real trace roots by interval: 1, 2, 2. Real reciprocal roots: 6.")
print("Product of endpoint values", B.eval(2), B.eval(-2), B.eval(2) * B.eval(-2))


def pattern(poly, p):
    h = poly.set_modulus(p)
    assert h.degree() == poly.degree() and h.is_sqf
    return sorted(a.degree() for a, e in h.factor_list()[1])


for prime, b, p in [(59, [17], [17, 17]), (23, [2, 15], [4, 30])]:
    assert pattern(B, prime) == b and pattern(P, prime) == p
    print("Prime", prime, "trace and reciprocal cycles", b, p)
# The 30th power exchanges two blocks internally and fixes the other 30 points.
assert [(l, s.gcd(l, 30), l // s.gcd(l, 30)) for l in [4, 30]] == [
    (4, 2, 2),
    (30, 30, 1),
]
assert (s.discriminant(B.as_expr(), z) % 23) and s.legendre_symbol(
    B.discriminant(), 23
) == -1
assert s.legendre_symbol(-1187, 23) == 1
print("Discriminant characters at 23: trace -1, quartic +1.")
for i in range(1, 4):
    orbit = 2**i * factorial(17) // factorial(17 - i)
    print("Specified real reciprocal pairs", i, "field degree", orbit)
assert 34 * 4 == 136 and 2**3 * 17 * 16 * 15 * 4 * 3 == 391680
print("Minimum degree together: one from each 136, all real 391680.")
