"""Four torus charts after structured perturbations. Exact polynomial checks."""

import limit
from sympy import (
    symbols,
    expand,
    Poly,
    gcd,
    discriminant,
    cancel,
    prod,
    factor,
    Matrix,
    resultant,
    Rational,
    QQ,
)

u, v, t, w, z = coords = symbols("u v t w z")
L, r = symbols("L r")
a = 1 + u**2 + (1 - 2 * u) * t
b = 1 + v**2 + (1 - 2 * v) * w
A = (u**2 - 1) * t**2 + 2 * u * (1 - u) * t - 1
B = (v**2 - 1) * w**2 + 2 * v * (1 - v) * w - 1
M = u**2 * t * (2 - t * w) + v**2
N = v**2 * w * (2 - t * w) + u**2
d = 2 - t + z * (2 - w)
K = a - z * b
h = A + z**2 * B + 2 * z * (u**2 + v**2 - (u + v) * t * w + t + w)


def rows(items):
    k, g, A, B, M, N, a, d = items
    X, Y = u**2 * A + z * M, v**2 * z * B + N
    D = u**2 - v**2 * z
    return k, g, X + Y, A * N - z * B * M, a * D + d * X, a * D - d * Y


def supp(expr):
    return set(Poly(expr, *coords).monoms())


base = K, h, A, B, M, N, a, d


# Upper supports use positive coefficients to avoid cancellation.
def positive(poly):
    return sum(prod(x**i for x, i in zip(coords, m)) for m in supp(poly))


k, g, A, B, M, N, a, d = map(positive, base)
X, Y = u**2 * A + z * M, v**2 * z * B + N
D = u**2 + v**2 * z
top = k, g, X + Y, A * N + z * B * M, a * D + d * X, a * D + d * Y
assert [len(supp(f)) for f in top[:5]] == [8, 16, 14, 30, 32]

normals = [(0, 0, 1, -1, 1), (0, 1, 6, -4, 4), (1, 0, 0, 0, 2), (1, 0, 1, 0, 2)]
charts = [(u, v, 1, L, r), (u, 1, L, w, r), (1, v, t, w, r), (1, v, L, w, r)]
heights = [
    (1, 2, 2, 2, 3, 2),
    (6, 12, 12, 12, 18, 12),
    (2, 4, 4, 4, 6, 4),
    (2, 4, 6, 6, 8, 4),
]
Bh = w**2 + v * w
B0 = w**2 * (v**2 + 1) - 2
special = [
    (
        t - z * v**2,
        t**2 - z**2,
        t**2 * (u**2 - 1),
        1,
        t * u**2 * (t * w - 1),
        u**2,
        t,
        0,
    ),
    (
        t * u - z * v**2,
        t**2 * (u**2 - 1),
        t**2,
        1,
        -(t**2) * u**2 * w,
        u**2 + t * v**2 * w**2,
        t,
        0,
    ),
    (
        2 * u**2 - z * v**2,
        2 * z * u**2 + z**2 * Bh,
        u**2 * t * (t - 1),
        B0,
        u**2 * t * (t * w - 2),
        u**2,
        u**2,
        0,
    ),
    (
        t * u - z * v**2,
        t**2 * u**2 + z**2 * Bh,
        t**2 * u**2,
        B0,
        -(u**2) * t**2 * w,
        u**2,
        u**2,
        0,
    ),
]
f1 = t * (t - 1)
f2 = r * t * (t * w - 2)
expected = [
    (
        1 - r * v**2,
        1 - r**2,
        u**2 * (u**2 - 1 + r * (L - 1)),
        u**2 * (u**2 - 1 - r * (L - 1)),
        -r * v**2,
    ),
    (
        L * u - r,
        L**2 * (u**2 - 1),
        u**2 * L**2 * (1 - w * r),
        L**2 * (u**2 + L * w**2 + r * u**2 * w),
        -L * r,
    ),
    (2 - r * v**2, 2 * r + r**2 * Bh, f1 + f2, f1 - B0 * f2, 1 - r * v**2),
    (
        L - r * v**2,
        L**2 + r**2 * Bh,
        L**2 * (1 - w * r),
        L**2 * (1 + w * r * B0),
        1 - r * v**2,
    ),
]


def wt(m, n):
    return sum(i * j for i, j in zip(m, n))


def leading(poly, n, chart, weight):
    return sum(
        c * prod(x**i for x, i in zip(chart, m))
        for m, c in Poly(poly, *coords).terms()
        if wt(m, n) == weight
    )


for i, n in enumerate(normals):
    actual = tuple(max(wt(m, n) for m in supp(f)) for f in top)
    assert actual == heights[i]
    assert all(
        not part or supp(part) <= supp(origin) for part, origin in zip(special[i], base)
    )
    parts = rows(special[i])
    for j, expected_value in zip((0, 1, 2, 3, 5), expected[i]):
        assert expand(leading(parts[j], n, charts[i], actual[j]) - expected_value) == 0
    print("Chart", i + 1, "heights", actual, "drop", actual[4] - actual[5])

for i, var in [(0, (u, v, L, r)), (1, (u, L, w, r))]:
    k, g, H, T, C = expected[i]
    jac = factor(Matrix([k, g, H, T]).jacobian(var).det())
    if i == 0:
        for U, R in [(1, 1), (-1, 1), (1, -1), (-1, -1)]:
            point = {u: U, r: R, L: 1}
            fn = lambda f: Poly(expand(f.subs(point)), v).rem(Poly(v**2 - R, v))
            assert all(fn(f).is_zero for f in (k, g, H, T))
            assert fn(jac * C).gcd(Poly(v**2 - R, v)).degree() == 0
    else:
        for U in [1, -1]:
            point = {u: U, L: Rational(-1, 2), r: Rational(-U, 2), w: -2 * U}
            assert all(f.subs(point) == 0 for f in (k, g, H, T))
            assert (jac * C).subs(point) != 0
    print("Chart", i + 1, "simple points", [8, 2][i])

k, g, H, T, C = expected[2]
jac3 = factor(Matrix([k, g, H, T]).jacobian([v, t, w, r]).det())
extra = v**2 + 2 * v + 4
assert discriminant(extra, v) == -12
assert gcd(extra, v * (4 * v**2 + 3)) == 1
for poly in (k, g, H, T, jac3 * C):
    num, den = cancel(poly.subs({t: 1, w: 2, r: 2 / v**2})).as_numer_denom()
    assert gcd(den, extra) == 1
    if poly == jac3 * C:
        assert gcd(num, extra) == 1
    else:
        assert not Poly(num, v).rem(Poly(extra, v))
print("Chart 3 extra branch: two simple points.")

Z = 1 - w**2
for i in (1, 2):
    k, g, H, T, C = expected[i + 1]
    m = Z**i + w ** (2 * i + 2)
    F = expand(m**2 - w ** (4 * i) * Z)
    disc = discriminant(F, w)
    assert disc == [3504384, 16495814742016][i - 1]
    assert gcd(F, w * Z * (Z + 4 * w**2) * (Z + 2 * w**3) * (w - 2) * (w**3 - Z)) == 1
    assert expand(resultant(B0 + 1, v ** (2 * i) + Bh, v) - F) == 0
    V = -m / w ** (2 * i + 1)
    mapping = (
        {v: V, r: 2 * w**2 / Z, t: (Z + 4 * w**2) / (Z + 2 * w**3)}
        if i == 1
        else {v: V, r: 1 / w, L: Z / w**3}
    )
    jac = factor(Matrix([k, g, H, T]).jacobian([v, t if i == 1 else L, w, r]).det())
    for j, G in enumerate((k, g, H, T, jac * C)):
        # Arithmetic modulo F keeps the determinant check small.
        modulus = Poly(F, w, domain=QQ)
        images = []
        variables = [v, t if i == 1 else L, w, r]
        for variable in variables:
            num, den = mapping.get(variable, variable).as_numer_denom()
            images.append(
                (Poly(num, w, domain=QQ) * Poly(den, w, domain=QQ).invert(modulus)).rem(
                    modulus
                )
            )
        total = Poly(0, w, domain=QQ)
        for powers, coeff in Poly(G, *variables).terms():
            term = Poly(coeff, w, domain=QQ)
            for image, power in zip(images, powers):
                term = (term * image**power).rem(modulus)
            total += term
        if j == 4:
            assert total.gcd(modulus).degree() == 0
        else:
            assert total.is_zero
    print("Chart", i + 2, "degree", Poly(F, w).degree(), "discriminant", disc)

counts = [8, 2, 10, 12]
units = [(p - c) * n for n, (*_, p, c) in zip(counts, heights)]
assert units == [8, 12, 20, 48] and sum(units) == 88
print("Units", units, "total", sum(units), "new bound", 590 - sum(units))
