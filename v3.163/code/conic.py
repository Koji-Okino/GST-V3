"""The constant-column conic for 000002223221220."""

import limit
import sympy as s

def verify_identities():
    # In (23), clear the common factor T. No sign assumptions enter.
    x = s.symbols("x1:4")
    H = s.Symbol("H")
    cyc = [(i, (i + 1) % 3, (i + 2) % 3) for i in range(3)]
    P = [x[j] + x[k] - H for i, j, k in cyc]
    S = [v * (v - H) for v in x]
    Q = 5 * H**2 - 5 * sum(v**2 for v in P) + 6 * sum(P[j] * P[k] for i, j, k in cyc)
    for i, j, k in cyc:
        assert s.expand(S[i] + (sum(S) + Q/4)/2 - P[j] * P[k]) == 0
    assert s.expand(2 * sum(S) + Q/4 - (sum(P)**2 - H**2)/4) == 0

    # Normalize the cross product as in (27).
    f, g = s.symbols("f1:4"), s.symbols("g1:4")
    X = [f[j] * g[k] - g[j] * f[k] for i, j, k in cyc]
    S = [X[i]**2 * f[i] * g[i] for i in range(3)]
    Z = s.prod(X)
    for i, j, k in cyc:
        assert s.expand(2*X[i]*X[j]*f[i]*g[j] - (S[k]-S[i]-S[j]+Z)) == 0
    assert s.expand(2*sum(v**2 for v in S) - sum(S)**2 - Z**2) == 0

    # Check (31) and (42) modulo the normalized relation, after clearing N.
    A, B, z, u, v, w = s.symbols("A B z u v w")
    S = [u, v, w]
    e = sum(S)
    C = [2*A*y + A*e + B*z for y in S]
    E = 2*A*e + B*z
    P = B*E + A**2*z
    rel = z**2 - (2*sum(y**2 for y in S) - e**2)
    for i, j, k in cyc:
        D = C[i]*(C[k]+C[j]) - C[j]*C[k]
        assert s.rem(D - P*z - 4*A*S[i]*(3*A*e - 2*A*S[i] + B*z), rel, z) == 0
        assert s.rem(D**2 - 8*A*S[i]*s.prod(C) - z**2*P**2 + 64*A**3*E*u*v*w, rel, z) == 0


verify_identities()
print("Identities (23), (27), (31) and (42) verified symbolically.")

r, u, v, d, e, x = s.symbols("r u v d e x")
t = (3 - r) / (1 - 3 * r)
A, R, D = r**2 - 1, r**2 - r + 1, 3 * r**2 - 2 * r + 3
M = s.Matrix([[1, 1, -r], [-r, -t, -1 / r], [-1 / r, -1 / t, 1]])
assert s.cancel(M.det() + (r + 1) * R * D / (r**2 * (r - 3))) == 0
z = [u, v, -u - v]
nu = [
    (z[i - 2] * z[i - 1] * ((1 - 3 * r) * z[i - 2] + r * (r - 3) * z[i - 1])) ** 2
    for i in range(3)
]
U = [
    (r + 1) * u**2 - 2 * (r - 1) * u * v + (r - 1) ** 2 * v**2,
    2
    * (
        (3 * r - 1) * (r - 1) * u**2
        + (3 * r - 1) * (r + 1) * u * v
        + (r + 1) ** 2 * v**2
    ),
    r * (r + 1) * u**2 + 4 * r * u * v + (r + 1) * v**2,
]
V = [D * (u**2 + u * v) - A * v**2, v**2, u**2 + 3 * u * v + 3 * v**2]
c = [
    -r * (r - 1) / (2 * (3 * r - 1) * R * D),
    -(r - 3) * (r + 1) / D,
    -r * (r - 1) / (2 * (3 * r - 1) * R),
]
y = s.Matrix([c[i] * V[i] * U[i - 2] * U[i - 1] for i in range(3)])
assert all(s.cancel(a - b) == 0 for a, b in zip(M * y, nu))
print("Conic: three columns and their pullbacks verified.")

L = s.Matrix(
    [
        [
            s.expand((U[j] * V[j - 2] * V[j - 1]).subs(u, 1)).coeff(v, i)
            for j in range(3)
        ]
        for i in range(7)
    ]
)
I = [0, 2, 6]
assert s.factor(L[I, :].det()) == 2 * (r - 1) ** 2 * (r + 1) * (3 * r - 1) ** 3 * R * D
p = (5 * r - 3) / (2 * (r - 1))
assert all(s.cancel(L[1, j] - 2 * p * L[0, j]) == 0 for j in range(3))
G = 1 + p * v + d * v**2 + e * v**3
W = L.row_join(s.Matrix([s.expand(G**2).coeff(v, i) for i in range(7)]))


def minor(i):
    return s.factor(W[[0, 2, i, 6], :].det(method="domain-ge"))


T, h, a = (
    7 * r**3 - 19 * r**2 + 21 * r - 17,
    (3 * r - 1) * (7 * r**2 - 10 * r + 15),
    3 * r**2 - 6 * r + 7,
)
d0 = (h - 8 * e * A * (r - 1)) / (4 * (r - 1) * a)
assert s.cancel(minor(3) + 2 * (3 * r - 1) ** 3 * R * D * (r - 1) * a * (d - d0)) == 0
assert (
    s.cancel(
        minor(5).subs(d, d0) - e * A * (3 * r - 1) ** 3 * R * D * (2 * e * T - h) / a
    )
    == 0
)
e1 = h / (2 * T)
d1 = e1 * (r - 3) / (2 * (r - 1))
assert s.cancel(d0.subs(e, e1) - d1) == 0
q = 21 * r**3 - 41 * r**2 + 47 * r - 19
qstar = 19 * r**3 - 47 * r**2 + 41 * r - 21
assert s.cancel(1 - p + d1 - e1 + (3 * r - 1) * q / (4 * (r - 1) * T)) == 0
assert (
    s.cancel(
        minor(4).subs({e: e1, d: d1})
        + (r + 1)
        * (3 * r - 1) ** 3
        * R
        * D
        * (7 * r**2 - 2 * r + 7)
        * q
        * qstar
        / (8 * T**2)
    )
    == 0
)
print("Three minors give the two reciprocal cubics.")

for Q in [q, qstar]:
    assert s.Poly(Q, r).is_irreducible and s.Poly(Q, r).count_roots() == 1

    def rem(y):
        num, den = s.cancel(y).as_numer_denom()
        return s.rem(num * s.invert(den, Q, r), Q, r)

    col = W[:, -1].subs({e: rem(e1), d: rem(d1)})
    coeffs = [rem(y) for y in L[I, :].inv() * col[I, :]]
    assert all(rem(y) == 0 for y in L * s.Matrix(coeffs) - col)
    k, j = [rem(coeffs[i] * c[i] / (coeffs[1] * c[1])) for i in [0, 2]]
    b = M * s.Matrix([k * (1 - x), x, j * x * (x - 1)])
    b = [sum(rem(a) * x ** m[0] for m, a in s.Poly(y, x).terms()) for y in b]
    if Q == q:
        assert rem(s.resultant(b[0], b[1], x)) == 0
        print("First cubic: the conic contains the third vertex.")
    else:
        disc = rem(s.discriminant(b[2], x))
        assert 1479200 * disc == -105317817 * r**2 + 98585337 * r - 74588814
        assert s.discriminant(disc, r) < 0
        print("Second cubic: negative third row discriminant.")
