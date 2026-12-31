"""Check (56) by splitting (50) over Q and (59) by implicit differentiation."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import limit  # Address space guard, and require assertions.
import sympy as S

# A quotient by (m^k) has dimension dim D - rank(m^k).
# Retain the full Jacobian even for the M and B subcalculations.
from itertools import product

u, t, v, w = S.symbols("u t v w")
xs = (w, v, t, u)


def f(u, t):
    return u**2 + 1 + t - 2 * u * t, ((u - 1) * t) * ((u + 1) * t - 2 * u) - 1


a, A = f(u, t)
b, B = f(v, w)
C = u**2 + v**2 - (u + v) * t * w + t + w
M = u**2 * t * (2 - t * w) + v**2
N = v**2 * w * (2 - t * w) + u**2
J = S.Matrix([a, A, N, M * B]).jacobian([u, t, v, w]).det(method="berkowitz")
L = (2 - t) * (2 * u**2 * C - M) - u**2 * b


def basis(polys):
    G = S.groebner(polys, *xs, domain="QQ", order="grevlex", method="buchberger")
    mons = [h.LM(order=G.order).exponents for h in G.polys]
    ds = [min(m[i] for m in mons if m[i] == sum(m)) for i in range(len(xs))]
    n = sum(
        1
        for e in product(*[range(d) for d in ds])
        if not any(all(t >= s for t, s in zip(e, m)) for m in mons)
    )
    return G, n


dims = []
for q in (u**2 - 2 * u + 2, u**2 - u - 1, u**2 - u + 1):
    for label, mult in [("BM", M * B), ("M", M), ("B", B)]:
        polys = [a, q, N, mult]
        G, n = basis(polys)

        def reduced(expr):
            return G.reduce(expr.expand())[1]

        h = reduced(reduced(J) * reduced(L))
        ns = [basis(polys + [p])[1] for p in [h, reduced(h * h)]]
        assert ns[0] == ns[1]
        dims.append((n, ns[0], n - ns[0]))
        print(q, label, "dimension, quotient by m or m^2, rank", *dims[-1])
assert [sum(x[k] for x in dims[::3]) for k in range(3)] == [70, 14, 56]
assert [sum(x[2] for x in dims[j::3]) for j in (1, 2)] == [30, 26]
print("Full algebra 70, ranks 56 and 56. M and B contributions 30 and 26.")

# Write the linear system over Q[alpha]/(alpha^2-alpha-1) as rational blocks.
s = S
u, v, t, w, c, e, z = s.symbols("u v t w c e z")
alpha = s.symbols("alpha")


def pair(i, j):
    return i**2 + 1 + j - 2 * i * j, (i - 1) * j * ((i + 1) * j - 2 * i) - 1


a, A = pair(u, t)
b, B = pair(v, w)
M = u**2 * t * (2 - t * w) + v**2
N = v**2 * w * (2 - t * w) + u**2
C = u**2 + v**2 - (u + v) * t * w + t + w
V = u**2 * c + M
F = s.Matrix(
    [
        a - z * b,
        A - z * c,
        N - z * e,
        z * c * e - B * M,
        b * (u**2 - v**2 * z) + (2 - t + z * (2 - w)) * V,
        V + v**2 * B + e,
        c + 2 * C + z * B,
    ]
)
at = {
    u: alpha,
    v: alpha,
    t: alpha,
    w: alpha - 2,
    c: -8 * alpha - 4,
    e: 14 * alpha + 8,
    z: 0,
}
red = lambda x: s.rem(x.subs(at), alpha**2 - alpha - 1, alpha)
assert not any(F.applyfunc(red))
J = F.jacobian([u, v, t, w, c, e, z]).applyfunc(red)
R = J.applyfunc(lambda x: x.coeff(alpha, 0))
T = J.applyfunc(lambda x: x.coeff(alpha, 1))
U = s.Matrix.vstack(s.Matrix.hstack(R, T), s.Matrix.hstack(T, R + T))
cols = [*range(6), *range(7, 13)]
d = U.extract(cols, cols).inv() * (-U.extract(cols, [6]))
x = U.extract([6, 13], cols) * d + U.extract([6, 13], [6])
a0 = x[0] + alpha * x[1]
assert red(a0 * (-128 * alpha - 96) + 18432 * alpha + 11264) == 0
print("lambda derivative", a0, "norm", red(a0 * a0.subs(alpha, 1 - alpha)))

assert a0 == 64 * alpha + 32 and red(a0 * a0.subs(alpha, 1 - alpha)) == -1024
