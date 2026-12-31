"""The unique e=1 family of Theorem 4."""

import limit
from flint import fmpz_mpoly_ctx, fmpz_poly as Z
from functools import reduce

C = fmpz_mpoly_ctx.get(("x", "t"))
x, t = C.gens()
U = (x - 1) * (x - 3 * t)
V = 2 * x * (x - 3) - U
W = 2 * t * (x - 3) - V
assert U + W == 4 * (1 - t) * x
Y = U * (V + W)
P = x * (x - 3) * U * V * W


def line(a):
    assert a.degrees()[0] <= 0
    return Z([a[0, i] for i in range(a.degrees()[1] + 1)])


def coeff(a, k):
    return Z([a[k, i] for i in range(a.degrees()[1] + 1)])


def test():
    # T-zL where z chosen as nonzero coordinate. at x=1 (U), 0,3,V,W.
    M = []
    for g, z in [(x, Y), (x - 3, V * (U + W)), (x - 1, V * (U + W)), (V, Y), (W, Y)]:
        f = [(x**i) % g for i in range(6)] + [(-z * x**i) % g for i in range(2)]
        for i in range(g.degrees()[0]):
            M.append([coeff(h, i) for h in f])
    M.append([Z([])] * 5 + [Z([1]), Z([]), Z([4])])

    def det(a):
        n = len(a)
        if n == 1:
            return a[0][0]
        return sum(
            (-1) ** j * z * det([r[:j] + r[j + 1 :] for r in a[1:]])
            for j, z in enumerate(a[0])
            if z
        )

    assert not det(M)
    v = [(-1) ** i * det([r[:i] + r[i + 1 :] for r in M[:-1]]) for i in range(8)]
    c = reduce(lambda a, b: a.gcd(b), v)
    r = Z([0, 1])
    assert c == 124416 * r**4 * (r - 1) ** 4
    assert v == [c * coeff(T, i) for i in range(6)] + [
        c * coeff(L, i) for i in range(2)
    ]
    print(
        "Signed cofactors of seven trace rows give T,L with common factor 124416 t^4(t-1)^4."
    )


def lift(a, j=0):
    return C.from_dict({(j, i): v for i, v in enumerate(a.coeffs())})


T = (
    54 * t**2
    + (-90 * t**2 - 18 * t) * x
    + 18 * (t**2 + t) * x * x
    + (18 * t**2 - 78 * t + 100) * x**3
    + (14 * t - 40) * x**4
    + 4 * x**5
)
L = -3 - x
m = 4 * lift(coeff(P, 7)) + (28 * t - 92)
M = P * (4 * x + m)
test()
assert m == 24 * t - 36 and coeff(M, 8) == Z([92, -28]) and coeff(M, 9) == Z([-4])
# At infinity z= -2, the first unit coordinate is W*(U+V).
z = W * (U + V)
assert coeff(z, 4) == Z([-2])
assert coeff(M, 8) - coeff(z, 4) * coeff(T, 4) + coeff(z, 4) ** 2 * coeff(L, 0) == 0
print("Norm including the derivative at infinity gives M=P(4x+24t-36).")
B0 = T * T - 4 * M * L


def minors(data):
    d = Z([1])
    n = len(data[0])
    for _ in range(n - 1):
        assert data[0][0]
        r = data.pop(0)

        def div(x, y):
            k, e = divmod(x, y)
            assert not e
            return k

        data = [
            [div(r[0] * b - f[0] * a, d) for a, b in zip(r[1:], f[1:])] for f in data
        ]
        d = r[0]
    return [r[0] for r in data]


p = [coeff(B0, j) for j in range(11)]
g = [
    [Z([])] * i + a + [Z([])] * (5 - i)
    for a in [
        [(k + 1) * p[k + 1] for k in range(10)],
        [(10 - k) * p[k] for k in range(10)],
    ]
    for i in range(6)
]
# Both partials of the binary decic vanish at infinity.
assert not p[10] and not p[9] and p[8]
assert not any(col[14] for col in g)
y = minors(list(zip(*g)))
assert len(y) == 4 and not y[3]
assert [a.degree() for a in y[:3]] == [44, 44, 43]
print("The X^14 row and its minor vanish identically. Other minor degrees: 44 44 43.")
f = reduce(lambda a, b: a.gcd(b), y[:3])
r = Z([0, 1])
assert f // f.content() == r**12 * (r - 1) ** 6
print("Three nonzero gradient minors have primitive gcd t^12(t-1)^6. Family excluded.")
