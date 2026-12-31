"""Exact, standalone audit of (50)-(55) in Q[u]/(u^2-a*u-b)[w].

Only the Python standard library is used.  The field arithmetic stores
coefficients as pairs of rational numbers.  Reduction of quadratics in v
is derived by interpolation of the original polynomials, then checked by
the identity delta*F = f0 + f1*v + c2*(delta*v^2 - n).
"""

from fractions import Fraction as Q
from itertools import zip_longest
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def audit(a, b, expected):
    disc = a * a + 4 * b
    assert disc < 0 or isqrt(disc) ** 2 != disc
    zero = (Q(0), Q(0))

    def pair(x):
        if isinstance(x, tuple):
            p, q = x
            return Q(p), Q(q)
        return Q(x), Q(0)

    def plus(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def times(x, y):
        p, q = x
        r, s = y
        return (p * r + b * q * s, p * s + q * r + a * q * s)

    def inv(x):
        p, q = x
        norm = p * (p + a * q) - b * q * q
        assert norm
        y = ((p + a * q) / norm, -q / norm)
        assert times(x, y) == pair(1)
        return y

    class P:
        def __init__(self, coeffs):
            v = list(map(pair, coeffs))
            while v and v[-1] == zero:
                v.pop()
            self.c = tuple(v)

        @property
        def deg(self):
            return len(self.c) - 1

        def __bool__(self):
            return bool(self.c)

        def __eq__(self, z):
            return self.c == poly(z).c

        def __add__(self, z):
            return P(
                plus(x, y) for x, y in zip_longest(self.c, poly(z).c, fillvalue=zero)
            )

        __radd__ = __add__

        def __neg__(self):
            return P((-p, -q) for p, q in self.c)

        def __sub__(self, z):
            return self + (-poly(z))

        def __rsub__(self, z):
            return poly(z) + (-self)

        def __mul__(self, z):
            z = poly(z)
            out = [zero] * (self.deg + z.deg + 1)
            for i, x in enumerate(self.c):
                for j, y in enumerate(z.c):
                    out[i + j] = plus(out[i + j], times(x, y))
            return P(out)

        __rmul__ = __mul__

        def __pow__(self, k):
            assert isinstance(k, int) and k >= 0
            r = poly(1)
            for _ in range(k):
                r *= self
            return r

        def __divmod__(self, divisor):
            g = poly(divisor)
            assert g
            lc = inv(g.c[-1])
            r, q = self, poly(0)
            while r.deg >= g.deg:
                old = r.deg
                step = P([zero] * (old - g.deg) + [times(r.c[-1], lc)])
                q += step
                r -= step * g
                assert r.deg < old
            assert self == g * q + r
            return q, r

        def __truediv__(self, g):
            q, r = divmod(self, g)
            assert not r
            return q

        def diff(self):
            return P((i * p, i * q) for i, (p, q) in enumerate(self.c) if i)

        def at(self, x):
            r = poly(0)
            for c in reversed(self.c):
                r = r * x + poly(c)
            return r

        def __str__(self):
            return "[" + ", ".join(f"({x},{y})" for x, y in self.c) + "]"

    def poly(x):
        return x if isinstance(x, P) else P([x])

    def gcd(F, G):
        orig = [F, G]
        while G:
            F, G = G, divmod(F, G)[1]
        assert F
        g = F / F.c[-1]
        assert all(not divmod(p, g)[1] for p in orig)
        return g

    u, w = poly((0, 1)), P([0, 1])
    assert u**2 == a * u + b
    t = (1 + u**2) / (2 * u - 1)
    assert u * t * (2 - t) * (2 * u - 1)
    assert not (1 + u**2 + t - 2 * u * t)
    assert not ((u**2 - 1) * t**2 + 2 * u * (1 - u) * t - 1)
    delta, n = w * (2 - t * w), -(u**2)

    def original(v):
        v = poly(v)
        B = (v**2 - 1) * w**2 + 2 * v * (1 - v) * w - 1
        b0 = 1 + v**2 + (1 - 2 * v) * w
        M = u**2 * t * (2 - t * w) + v**2
        N = v**2 * w * (2 - t * w) + u**2
        C = u**2 + v**2 - (u + v) * t * w + t + w
        L = (2 - t) * (2 * u**2 * C - M) - u**2 * b0
        return B, L, M, N

    def reduce_v(i):
        f = lambda v: original(v)[i]
        c0 = f(0)
        c1 = (f(1) - f(-1)) / 2
        c2 = (f(1) + f(-1)) / 2 - c0
        p0, p1 = delta * c0 + n * c2, delta * c1
        # Identity of polynomials of degree at most two in v.
        for v in (0, 1, -1, 2):
            assert delta * f(v) == p0 + p1 * v + c2 * (delta * v * v - n)
        return p0, p1

    j0, j1 = reduce_v(0)
    l0, l1 = reduce_v(1)
    m0, m1 = reduce_v(2)
    assert reduce_v(3) == (0, 0)
    G = t * delta * (2 - t * w) - 1
    assert m0 == u**2 * G and not m1
    assert j0 == n * w * (w - 2) - delta * (w**2 + 1)
    assert j1 == 2 * w * delta
    assert l0 == delta * (
        (2 - t) * u**2 * (2 * (u**2 - u * t * w + t + w) - t * (2 - t * w))
        - u**2 * (1 + w)
    ) + n * ((2 - t) * (2 * u**2 - 1) - u**2)
    assert l1 == 2 * u**2 * w * (t - 1) ** 2 * delta
    assert not j0.at(0)
    R = (j0**2 - 4 * n * w**2 * delta) / (w**2)
    J = delta * l0**2 - n * l1**2
    I = j1 * l0 - j0 * l1
    # Norms of the linear remainders by determinant of multiplication
    # in the basis (1,v), multiplied by delta to avoid denominators.
    assert delta * w**2 * R == delta * j0 * j0 - n * j1 * j1
    assert J == delta * l0 * l0 - n * l1 * l1
    assert G.deg == 3 and gcd(G, G.diff()) == 1 and gcd(G, delta) == 1
    assert R.deg == 6
    gm = gcd(G, R * J)
    gb = gcd(R, R.diff() * G * delta * I)
    good = R / gb
    assert gcd(good, gb) == 1
    assert gcd(good, good.diff() * G * delta * I) == 1
    assert (gm.deg, gb.deg) == expected
    extra = 0
    if (a, b) == (1, 1):
        assert t == u and gm == w - u
        B0, L0, M0, N0 = [p.at(u) for p in original(-u)]
        assert B0 == L0 == -4 * (u + 1) and B0 and not M0 and not N0
        assert G.at(u) == 0 and G.diff().at(u)
        extra = 1
    print(f"u^2={a}*u + ({b}), t={t}")
    print("  gM", gm, "gB", gb)
    print("  degrees", gm.deg, gb.deg, "G squarefree and gcd(R/gB,gB)=1")
    print("  per root M, B, extra", 2 * (G.deg - gm.deg), good.deg, extra)
    return 2 * (G.deg - gm.deg) + extra, good.deg


rows = [audit(2, -2, (1, 2)), audit(1, 1, (1, 3)), audit(1, -1, (0, 0))]
counts = [2 * sum(column) for column in zip(*rows)]
assert counts == [30, 26]
print(
    "Over all six roots, M side", counts[0], "B side", counts[1], "total", sum(counts)
)
