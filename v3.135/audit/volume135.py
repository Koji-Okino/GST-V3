"""Independent check of mixed volumes, via incremental triangulation.

For a hull H of selected vertices, refine H by coning any new vertex onto
its strictly visible boundary simplices. Each such cone adds an absolute
determinant to normalized volume. The new boundary removes the visible
facets and adds cones on horizon ridges, found by incidence parity.
All supporting halfspaces are checked by maximizing on the summands
separately. Once none can be violated, the hull is the whole Minkowski sum.
"""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import limit
from itertools import combinations
from functools import lru_cache
from math import gcd, factorial
from flint import fmpz_mat


def supports():
    from sympy import symbols, Poly

    u, v, t, w, z = xs = symbols("u v t w z")
    a, b = 1 + u**2 + t * (1 - 2 * u), 1 + v**2 + w * (1 - 2 * v)
    A, B = (
        (u**2 - 1) * t**2 + 2 * u * t * (1 - u) - 1,
        (v**2 - 1) * w**2 + 2 * v * w * (1 - v) - 1,
    )
    M, N = u**2 * t * (2 - t * w) + v**2, v**2 * w * (2 - t * w) + u**2
    d = 2 - t + z * (2 - w)

    def supp(e):
        return set(Poly(e, *xs).monoms())

    K = supp(a - z * b)
    h = supp(A + B * z**2 + 2 * z * (u**2 + v**2 - (u + v) * t * w + t + w))
    X = supp(u**2 * A) | supp(z * M)
    Y = supp(v**2 * z * B) | supp(N)

    def plus(P, Q):
        return {tuple(a + b for a, b in zip(p, q)) for p in P for q in Q}

    H = X | Y
    T = plus(supp(A), supp(N)) | plus(supp(z * B), supp(M))
    P = plus(supp(a), supp(u**2 - v**2 * z)) | plus(supp(d), X)

    # Project from Delta = 0 by multiplying the substitutions by v^4.
    def project(F):
        return {(i + 2 * r, j + 4 - 2 * r, k, l) for i, j, k, l, r in F}

    return [K, h, H, T, P], [project(F) for F in [K, h, X, Y]]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def volume(blocks):
    d = len(next(iter(blocks[0])))

    # Lexicographic tie-breaking picks a vertex on each maximizing face.
    @lru_cache(maxsize=None)
    def extreme(n):
        def best(block):
            return max(block, key=lambda x: (dot(x, n), x))

        return tuple(map(sum, zip(*map(best, blocks))))

    V = [extreme((0,) * d)]
    # Pick a full-dimensional simplex in the sum.
    for step in range(d):
        rows = [[a - b for a, b in zip(x, V[0])] for x in V[1:]]
        ker, _ = (fmpz_mat(rows) if rows else fmpz_mat(0, d)).nullspace()
        n = tuple(int(ker[i, 0]) for i in range(d))
        assert any(n)
        p = extreme(n)
        if dot(p, n) == dot(V[0], n):
            p = extreme(tuple(-k for k in n))
        assert dot(p, n) != dot(V[0], n)
        V.append(p)
    total = abs(int(fmpz_mat([list(p) + [1] for p in V]).det()))
    assert total
    center = tuple(map(sum, zip(*V)))
    # A boundary simplex stores the affine normal including the offset,
    # kept at cofactor scale so evaluation produces normalized volume.
    faces = {}

    def add_face(I):
        rows = [list(V[i]) + [1] for i in I]
        coeff = tuple(
            (-1) ** i * int(fmpz_mat([r[:i] + r[i + 1 :] for r in rows]).det())
            for i in range(d + 1)
        )
        test = dot(coeff, center + (d + 1,))
        assert test
        if test > 0:
            coeff = tuple(-a for a in coeff)
        n = coeff[:-1]
        k = gcd(*n)
        candidate = extreme(tuple(a // k for a in n))
        gap = dot(coeff, candidate + (1,))
        assert gap >= 0
        faces[I] = (coeff, candidate if gap else None)

    for I in combinations(range(d + 1), d):
        add_face(I)
    # Every facet with a strictly positive gap gives a new vertex.
    # The finite vertex set and strict growth imply termination.
    while True:
        p = next((q for _, q in faces.values() if q is not None), None)
        if p is None:
            break
        assert p not in V
        visible = []
        x = p + (1,)
        for I, (n, q) in faces.items():
            if q is None:
                continue
            vol = dot(n, x)
            if vol > 0:
                total += vol
                visible.append(I)
        assert visible
        horizon = set()
        for I in visible:
            del faces[I]
            horizon.symmetric_difference_update(combinations(I, d - 1))
        V.append(p)
        for J in sorted(horizon):
            add_face(J + (len(V) - 1,))
    return total, len(V)


def check(blocks, expected):
    d = len(blocks)
    sizes = list(map(len, blocks))
    print("Support sizes", sizes)
    assert sizes == {5: [8, 16, 14, 30, 32], 4: [7, 16, 7, 7]}[d]
    print("Summands (one-based), vertices, normalized volume")
    subtotals = []
    for k in range(1, d + 1):
        subtotal = 0
        for I in combinations(range(d), k):
            val, count = volume([blocks[i] for i in I])
            subtotal += val
            print("".join(str(i + 1) for i in I), count, val, flush=True)
        subtotals.append(subtotal)
    total = sum((-1) ** (d - i) * v for i, v in enumerate(subtotals, 1))
    print("subtotals", subtotals, "total", total, "mixed volume", total // factorial(d))
    assert (
        subtotals
        == {5: [1815, 176425, 1530305, 3464155, 2211660], 4: [161, 5099, 20527, 17941]}[
            d
        ]
    )
    assert total == factorial(d) * expected


if __name__ == "__main__":
    main, projected = supports()
    check(main, 860)
    check(projected, 98)
