"""Check the two integer projections using disjoint nodes and divided differences.

The inputs (26) and the univariate integer resultant routine are shared with
rank133.py.  This file uses negative d and a Newton basis to check every
coefficient against the values obtained by positive-node interpolation.
"""

from contextlib import redirect_stdout
from pathlib import Path
from multiprocessing import get_context
import sys
from hashlib import sha256

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import rank133 as r
from flint import fmpz, fmpz_poly as P, fmpz_mat


def table(A):
    coeff = [P() for _ in range(int(A.degrees()[2]) + 1)]
    for (i, j, k, l), c in A.terms():
        assert i == j == 0
        coeff[k][l] = c
    return [[int(v) for v in f.coeffs()] for f in coeff]


def sylvester(f, g):
    n, m = f.degree(), g.degree()
    rows = [
        [0] * i + list(reversed(h.coeffs())) + [0] * (w - i - 1)
        for h, w in [(f, m), (g, n)]
        for i in range(w)
    ]
    return fmpz_mat(rows).det()


def reconstruct(y):
    # For consecutive integer k, the j-th divided difference at 0,...,j
    # is the leading j-th forward difference divided by j!.
    c = []
    fac = fmpz(1)
    while y:
        q, e = divmod(y[0], fac)
        assert e == 0
        c.append(q)
        fac *= len(c)
        y = [v - u for u, v in zip(y, y[1:])]

    # Newton basis in k = -7-d. Return the product of the factors and
    # the corresponding block of the Newton series, without its prefix.
    def tree(a, b):
        if b == a + 1:
            return P([-7 - a, -1]), P([c[a]])
        mid = (a + b) // 2
        L, F = tree(a, mid)
        R, G = tree(mid, b)
        return L * R, F + L * G

    return tree(0, len(c))[1]


def negative(item):
    i, A, B = item
    N = (5184, 5264)[i]
    p, q = list(map(P, A)), list(map(P, B))

    def sample(v, check=False):
        f = P([c(v) for c in p])
        g = P([c(v) for c in q])
        assert f.degree() == 44 and g.degree() == 45 + i
        value = f.resultant(g)
        if check:
            assert value == sylvester(f, g)
        return value

    F = reconstruct([sample(-7 - k, k == 0) for k in range(N + 1)])
    assert F.degree() == (4965, 5096)[i]
    assert F(7) == sample(7, True) and F(6421) == sample(6421)
    return [int(c) for c in F.coeffs()]


def verify(U, V):
    d = P([0, 1])
    D = (
        d**17
        * (d - 1) ** 401
        * (d - 2) ** 198
        * (d * d - 3 * d + 1) ** 228
        * (d - 4)
        * (d - 3)
        * (d * d - d - 1)
        * (2 * d**3 - 6 * d**2 + 4 * d - 1)
        * (2 * d - 3) ** 2
        * (d * d - d + 1) ** 4
        * (
            16 * d**9
            - 288 * d**8
            + 2164 * d**7
            - 8888 * d**6
            + 21860 * d**5
            - 33128 * d**4
            + 30620 * d**3
            - 16369 * d**2
            + 4421 * d
            - 421
        )
        ** 3
    )
    assert D.degree() == 1116
    u, e = divmod(U, D)
    v, h = divmod(V, D)
    assert not e and not h and u.gcd(v).degree() == 0
    print("Exact division by the degree-1116 product. Residual gcd degree 0.")


def main():
    with redirect_stdout(sys.stderr):
        A, B, C, _ = r.symmetric_equations()
    tasks = [(i, table(A), table(Y)) for i, Y in enumerate((B, C))]
    with get_context("spawn").Pool(2) as pool:
        new = [P(x) for x in pool.map(negative, tasks)]
    with redirect_stdout(sys.stderr):
        positive = r.projections(A, B, C)
    compare(new, positive)


def compare(new, positive):
    assert len(new) == len(positive) == 2
    assert [p.degree() for p in new] == [4965, 5096]
    verify(*new)
    for name, X, Y in zip(("U1", "V1"), new, positive):
        assert X == Y
        # Canonical printout in ascending order with one ASCII space.
        stream = " ".join(str(c) for c in X.coeffs()).encode("ascii")
        print(
            name,
            "coefficients",
            X.degree() + 1,
            "all equal, SHA-256",
            sha256(stream).hexdigest(),
        )


if __name__ == "__main__":
    main()
