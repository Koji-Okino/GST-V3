"""Proof identities and separate finite tests for simultaneous recurrences."""

from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from functools import cache
from math import factorial, prod
import sympy as S


def symbolic():
    h, r, s, x, y, p, t = S.symbols("h r s x y p t")
    f, N, q = h - r, h - r + s, h - 2 * r
    B = (f + 1) * (r * r - r * s + N)

    def check(v):
        assert S.expand(S.together(v).as_numer_denom()[0]) == 0

    # (9) uses T=-x, X=y-x^2. Integration by parts multiplies by
    # -2x and -3y. Differentiating the power contributes qx and qy.
    check(2 * x * (f + 1) - 2 * x - q * x - h * x)
    check(
        (2 * N - 3 * s + 3) * (y - x * x)
        + 3 * (f + 1) * x * x
        - 3 * y
        - q * y
        - (h - s) * y
        - N * x * x
    )
    c = h / (r - 1)
    check((r - 2) * c * c - (h - s) * c - N + B / (r - 1) ** 2)
    print("Trace multipliers (9) and the order-two exclusion (11) verified")

    z = p * x * y + t * x**3

    def d1(A):
        return y * S.diff(A, x) + 2 * z * S.diff(A, y)

    M4 = d1(z) / 3
    check(3 * M4 - p * y * y - (2 * p * p + 3 * t) * x * x * y - 2 * p * t * x**4)

    def d2(A):
        return z * S.diff(A, x) + 2 * M4 * S.diff(A, y)

    check(
        d1(M4) / 4
        - d2(z) / 3
        + x * (2 * p * p + 9 * t) * (p * x * x * y + t * x**4 - y * y) / 18
    )
    print("Shifted fourth and fifth power sums (12), (16) verified")

    # Evaluate the product rule on x^(r-j-2i) y^i, j=1,2.
    # Factor out x^r and replace y/x^2 by a formal marker w.
    # No invertibility of x in the coefficient algebra is used.
    w = S.Symbol("w")
    U = [1, c, ((h - 2 * p) * c - 2 * t) / (r - 3)]

    def moment(j, i):
        power = r - j - 2 * i
        dx, dy = (y, 2 * z) if j == 1 else (z, 2 * M4)
        tr = h * x if j == 1 else (h - s) * y + N * x * x
        expr = (power * dx - tr) * y**i + dy * S.diff(y**i, y)
        poly = S.Poly(expr.subs({x: 1, y: w}), w)
        assert poly.degree() <= 2
        return sum(poly.nth(k) * U[k] for k in range(3))

    for i in [0, 1]:
        check(moment(1, i))
        A = (
            (r - 2 - 2 * i) * (t * U[i] + p * U[i + 1])
            - (h - s) * U[i + 1]
            - N * U[i]
            + 2 * i * (p * U[i + 1] + (2 * p * p + 3 * t) * U[i] + 2 * p * t * U[i - 1]) / 3
        )
        check(moment(2, i) - A)
    T = ((h - s) * c + N) / (r - 2) - p * c
    check(moment(2, 0).subs(t, T))
    check(
        moment(2, 1).subs(t, T)
        + 2 * B * ((r - 4) * p - 3 * (h - s)) / (3 * (r - 3) * (r - 2) * (r - 1) ** 2)
    )
    P = 3 * (h - s) / (r - 4)
    check(p * c + T - U[2].subs(t, T) - B / ((r - 3) * (r - 2) * (r - 1)))
    check(
        2 * P**2
        + 9 * T.subs(p, P)
        - 9 * (N - 2 * s + 4) * (r**2 - 2 * r * s + 4 * N) / ((r - 4) ** 2 * (r - 2))
    )
    print("Moment equations and both nonvanishing factors (13)-(15), (17) verified")


@cache
def monomials(e, n):
    if e == 1:
        return ((),) if n == 0 else ()
    return tuple(
        (i,) + tail for i in range(1 + n // e) for tail in monomials(e - 1, n - e * i)
    )


@cache
def power(e, u, n):
    # Coefficients of W^(u/e) at weight n, with exponent of x_e first.
    return {
        v: S.ff(S.Rational(u, e), sum(v)) / prod(map(factorial, v)) for v in monomials(e, n)
    }


def reduced(e, m, q, i, k):
    # Project the coefficient and the allowed multiples to the quotient
    # in weight q+i. Preserve the same unknown multipliers across weights.
    n = q + i
    basis = monomials(e, n)

    def col(u, shift):
        weight = sum(j * v for j, v in enumerate(reversed(shift), 2))
        src = power(e, u, n - weight)
        data = {tuple(a + b for a, b in zip(v, shift)): c for v, c in src.items()}
        return [data.get(w, 0) for w in basis]

    rel = [col(m, v) for j in range(1, e) for v in monomials(e, n - m - j)]
    test = [col(q, v) for j in range(2, k + 1) for v in monomials(e, j)]
    test.append(col(q, (0,) * (e - 1)))
    mat = S.Matrix(rel + test).T.to_DM()
    echelon, pivots = mat.rref()
    rank = sum(j < len(rel) for j in pivots)
    return echelon.to_Matrix()[rank : len(pivots), len(rel) :]


def samples():
    cases = [
        (4, 9, 11, 4),
        (4, 6, 2, 3),
        (4, 10, 2, 4),
        (4, 10, 6, 3),
        (4, 6, 7, 4),
        (5, 6, 7, 3),
        (5, 6, 8, 4),
        (5, 6, 9, 3),
        (5, 6, 13, 2),
        (5, 6, 14, 2),
        (5, 6, 19, 1),
        (6, 8, 2, 4),
        (6, 9, 3, 4),
        (6, 7, 3, 4),
    ]
    for e, m, q, expected in cases:
        assert q > 0 and all((q - j * e) % m for j in range(1 + q // e))
        first = 4
        for k in [1, 2, 3]:
            M = S.zeros(0, k)
            for i in range(k + 1, 10):
                M = M.col_join(reduced(e, m, q, i, k))
                if M[:, :-1].rank() < M.rank():
                    break
            else:
                first = k
                break
        assert first == expected, (e, m, q, first, expected)
        print(e, m, q, first if first < 4 else ">3")
    print("Finite recurrence tests through index 9: 14/14")


if __name__ == "__main__":
    symbolic()
    samples()
