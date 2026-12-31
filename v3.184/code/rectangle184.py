"""Finite exact checks of the divided differences in the rectangular construction."""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from fractions import Fraction as Q
from math import factorial, prod


def homogeneous(row, size, weight):
    """Degree weight in the product of size copies of a one-variable series."""
    if size == 1:
        return {(weight,): row[weight]} if row[weight] else {}
    return {
        (i,) + tail: row[i] * coeff
        for i in range(weight + 1)
        if row[i]
        for tail, coeff in homogeneous(row, size - 1, weight - i).items()
    }


def dunkl(poly, i, kappa):
    """Differentiate monomials and divide each transposition difference exactly."""
    out = {}

    def add(term, coeff):
        key = tuple(term)
        out[key] = out.get(key, 0) + coeff

    for exps, coeff in poly.items():
        n = exps[i]
        if n:
            term = list(exps)
            term[i] -= 1
            add(term, n * coeff)
        for j, m in enumerate(exps):
            if n == m:
                continue
            term = list(exps)
            c = (-kappa if n > m else kappa) * coeff
            for u in range(min(n, m), max(n, m)):
                term[i], term[j] = u, n + m - 1 - u
                add(term, c)
    return {term: v for term, v in out.items() if v}


def block(poly, size, kappa):
    for i in range(size):
        poly = dunkl(poly, i, kappa)
    return poly


def row_at(points, power, n):
    """Coefficients of the product of (1-w x)^power over the given points."""
    row = [Q(1)] + [Q(0)] * n
    for x in points:
        base = [Q(1)]
        for j in range(n):
            base.append(base[-1] * (power - j) * (-x) / (j + 1))
        row = [sum(base[i] * row[j-i] for i in range(j+1)) for j in range(n+1)]
    return row


def test(e, m, a, b):
    A, B, kappa = a + 1, b + 1, Q(e, m)
    n = A * B
    q = e*m - A*e - B*m
    assert q > 0
    u = list(range(2, a + 2))
    v = list(range(-b, 0))
    k = row_at(u, kappa, max(n, A+5))
    h = row_at(v, 1, n)
    hk = [sum(k[i] * h[j-i] for i in range(j+1)) for j in range(n+1)]
    # Check the whole output in each tested degree, including nonconstant terms.
    for weight in range(A, A+6):
        assert not block(homogeneous(k, A, weight), A, kappa)
    spec = homogeneous(hk, A, n)
    val = homogeneous(row_at([1], e, n), A, n)
    # Set p_1=t, p_j=0 for j>1, so the one-variable series is exp(-w).
    top = homogeneous([Q((-1)**i, factorial(i)) for i in range(n+1)], A, n)
    for _ in range(B):
        spec = block(spec, A, kappa)
        val = block(val, A, kappa)
        top = block(top, A, kappa)
    target = prod(l + i*kappa - e for l in range(B) for i in range(A))
    assert not spec and val == {(0,)*A: target} and target
    assert top == {(0,)*A: (-1)**n}
    return q, n


if __name__ == "__main__":
    cases = [
        (4, 5, 0, 0), (5, 7, 4, 0), (5, 7, 0, 2), (4, 5, 1, 1),
        (5, 6, 2, 1), (5, 7, 1, 2), (7, 8, 2, 3), (9, 11, 3, 3),
    ]
    print("e m a b q AB")
    for case in cases:
        print(*case, *test(*case))
    print("E(D)K: 48 homogeneous inputs at fixed rational points")
    print("Specialization, evaluation and pure first power: 8/8 rectangles")
