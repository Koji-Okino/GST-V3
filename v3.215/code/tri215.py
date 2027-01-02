"""Symbolic checks for isolated triples and the telescoping series."""
from itertools import combinations, product
from math import prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
limit = Path(__file__).resolve().with_name("limit.py")
if limit.is_file():
    run_path(str(limit))

import sympy as sp


x, z, T = sp.symbols("x z T")
W1 = 1 - x
W2 = W1 * (1 - x**2)
W3 = W2 * (1 - x**3)


def bracket(m):
    return sum(x**i for i in range(m))


def check_triple(ab, bc):
    # a >= b >= c, u = a-b, v = b-c, h = b+c-L > 0.
    # U = x^(2u), V = x^(2v), T = x^(2h); ties set U or V to 1.
    U, V = sp.symbols("U V")
    if ab:
        U = sp.Integer(1)
    if bc:
        V = sp.Integer(1)
    sizes = (U*V, V, sp.Integer(1))  # x^(2(part-c))
    indices = range(3)

    def edge(i, j):
        return T * sizes[i] * sizes[j] / V

    # Normalize by the ordinary partition weight. Each distinct size
    # gives one star. Each unordered pair of sizes gives one pair term.
    D = 1 - prod(edge(i, j) for i, j in combinations(indices, 2))
    S = P = 0
    for i in indices:
        if sizes[i] in sizes[:i]:
            continue
        mult = bracket(sizes.count(sizes[i]))
        rest = [j for j in indices if j != i]
        shift = prod(sizes[j]/sizes[i] for j in rest if j < i)
        S += mult * shift * (1 - prod(edge(i, j) for j in rest))
        for j in range(i + 1, 3):
            if sizes[j] in sizes[i+1:j]:
                continue
            k = 3 - i - j
            tie = sizes[i] == sizes[j]
            factor = mult * bracket(sizes.count(sizes[j]) - int(tie))
            if tie:
                factor *= x / bracket(2)
            # Exponent difference, in units of two, is part_i + 2 part_k - (b + 2c).
            ratio = sizes[i] * sizes[k]**2 / V
            P += factor * ratio * (1 - edge(i, j))

    expected = (U*V)**2 * (T - 1) * (T - x**int(ab)) * (
        T/V - x**(int(bc) + int(ab and bc))
    )
    assert sp.cancel(S - P - D - expected) == 0, (ab, bc)


def check_series():
    # For fixed h, sum the four tie classes with marker z^(2u+v).
    # The factors below include x^(-2u) and the dependence on x^(-2v).
    U = z**2 / (x**2 - z**2)
    V = T*z / (x**2 - z) - z / (1 - z)
    F = (T - 1) * (
        (T - x)*(T - x**2)/W3
        + (T - x)*V/(W2*W1)
        + U*(T - 1)*(T - x)/(W1*W2)
        + U*(T - 1)*V/W1**3
    )

    def f(y):
        return (y - 1)*(y - x)*(y - x**2)

    denominator = W3 * (1 - z) * (1 - z/x) * (1 - z/x**2)
    ratio = (z/x**2)**3
    assert sp.cancel(denominator*F - f(T) + ratio*f(x**2*T)) == 0
    # Multiplication by ratio^h and T = x^(2h) telescope for h >= 1.
    assert f(x**2) == 0


if __name__ == "__main__":
    for ab, bc in product((False, True), repeat=2):
        check_triple(ab, bc)
    print("Isolated triple identities: 4 tie cases")
    check_series()
    print("Geometric sums and telescoping identity: OK")
