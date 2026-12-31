"""Lengths and reducedness of the four boundary schemes over Q.

The inverse variable p cuts out the torus.  No splitting into branches
and no chosen parametrization of the boundary points are needed.
"""

import limit
from itertools import product
from math import prod

from sympy import Matrix, Poly, QQ, groebner, symbols

u, v, t, w, r, L, p = symbols("u v t w r L p")
J = w * (w + v)
B = w**2 * (1 + v**2) - 2
U, V = t * (t - 1), r * t * (t * w - 2)
charts = [
    (
        (u, v, L, r),
        (
            1 - r * v**2,
            1 - r**2,
            u**2 * (u**2 - 1 + r * (L - 1)),
            u**2 * (u**2 - 1 - r * (L - 1)),
        ),
        -r * v**2,
    ),
    (
        (u, L, w, r),
        (
            L * u - r,
            L**2 * (u**2 - 1),
            L**2 * u**2 * (1 - w * r),
            L**2 * (u**2 + L * w**2 + r * u**2 * w),
        ),
        -L * r,
    ),
    (
        (v, t, w, r),
        (2 - r * v**2, 2 * r + r**2 * J, U + V, U - B * V),
        1 - r * v**2,
    ),
    (
        (v, L, w, r),
        (L - r * v**2, L**2 + r**2 * J, L**2 * (1 - w * r), L**2 * (1 + w * r * B)),
        1 - r * v**2,
    ),
]


def check(vs, rows, C):
    variables = (p, *vs)
    ideal = rows + (p * prod(vs) - 1,)
    G = groebner(ideal, *variables, order="grevlex", domain=QQ)
    assert G.is_zero_dimensional
    H = G.fglm("lex")
    assert all(H.reduce(f)[1] == 0 for f in ideal)
    # Enumerate the complement of the initial ideal in a box bounded
    # by the minimal pure leading powers of the five variables.
    lm = [f.monoms(order="lex")[0] for f in H.polys]
    limits = [
        min(m[i] for m in lm if m[i] and sum(m) == m[i]) for i in range(len(variables))
    ]
    basis = [
        m
        for m in product(*(range(a) for a in limits))
        if not any(all(x >= y for x, y in zip(m, n)) for n in lm)
    ]
    monomials = [prod(x**a for x, a in zip(variables, m)) for m in basis]

    def multiplication(F):
        cols = []
        F = H.reduce(F)[1]
        for b in monomials:
            coeff = Poly(H.reduce(b * F)[1], *variables, domain=QQ).as_dict()
            assert coeff.keys() <= set(basis)
            cols.append([coeff.get(m, 0) for m in basis])
        return Matrix(cols).T

    # A simple spectrum of a single multiplication operator forces at
    # least dim(A) distinct geometric points. Thus each local length is 1.
    operator = multiplication(sum(i * x for i, x in enumerate(vs, 1)))
    f = operator.charpoly()
    assert f.degree() == len(basis) and f.gcd(f.diff()).degree() == 0
    norm = multiplication(C).det()
    assert norm != 0
    return len(basis), norm


if __name__ == "__main__":
    lengths = []
    for i, chart in enumerate(charts, 1):
        n, norm = check(*chart)
        lengths.append(n)
        print("Chart", i, "length", n, "simple spectrum, norm(C)", norm)
    assert lengths == [8, 2, 10, 12]
    total = sum(a * b for a, b in zip(lengths, (1, 6, 2, 4)))
    assert total == 88
    print("Geometric points", sum(lengths), "weighted contribution", total)
