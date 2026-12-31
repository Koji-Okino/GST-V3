"""Exact local tests on synthetic systems with 18 equations in 16 variables.

Run: python -B code/jets.py
Call jet_test(X, F, point, order, free=0, chart=range(15)) with SymPy
symbols, polynomial expressions over QQ and a rational solution.  Rows
and columns are numbered from zero.  The free coordinate is point[free]+s.
A finite pass records only the orders tested.  The caller must check any
open conditions or applicable global bound separately.
"""
import limit
from math import prod
from random import Random
from sympy import Float, Matrix, Poly, QQ, Rational, symbols, sympify


def jet_test(X, F, point, order, free=0, chart=range(15)):
    """Return (coefficient vectors starting at order 0, first failure or None).

    A failure is (order, tuple of (extra row, nonzero coefficient)).
    A singular selected chart raises ValueError and decides nothing.
    """
    chart = tuple(chart)
    if not (len(X) == len(point) == len(set(X)) == 16 and len(F) == 18
            and len(chart) == len(set(chart)) == 15 and set(chart) <= set(range(18))
            and free in range(16) and isinstance(order, int) and order >= 0):
        raise ValueError("invalid dimensions, indices or order")
    if not all(sympify(z).is_Rational for z in point):
        raise ValueError("supply an exact rational point")
    if any(sympify(f).has(Float) for f in F):
        raise ValueError("supply exact rational coefficients")
    other = [i for i in range(16) if i != free]
    extra = [i for i in range(18) if i not in chart]
    polynomials = [Poly(f, *X, domain=QQ) for f in F]
    base = dict(zip(X, point))
    if any(f.eval(base) != 0 for f in polynomials):
        raise ValueError("point fails the equations")
    J = Matrix([f.as_expr() for f in polynomials]).jacobian(X).xreplace(base)
    block = J.extract(chart, other)
    if block.det(method="domain-ge") == 0:
        raise ValueError("singular chart")
    inv = block.inv()
    s = symbols("_s")
    coeffs = [tuple(map(sympify, point))]
    terms = [[(c, [(j, k) for j, k in enumerate(m) if k])
              for m, c in f.terms()] for f in polynomials]
    series = [Poly(z, s, domain=QQ) for z in point]
    series[free] += Poly(s, s, domain=QQ)

    def coefficient(row, n):
        return sum(c*prod((series[j]**k for j, k in factors)).nth(n)
                   for c, factors in terms[row] if factors)

    for n in range(1, order+1):
        # The unknown dependent coefficients first enter with the same block J.
        target = -inv*Matrix([coefficient(i, n) for i in chart])
        for j, value in zip(other, target):
            series[j] += Poly(value*s**n, s, domain=QQ)
        coeffs.append(tuple(f.nth(n) for f in series))
        assert all(coefficient(i, n) == 0 for i in chart)
        bad = tuple((i, c) for i in extra if (c := coefficient(i, n)) != 0)
        if bad:
            return coeffs, (n, bad)
    return coeffs, None


def examples(X):
    # A translated polynomial graph with a nontrivial chosen Jacobian.
    rng = Random(3101)
    free = 7
    dep = [j for j in range(16) if j != free]
    point = [Rational(rng.randint(-5, 5), 7) for _ in X]
    c = [rng.choice((-3, -2, -1, 1, 2, 3)) for _ in dep]
    t = X[free]-point[free]
    y = [X[j]-point[j]-a*t for j, a in zip(dep, c)]
    rows = [yi-t*prev for yi, prev in zip(y, [t]+y[:-1])]
    rows = [2*rows[0]]+[rows[j]+rng.randint(1, 4)*rows[j-1] for j in range(1, 15)]
    F = rows + [rows[0]+rows[1], rows[7]*(1+t), rows[13]*rows[14]]
    jets, failure = jet_test(X, F, point, 18, free)
    assert failure is None and len(jets) == 19
    for n, vector in enumerate(jets[1:], 1):
        assert vector[free] == int(n == 1)
        for i, j in enumerate(dep):
            assert vector[j] == (c[i] if n == 1 else int(n == i+2))
    print("Seed 3101: all 18 orders of the known graph match, including all extra rows.")
    for k, i in ((2, 15), (11, 16), (16, 17)):
        changed = F.copy()
        changed[i] += 3*y[k-2]
        _, failure = jet_test(X, changed, point, k+1, free)
        assert failure == (k, ((i, 3),))
    print("First obstructions detected at orders 2, 11 and 16 in the three extra rows.")
    try:
        jet_test(X, F, point, 1, free, tuple(range(14))+(15,))
    except ValueError as exc:
        assert str(exc) == "singular chart"
    else:
        raise AssertionError("singular chart accepted")
    print("An invalid chart at the same regular point is rejected.")
    # Rows can be selected in arbitrary order.
    reordered, failure = jet_test(X, F, point, 2, free, reversed(range(15)))
    assert reordered == jets[:3] and failure is None


def chain(X):
    # Exact substitution of single monomials uses no array of length prod(d).
    d = [2]*3 + [3]*10 + [4]*2 + [3]
    graph = [X[i+1]-X[i]**d[i] for i in range(15)]
    last = X[15]**d[15]
    F = graph + [last, last+graph[0], last+graph[1]]
    assert [Poly(f, *X).total_degree() for f in F] == d+[3, 3]
    J = Matrix(F).jacobian(X).xreplace(dict.fromkeys(X, 0))
    assert J.rank() == 15 and J[:15, 1:].det() == 1
    s = symbols("s")
    branch = {X[0]: s}
    for i in range(15):
        branch[X[i+1]] = branch[X[i]]**d[i]
    assert all(f.xreplace(branch) == 0 for f in graph)
    bound = prod(d)
    assert bound == 22674816
    assert all(f.xreplace(branch) == s**bound for f in F[15:])
    print("Monomial chain: all three residuals are exactly s^22674816 by substitution.")
    print("Synthetic systems only. No degree-nine realization is asserted.")


if __name__ == "__main__":
    variables = symbols("x0:16")
    examples(variables)
    chain(variables)
