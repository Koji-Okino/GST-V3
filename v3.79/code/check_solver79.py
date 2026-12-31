"""Exact checks of solver79 on Linux/WSL, Python 3.10+.

The synthetic inputs bypass the global hypotheses only in internal unit tests.
No positive example of completion is asserted.
"""
import solver79 as s
from weighted77 import V, E, pol, x
from itertools import combinations
from math import prod
from unittest.mock import patch
from sympy import Matrix, Rational, SparseMatrix

if not __debug__:
    raise RuntimeError("Run without -O")


def rejects(exception, f, *args, **keywords):
    try:
        f(*args, **keywords)
    except exception:
        return
    raise AssertionError("expected rejection")


def plans():
    # Generate the exceptional graphs by their partitions, independently
    # of the degree test in the solver.
    k4 = {frozenset(e for e in E if i not in e) for i in V}
    k23 = {frozenset(e for e in E if len(set(e) & set(part)) == 1)
           for part in E}
    assert len(k4) == 5 and len(k23) == 10 and not k4 & k23
    totals = {}
    kinds = {"none": 0, "Lambda": 0, "Z": 0}
    for size in (5, 6):
        totals[size] = 0
        for edges in combinations(E, size):
            direct = frozenset(edges) in k4 | k23
            assert s._direct(edges) == direct
            for m in range(26):
                a = max(0, 37-6*size-m)
                z = max(0, m-19)
                if size == 6:
                    z = min(z, 1)
                if direct:
                    a = z = 0
                expected = ("Lambda" if a else "Z" if z else "none", a+z)
                # Reverse the listing, while leaving each pair increasing.
                got = s.row_plan(reversed(edges), m)
                assert got == expected
                kinds[got[0]] += 1
                totals[size] += 1
    assert totals == {5: 6552, 6: 5460}
    assert kinds == {"none": 7371, "Lambda": 1959, "Z": 2682}
    print("Selections: 252 five-pair and 210 six-pair sets. "
          "Direct six-pair graphs: 5 with an isolated label, 10 complete bipartite.")
    print("Plans over m=0..25: 12012 checks (7371 none, 1959 Lambda, 2682 Z).")
    return k4, k23


def synthetic_w(edges, m):
    """Allocate m factors with repetitions and one overlap between rows."""
    omitted = [E.index(e) for e in E if e not in edges]
    w = {i: pol(x-9-i) for i in V}
    for i, root in enumerate(omitted, 1):
        n = min(m, 6)
        w[i] *= pol((x-root)**n)
        if n:
            # A second occurrence contributes a maximum, not a sum.
            w[i % 5 + 1] *= pol((x-root)**min(n, 2))
        m -= n
    assert m == 0 and all(0 < a.degree() <= 10 for a in w.values())
    return w


def direct_values(b, c, edges, coeff):
    """Evaluate all base equations by direct polynomial arithmetic."""
    u = {i: pol(sum(coeff[5*(i-1)+j]*x**j for j in range(5))) for i in V}

    def term(i, j):
        edge = tuple(sorted((i, j)))
        return (1 if i < j else -1)*c[edge]*b[edge]**2*u[j]

    values = []
    for i in V:
        part = sum(term(i, j) for j in V if i != j)
        values.extend(part.nth(j) for j in range(17))
    for i, j in edges:
        k = min(set(V)-{i, j})
        part = (term(k, i)+term(k, j)).rem(b[i, j])
        values.extend(part.nth(j) for j in range(6))
    return values


def scalar(kind, p, b, c, w, coeff):
    """Evaluate the unexpanded scalar via B, B_i and the polar identity."""
    bp = {e: f.eval(p) for e, f in b.items()}
    total = prod(bp.values())
    incident = {i: prod(bp[e] for e in E if i in e) for i in V}

    def q(i, j):
        return total*c[i, j]*bp[i, j]**2/(incident[i]*incident[j])

    def t(i):
        scale = prod(c[i, j] if i < j else -c[j, i] for j in V if j != i)
        return scale*sum(coeff[5*(i-1)+j]*p**j for j in range(5))

    polar = (q(1, 3)**2*t(2)+q(2, 3)**2*t(1)-q(1, 2)**2*t(3))/(2*q(1, 3)*q(2, 3))
    w1, w2 = w[1].eval(p), w[2].eval(p)
    if kind == "Lambda":
        return t(1)*w2**2 - 2*polar*w1*w2 + t(2)*w1**2
    assert kind == "Z"
    return t(1)*w2-polar*w1


def matrices(b, c, k4, k23):
    five = E[:5]
    six = E[:6]
    assert not s._direct(six)
    v = [Rational((-1)**i*(i+3), i+2) for i in range(25)]
    # Neither raw output nor a direct graph may request Wronskians.
    with patch.object(s, "wronskians", side_effect=AssertionError("unexpected Wronskians")):
        for edges in (five, six):
            mat = s._assemble(b, c, edges, raw=True)
            assert list(mat*Matrix(v)) == direct_values(b, c, edges, v)
        for graph in sorted(k4 | k23, key=sorted):
            edges = tuple(sorted(graph))
            mat = s._assemble(b, c, edges)
            assert mat.shape == (121, 25) and s._solve(mat) == (25, None)
            assert list(mat*Matrix(v)) == direct_values(b, c, edges, v)
    print("Wronskians skipped for 2 raw matrices and 15 direct matrices. "
          "All 15 direct systems have rank 25.")

    counts = {"Lambda": 0, "Z": 0}
    tested = 0
    for edges, indices in ((five, range(26)), (six, range(25))):
        for m in indices:
            w = synthetic_w(edges, m)
            assert s._index(b, w, edges) == m
            if m not in (0, 1, 6, 7, 19, 20, 24, 25):
                continue
            kind, count = s.row_plan(edges, m)
            with patch.object(s, "wronskians", return_value=w) as wr:
                mat = s._assemble(b, c, edges)
                wr.assert_called_once_with(s.ALPHA, b, c)
            base = 85+6*len(edges)
            assert mat.shape == (base+count, 25)
            assert s._solve(mat) == (25, None)
            assert list(mat[:base, :]*Matrix(v)) == direct_values(b, c, edges, v)
            # Roots 0..9 come from b and 10..14 from the added linear factors.
            assert list(s._points(b, w, count)) == list(range(15, 15+count))
            for j in range(count):
                row = list(mat[base+j, :])
                for t in range(25):
                    unit = [int(i == t) for i in range(25)]
                    assert row[t] == scalar(kind, 15+j, b, c, w, unit)
                counts[kind] += 1
            tested += 1
    assert tested == 15 and counts == {"Lambda": 15, "Z": 14}
    print("51 lcm-degree checks. 15 further rank-25 matrices. "
          "Base equations checked on 32 rational-vector inputs.")
    print("Scalar coefficients: 15 Lambda and 14 Z rows, "
          "725 exact entries at regular evaluation points.")


def controls(b, c):
    cases = [None, E[:4], E[:7], E[:4]+E[:1], E[:4]+((2, 1),),
             E[:4]+((True, 2),), E[:4]+((1, 6),), E[:4]+([2, 3],)]
    for bad in cases:
        rejects(ValueError, s.row_plan, bad, 0)
    for m in (-1, 26, False, 1.0):
        rejects(ValueError, s.row_plan, E[:5], m)
    # Correct degrees and coprimality, but invalid Pluecker data.
    for edges in (E[:5], E[:6], tuple(e for e in E if 1 not in e)):
        rejects(ValueError, s.test79, b, c, edges)
        rejects(ValueError, s.matrix79, b, c, edges, raw=True)
    rejects(ValueError, s.matrix79, b, c, E[:5], raw=1)
    rejects(ValueError, s.test79, {**b, E[0]: pol(x**5)}, c, E[:5])
    rejects(ValueError, s.test79, {**b, E[0]: b[E[1]]}, c, E[:5])
    rejects(ValueError, s.test79, b, {**c, E[0]: 0}, E[:5])
    rejects(ValueError, s.test79, b, {**c, E[0]: 0.5}, E[:5])
    print("Rejections: 8 pair selections, 4 indices, 6 Pluecker failures, "
          "1 raw flag, 4 degree, gcd or coefficient errors.")

    for rows in range(115, 123):
        mat = SparseMatrix(rows, 25, {(i, i): 1 for i in range(24)})
        for i in range(24):
            mat[i, 24] = -(2*i+1)
        rank, ans = s._solve(mat)
        assert rank == 24
        assert [ans[i].nth(j) for i in V for j in range(5)] == list(range(1, 49, 2))+[1]
        mat[rows-1, 24] = 1
        assert s._solve(mat) == (25, None)
    for shape in ((114, 25), (123, 25), (121, 24), (115, 25)):
        rejects(ArithmeticError, s._solve, SparseMatrix(*shape, {}))
    print("Synthetic kernels: 8 rank-24 extractions, 8 rank increments, "
          "4 shape or nullity controls.")


if __name__ == "__main__":
    k4, k23 = plans()
    b = {e: pol((x-i)**6) for i, e in enumerate(E)}
    c = {e: Rational(i+1, i) for i, e in enumerate(E, 1)}
    controls(b, c)
    matrices(b, c, k4, k23)
    print("Synthetic inputs only. No positive global example is asserted.")
