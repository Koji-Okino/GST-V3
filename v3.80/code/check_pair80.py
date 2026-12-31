"""Reproducible exact checks of pair80.py, Python 3.10+, Linux/WSL.

Graph counts are exhaustive. Algebra tests use synthetic data. Mocks
replace validation or individual Wronskians only where indicated.
No simultaneous global sextic realization is assumed.
"""
import pair80 as p  # installs the 27,500,000,000-byte address-space limit
from collections import Counter, defaultdict
from itertools import combinations, product
from math import prod
from unittest.mock import patch
from sympy import Matrix, Rational, SparseMatrix
from weighted77 import E, V, pol, x
from fixed78 import _recover, _forms30


def rejects(exception, fn, *args):
    try:
        fn(*args)
    except exception:
        return
    raise AssertionError("missing rejection from " + fn.__name__)


def crossing(pair):
    return sorted(tuple(sorted(e)) for e in product(pair, set(V)-set(pair)))


def graphs():
    """Generate tests from each pivot, independently of the selection code."""
    expected = defaultdict(set)
    for pair in E:
        cross = crossing(pair)
        triangle = set(combinations(sorted(set(V)-set(pair)), 2))
        for e in cross:
            expected[frozenset(triangle | {e})].add(pair)
        internal = sorted(triangle | {pair})
        for size, count in product((5, 6), (3, 4)):
            for a in combinations(internal, count):
                for b in combinations(cross, size-count):
                    expected[frozenset(a+b)].add(pair)
    histograms = {4: {0: 150, 1: 60}, 5: {2: 120, 3: 120, 5: 12},
                  6: {2: 15, 4: 65, 5: 120, 6: 10}}
    for size, hist in histograms.items():
        counts = Counter()
        for T in combinations(E, size):
            choices = p.eligible_pairs(reversed(T))
            assert choices == tuple(sorted(expected[frozenset(T)]))
            counts[len(choices)] += 1
        assert counts == hist
        print(f"Size {size}: {sum(counts.values())} sets, "
              f"{sum(k*v for k, v in counts.items())} eligible incidences, "
              f"histogram {sorted(counts.items())}.")


def scale(c, i):
    return prod(c[i, j] if i < j else -c[j, i] for j in V if i != j)


def decics(c):
    # Synthetic factors separately for each i. With A=x^2-1, B=x^2-4,
    # U=A^6, V=B^6 and Z=A^3 B^3 give (U'V-UV')/Z=-36x A^2 B^2.
    A, B = pol(x*x-1), pol(x*x-4)
    for i in V:
        j, k, l, n = (r for r in V if r != i)
        b = {(j, k): A**3, (l, n): A**3, (j, l): B**3,
             (k, n): B**3, (j, n): A**3, (k, l): B**3}
        sign = (-1)**(i-1)*scale(c, i)*c[j, k]*c[l, n]*c[j, l]*c[k, n]
        assert p._wronskian(b, c, i) == sign*pol(-36*x)*A**2*B**2
        b[j, l] = b[k, n] = A**3
        rejects(ArithmeticError, p._wronskian, b, c, i)
    print("Residual Wronskians: 5 signed polynomial identities and 5 zero controls.")


def degrees(b, c):
    # All homogeneous gcd degrees 0..10, all possible shared orders at
    # infinity. The two remaining factors are coprime and retain their scales.
    count = 0
    T = E[:5]
    pivot = p.eligible_pairs(T)[0]
    with patch.object(p, "validate", return_value=(None, b, c)):
        for d in range(11):
            for infinity in range(d+1):
                g = pol(x+3)**(d-infinity)
                u = 2*pol(x-1)**(10-d)
                v = -3*pol(x-2)**max(0, 9-d)
                if infinity % 2:
                    u, v = v, u
                with patch.object(p, "_wronskian", side_effect=(g*u, g*v)) as wr:
                    assert p.pair_gcd80(b, c, pivot) == (d, u, v)
                    assert [call.args[2] for call in wr.call_args_list] == list(pivot)
                count += 1
        with patch.object(p, "matrix", side_effect=AssertionError("early assembly")):
            for d in range(11):
                if d == 8:
                    continue
                w = (pol(x)**(10-d), pol(1))
                with patch.object(p, "_wronskian", side_effect=w*4) as wr:
                    assert p.matrix80(b, c, T) is None
                    assert p.test80(b, c, T) == (None, None)
                    assert p.lean_matrix80(b, c, pivot) is None
                    assert p.lean_test80(b, c, pivot) == (None, None)
                    assert [call.args[2] for call in wr.call_args_list] == list(pivot)*4
    assert count == 66
    print("Homogeneous gcd: 66 degree/infinity cases. 40 early exits before assembly.")


def quartic(vector, start):
    return pol(sum(vector[start+k]*x**k for k in range(5)))


def full_values(vector):
    return {i: quartic(vector, 5*(i-1)) for i in V}


def reduced_values(c, pivot, u, v, vector):
    s = {i: quartic(vector, 1+5*j)
         for j, i in enumerate(sorted(set(V)-set(pivot)))}
    for i, a in zip(pivot, (u, v)):
        s[i] = a**2*(vector[0]/scale(c, i))
    return s


def equations(b, c, s):
    """Evaluate polynomial coefficients and remainders without a matrix."""
    def term(i, j):
        e = tuple(sorted((i, j)))
        return (1 if i < j else -1)*c[e]*b[e]**2*s[j]

    coeffs, remainders = [], {}
    for i in V:
        f = sum(term(i, j) for j in V if j != i)
        coeffs.extend(f.nth(k) for k in range(17))
    for i, j in E:
        k = min(set(V)-{i, j})
        f = (term(k, i)+term(k, j)).rem(b[i, j])
        remainders[i, j] = [f.nth(r) for r in range(6)]
    return lambda T: coeffs + [a for e in T for a in remainders[e]]


def matrices(b, c):
    # Synthetic decics have a common sextic and two common orders at infinity.
    g, u, v = pol(x+2)**6, pol(x**2+1), pol(3*x-2)
    vector = Matrix([Rational((-1)**i*(i+1), i+3) for i in range(25)])
    small = vector[:16, :]
    expected = equations(b, c, full_values(vector))
    raw = lean = 0
    with patch.object(p, "validate", return_value=(None, b, c)):
        for pivot in E:
            triangle = tuple(combinations(sorted(set(V)-set(pivot)), 2))
            cross = crossing(pivot)
            for n in (4, 5, 6):
                T = triangle + tuple(cross[:n-3])
                with patch.object(p, "_wronskian", side_effect=(g*u, g*v)) as wr:
                    mat = p.matrix80(b, c, reversed(T), pivot)
                    assert [call.args[2] for call in wr.call_args_list] == list(pivot)
                assert mat.shape == (85+6*n, 25)
                assert list(mat*vector) == expected(reversed(T))
                assert p._solve(mat) == (25, None)
                raw += 1
            lift = p._lift(c, pivot, u, v)
            assert lift.shape == (25, 16) and lift.rank() == 16
            s = reduced_values(c, pivot, u, v, small)
            assert full_values(lift*small) == s
            check = equations(b, c, s)
            for k, T in enumerate(combinations(cross, 2)):
                with patch.object(p, "_wronskian", side_effect=(g*u, g*v)) as wr:
                    mat = p.lean_matrix80(b, c, pivot, T if k else None)
                    assert [call.args[2] for call in wr.call_args_list] == list(pivot)
                assert mat.shape == (97, 16)
                assert list(mat*small) == check(T)
                assert p._solve(mat, lift) == (16, None)
                lean += 1
    assert (raw, lean) == (30, 150)
    print("Matrix actions and full ranks: 30 raw and 150 reduced systems.")
    print("All 10 pivots, 15 crossing choices each. All 10 lifts have rank 16.")


def kernels(c):
    # Each test matrix imposes v_k=(k+2)*v_last for all k before the last.
    lift = p._lift(c, (2, 5), pol(x+1), pol(x**2+2))
    for rows, cols in ((109, 25), (115, 25), (121, 25), (97, 16)):
        mat = SparseMatrix(rows, cols, {(k, k): 1 for k in range(cols-1)})
        for k in range(cols-1):
            mat[k, cols-1] = -(k+2)
        values = Matrix(list(range(2, cols+1))+[1])
        if cols == 25:
            assert p._solve(mat) == (24, full_values(values))
        else:
            ans = reduced_values(c, (2, 5), pol(x+1), pol(x**2+2), values)
            assert p._solve(mat, lift) == (15, ans)
        rejects(ArithmeticError, p._solve, mat*0, lift if cols == 16 else None)
    rejects(ArithmeticError, p._solve, SparseMatrix.zeros(108, 25))
    rejects(ArithmeticError, p._solve, SparseMatrix.zeros(98, 16), lift)
    print("Synthetic one-dimensional kernels: 3 raw, 1 reduced. 6 shape/nullity controls.")


def recovery():
    # Synthetic plane minors only. The first quadratic has 2, 1 or 0
    # orders at infinity. Feed the exact square values to the polar row.
    z = {i: pol((x-i)**22) for i in V}
    rho = Rational(-2, 3)
    for degree in range(3):
        a = {i: pol((x+i)**(degree if i == 1 else 2)) for i in V}
        q = {(i, j): a[i]*z[j]-a[j]*z[i] for i in V for j in V if i != j}
        h = _recover(q, {i: rho*a[i]**2 for i in V})
        assert h == {i: rho*a[i] for i in V}
        F = _forms30(q, h)
        assert F[1].is_zero
        for i, j in E:
            assert F[j]-F[i] == q[i, j]*prod(h[k] for k in V if k not in (i, j))
    print("Synthetic recovery: 3 polar rows, 30 translated differences.")


def invalid(b, c):
    for bad in (None, E[:3], E[:7], E[:4]+E[:1], E[:4]+((2, 1),),
                E[:4]+((True, 2),), E[:4]+([1, 2],)):
        rejects(ValueError, p.eligible_pairs, bad)
    for bad in ((1, 1), (2, 1), (1, 6), (False, 2), [1, 2], (1, 2, 3)):
        rejects(ValueError, p.pair_gcd80, b, c, bad)
    for cross in (E[:1], E[1:4], E[:2], (E[1], E[1]), (E[1], E[-1])):
        rejects(ValueError, p.lean_matrix80, b, c, (1, 2), cross)
    # Verify that the graph checks fire even when validation is unavailable.
    badpivot = next(e for e in E if e not in p.eligible_pairs(E[:5]))
    with patch.object(p, "validate", side_effect=AssertionError("late graph check")):
        rejects(ValueError, p.test80, b, c, E[:4])
        rejects(ValueError, p.test80, b, c, E[:5], badpivot)
    # No mocks here. The synthetic sextics fail the Pluecker identities.
    rejects(ValueError, p.test80, b, c, E[:5])
    rejects(ValueError, p.lean_test80, b, c)
    rejects(ValueError, p.pair_gcd80, b, c, E[0])
    rejects(ValueError, p.test80, {**b, E[0]: x**5}, c, E[:5])
    rejects(ValueError, p.test80, {**b, E[0]: b[E[1]]}, c, E[:5])
    rejects(ValueError, p.test80, {**b, E[0]: x**6+0.5}, c, E[:5])
    rejects(ValueError, p.test80, b, {**c, E[0]: 0}, E[:5])
    rejects(ValueError, p.lean_test80, b, {**c, E[0]: 0.5})
    print("Invalid-input controls: 20 selections and 8 algebraic input errors.")


if __name__ == "__main__":
    b = {e: pol((x-i)**6) for i, e in enumerate(E)}
    c = {e: Rational(i+1, i) for i, e in enumerate(E, 1)}
    graphs()
    invalid(b, c)
    decics(c)
    degrees(b, c)
    matrices(b, c)
    kernels(c)
    recovery()
    print("All checks passed. Synthetic cases do not establish global existence.")
