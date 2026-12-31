"""Synthetic checks for GST v3.78, Python 3.10+ on Linux or WSL.

No model here is asserted to arise from ten admissible global sextics.
"""
from fixed78 import (ALPHA, _fixed, _solve, _recover, _forms30, fixed_test,
                     recover, forms30)
from weighted77 import V, E, x, pol, matrix
from math import prod
from sympy import Matrix, Rational, SparseMatrix

if not __debug__:
    raise RuntimeError("Run without -O")


def expect_error(error, f, *args):
    try:
        f(*args)
    except error:
        return
    raise AssertionError("missing expected exception")


def controls(b, constants):
    for center in (0, 6, True, False, 1.0, "1", None):
        expect_error(ValueError, fixed_test, b, constants, center)
    for center in V:
        expect_error(ValueError, fixed_test, b, constants, center)
    expect_error(ValueError, fixed_test, b, constants)
    entries = {i: pol(x**2+i) for i in V}
    expect_error(ValueError, recover, b, constants, entries)
    expect_error(ValueError, forms30, b, constants, entries)
    expect_error(ValueError, fixed_test, {**b, E[0]: pol(x**5+1)}, constants)
    expect_error(ValueError, fixed_test, {**b, E[0]: b[E[1]]}, constants)
    expect_error(ValueError, fixed_test, b, {**constants, E[0]: 0})
    expect_error(ValueError, fixed_test, b, {**constants, E[0]: 0.75})
    print("Validation: 7 invalid labels, 8 Pluecker failures, "
          "4 degree, gcd or coefficient errors rejected.")


def direct(b, constants, selected, vector):
    """Independently evaluate the equations on a proposed coefficient list."""
    s = {i: pol(sum(vector[(i-1)*5+j]*x**j for j in range(5))) for i in V}

    def term(i, j):
        e = tuple(sorted((i, j)))
        sign = 1 if i < j else -1
        return sign*constants[e]*b[e]**2*s[j]

    out = []
    for i in V:
        row = sum(term(i, j) for j in V if i != j)
        out.extend(row.nth(p) for p in range(17))
    for i, j in selected:
        k = min(set(V)-{i, j})
        rem = (term(k, i)+term(k, j)).rem(b[i, j])
        out.extend(rem.nth(p) for p in range(6))
    return out


def systems(b, constants):
    # The data do not satisfy Pluecker. Exercise low-level routines only.
    for c in V:
        edges = tuple(e for e in E if c not in e)
        assert len(edges) == 6
        m = matrix(ALPHA, b, constants, edges)
        assert m.shape == (121, 25)
        assert _fixed(b, constants, c) == (25, None)
        for j in range(3):
            vector = [Rational((i+2)**j*(-1)**i, i+1) for i in range(25)]
            assert list(m*Matrix(vector)) == direct(b, constants, edges, vector)
    # Test extraction from a separate synthetic matrix of rank 24.
    m = SparseMatrix(121, 25, {(i, i): 1 for i in range(24)})
    for i in range(24):
        m[i, 24] = -(i+2)
    rank, s = _solve(m)
    assert rank == 24
    assert [s[i].nth(k) for i in V for k in range(5)] == list(range(2, 26))+[1]
    expect_error(ArithmeticError, _solve, SparseMatrix(121, 25, {}))
    expect_error(ArithmeticError, _solve, SparseMatrix(120, 25, {}))
    print("Matrices: 5 synthetic full-rank systems (121 by 25), "
          "15 coefficient comparisons, 1 kernel extraction, "
          "2 shape or nullity controls.")


def recovery():
    # Synthetic plane Q = a wedge y. The entry a_1 has infinity order
    # 0, 1 or 2. The five quadratics have no common projective root.
    count = checks = 0
    for m in range(3):
        a = {i: pol(x**2+i*x+i) for i in V}
        a[1] = pol(x**m+1)
        y = {i: pol(x**22+i*x+i**2+1) for i in V}
        q = {(i, j): a[i]*y[j]-a[j]*y[i] for i in V for j in V if i != j}
        assert all(not f.is_zero for f in q.values())
        for rho in (Rational(-7, 3), Rational(1), Rational(5, 2)):
            t = {i: rho*a[i]**2 for i in V}
            got = _recover(q, t)
            assert all(got[i]*a[1] == got[1]*a[i] for i in V)
            F = _forms30(q, got)
            assert set(F) == set(V) and F[1].is_zero
            for i, j in E:
                expected = q[i, j]*prod(got[k] for k in V if k not in (i, j))
                assert 0 <= expected.degree() <= 30
                assert F[j]-F[i] == expected
                checks += 1
            count += 1
        t[4] += pol(1)
        expect_error(ValueError, _recover, q, t)
        expect_error(ValueError, _forms30, {**q, (2, 4): q[2, 4]+pol(1)}, a)
    print(f"Polar recovery: {count} scaled cases on 3 synthetic planes, "
          "3 orders at infinity, 3 inconsistent inputs rejected.")
    print(f"Degree-thirty reconstruction: {checks} pair differences, "
          "3 perturbed differences rejected.")


if __name__ == "__main__":
    b = {e: pol(x**6-i) for i, e in enumerate(E, 1)}
    constants = {e: Rational(i+1, i) for i, e in enumerate(E, 1)}
    controls(b, constants)
    systems(b, constants)
    recovery()
    print("No positive global example is asserted.")


def weighted_controls():
    from fixed78 import _weighted_solve
    from weighted77 import weights, degrees
    for a0, center, expected in [
            ((2,2,2,2,2),1,4), ((4,4,4,2,2),2,4),
            ((4,4,2,2,2),1,2), ((4,2,2,2,2),1,0),
            ((6,2,2,2,0),1,-6), ((4,0,0,0,0),1,-8)]:
        a = weights(a0)
        d = degrees(a)
        assert sum(a0)-3*a[center]==expected
        # Use separate synthetic polynomial data without Pluecker constraints.
        b = {e:pol(x**d[e]+n) for n,e in enumerate(E,1)}
        constants = {e:1 for e in E}
        rank, s = _weighted_solve(a,b,constants,center)
        assert rank==2*sum(a0)+5 and s is None
    try:
        _weighted_solve(weights((4,4,4,2,2)),{}, {}, 5)
    except ValueError:
        pass
    else:
        raise AssertionError("outside weighted bound")
    print('Weighted synthetic full-rank systems: 6. Below-bound selection rejected.')


if __name__ == '__main__':
    weighted_controls()
