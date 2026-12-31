"""GST v3.78. Fixed-center six-pair test for rational binary sextics, Linux/WSL.

Use trusted exact polynomials with x=X/Y from weighted77 and a chart in
which every input has degree six. Keys of b and constants are the ten
increasing pairs. Choose the constants before calling the functions.
weighted77 installs the address-space limit of 27,500,000,000 bytes.
"""
from weighted77 import (E, V, x, pol, validate, matrix, kappa, qforms, _integer)
from collections.abc import Mapping
from functools import reduce
from itertools import combinations
from math import prod

ALPHA = (2, 2, 2, 2, 2)


def _solve(mat):
    """Extract the unique generator when the kernel has dimension one."""
    if mat.shape != (121, 25):
        raise ArithmeticError("unexpected six-pair matrix dimensions")
    kernel = mat.nullspace()
    if not kernel:
        return 25, None
    if len(kernel) != 1:
        raise ArithmeticError("unexpected six-pair kernel dimension")
    vec = kernel[0]
    return 24, {i: pol(sum(vec[5*(i-1)+p]*x**p for p in range(5))) for i in V}


def _fixed(b, constants, center):
    selected = tuple(e for e in E if center not in e)
    return _solve(matrix(ALPHA, b, constants, selected))


def fixed_test(b, constants, center=1):
    """Return (rank, s) for the six pairs avoiding any fixed label.

    The 121 by 25 matrix has rank 25 on rejection and s is None. At
    rank 24, s gives the five entries of a kernel generator. Homogenize
    each entry to degree four. No root count or scalar test is used.
    """
    if not _integer(center) or center not in V:
        raise ValueError("choose a label from 1 through 5")
    _, b, constants = validate(ALPHA, b, constants)
    return _fixed(b, constants, center)


def _recover(q, t):
    """Divide one row of the polar form by its homogeneous gcd."""
    i = 1
    row = {i: t[i]}
    for j in V[1:]:
        k = next(k for k in V if k not in (i, j))
        num = q[i, k]**2*t[j] + q[j, k]**2*t[i] - q[i, j]**2*t[k]
        row[j], rest = num.div(2*q[i, k]*q[j, k])
        if not rest.is_zero or row[j].degree() > 4:
            raise ValueError("invalid polar row")
    if any(u.is_zero for u in row.values()):
        raise ValueError("zero polar entry")
    g = reduce(lambda f, h: f.gcd(h), row.values()).monic()
    infinity = 4-max(u.degree() for u in row.values())
    if g.degree()+infinity != 2:
        raise ValueError("unexpected homogeneous row gcd degree")
    a = {j: row[j].exquo(g) for j in V}
    if any(t[j]*a[i]**2 != t[i]*a[j]**2 for j in V):
        raise ValueError("inconsistent quadratic evaluations")
    if any(q[u, v]*a[r] != q[u, r]*a[v]-q[v, r]*a[u]
           for u, v, r in combinations(V, 3)):
        raise ValueError("recovered forms fail the plane equations")
    return a


def recover(b, constants, s):
    """Optional reconstruction after acceptance. Homogenize to degree two."""
    _, b, constants = validate(ALPHA, b, constants)
    if (not isinstance(s, Mapping) or set(s) != set(V)
            or not all(_integer(i) for i in s)):
        raise ValueError("provide the five entries of an accepted syzygy")
    t = {i: pol(s[i])*kappa(constants, i) for i in V}
    if any(u.is_zero or u.degree() > 4 for u in t.values()):
        raise ValueError("nonzero quartic entries required")
    return _recover(qforms(b, constants), t)


def _forms30(q, a):
    """Compute the translated tuple and verify every pair difference."""
    def difference(i, j):
        return q[i, j]*prod(a[k] for k in V if k not in (i, j))

    F = {1: pol(0)}
    F.update({j: difference(1, j) for j in V[1:]})
    for i, j in E:
        delta = F[j]-F[i]
        if delta.is_zero or delta.degree() > 30 or delta != difference(i, j):
            raise ValueError("invalid degree-thirty difference")
    return F


def forms30(b, constants, a):
    """Use the recovered quadratics. Homogenize the result to degree 30."""
    _, b, constants = validate(ALPHA, b, constants)
    if (not isinstance(a, Mapping) or set(a) != set(V)
            or not all(_integer(i) for i in a)):
        raise ValueError("provide five quadratics in label order")
    entries = {i: pol(a[i]) for i in V}
    if any(f.is_zero or f.degree() > 2 for f in entries.values()):
        raise ValueError("nonzero quadratics required")
    return _forms30(qforms(b, constants), entries)


def _weighted_solve(a, b, constants, center):
    """Theorem 6 after validation and checking the center."""
    A = sum(a.values())
    if 3*a[center] < A-4:
        raise ValueError("the selected center is outside the bound of Theorem 6")
    selected = tuple(e for e in E if center not in e)
    mat = matrix(a, b, constants, selected)
    if mat.shape != (8*A+5+3*(A+a[center]), 2*A+5):
        raise ArithmeticError("unexpected weighted matrix dimensions")
    kernel = mat.nullspace()
    if not kernel:
        return mat.cols, None
    if len(kernel) != 1:
        raise ArithmeticError("unexpected weighted kernel dimension")
    vec = iter(kernel[0])
    return mat.cols-1, {i: pol(sum(next(vec)*x**p for p in range(2*a[i]+1))) for i in V}


def weighted_test(alpha, b, constants, center=None):
    """Return (center, rank, s) for prescribed plane degrees.

    With no center choose the first label of largest weight. Return s=None
    if unsolvable. A center below the sufficient bound raises ValueError.
    Homogenize nonzero answers to the prescribed degrees 2*alpha_i.
    """
    a, b, constants = validate(alpha, b, constants)
    if center is None:
        center = max(V, key=a.get)
    if not _integer(center) or center not in V:
        raise ValueError("choose a label from 1 through 5")
    rank, s = _weighted_solve(a, b, constants, center)
    return center, rank, s
