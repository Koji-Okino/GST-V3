"""GST v3.79. Exact five- and six-pair tests for binary sextics.

Linux or WSL, Python 3.10+. Use trusted rational data in x = X/Y and
a chart preserving the degrees of all ten inputs. Supply the constants
from the constant test. Use the ten increasing pairs as dictionary keys.
weighted77 installs the 27,500,000,000-byte address-space limit.
"""
from weighted77 import (V, E, x, pol, _integer, _pair, validate, matrix,
                        qforms, kappa, wronskians)
from fixed78 import ALPHA, recover, forms30
from math import prod
from sympy import SparseMatrix

if not __debug__:
    raise RuntimeError("Run without -O")

__all__ = ["test79", "matrix79", "row_plan", "recover", "forms30", "x"]


def _selection(selected):
    try:
        edges = tuple(selected)
    except TypeError as exc:
        raise ValueError("an iterable of five or six pairs is required") from exc
    if (len(edges) not in (5, 6) or not all(map(_pair, edges))
            or len(set(edges)) != len(edges)):
        raise ValueError("supply five or six distinct pairs (i,j), 1 <= i < j <= 5")
    return edges


def _direct(edges):
    """Recognize the two six-edge graphs that need no Wronskians."""
    if len(edges) != 6:
        return False
    degrees = {i: sum(i in e for e in edges) for i in V}
    if 0 in degrees.values():  # Six edges on four vertices give K4.
        return True
    # The two degree-three vertices must be nonadjacent for K2,3.
    high = tuple(i for i in V if degrees[i] == 3)
    return len(high) == 2 and high not in edges


def row_plan(selected, m):
    """Return (kind, count) for an integer m in [0,25].

    The kind is 'none', 'Lambda' or 'Z'. The plan is combinatorial.
    An index in this range need not be realized for a given selection.
    """
    edges = _selection(selected)
    if not _integer(m) or not 0 <= m <= 25:
        raise ValueError("m must be an integer in [0,25]")
    if _direct(edges):
        return "none", 0
    if len(edges) == 6:
        if m == 0:
            return "Lambda", 1
        if m >= 20:
            return "Z", 1
    else:
        if m <= 6:
            return "Lambda", 7-m
        if m >= 20:
            return "Z", m-19
    return "none", 0


def _index(b, w, edges):
    """Degree of the lcm of gcd(D,w_i). The chart keeps D away from infinity."""
    d = prod(b[e] for e in E if e not in edges)
    common = pol(1)
    for i in V:
        common = common.lcm(d.gcd(w[i]))
    return common.degree()


def _points(b, w, count):
    """Distinct nonnegative integers off the ten factors and five Wronskians."""
    avoid = tuple(b[e] for e in E) + tuple(w[i] for i in V)
    # The product has degree at most 60 + 50.
    for p in range(110+count):
        if not count:
            break
        if all(f.eval(p) != 0 for f in avoid):
            yield p
            count -= 1
    if count:
        raise ArithmeticError("not enough regular evaluation points")


def _row(kind, p, q, w, constants):
    """Coefficients in label order, then ascending powers within each quartic."""
    q12, q13, q23 = (q[e].eval(p) for e in ((1, 2), (1, 3), (2, 3)))
    w1, w2 = w[1].eval(p), w[2].eval(p)
    # E12 is the dot product of 'polar' with the three values t1,t2,t3.
    polar = (q23/(2*q13), q13/(2*q23), -q12**2/(2*q13*q23))
    if kind == "Lambda":
        weights = [a-2*w1*w2*r for a, r in zip((w2**2, w1**2, 0), polar)]
    elif kind == "Z":
        weights = [a-w1*r for a, r in zip((w2, 0, 0), polar)]
    else:
        raise ValueError("unknown scalar equation")
    coeff = [a*kappa(constants, i) for i, a in enumerate(weights, 1)]
    return [a*p**j for a in coeff for j in range(5)] + [0]*10


def _assemble(b, constants, edges, raw=False):
    """Internal assembly for validated inputs and a checked selection."""
    mat = matrix(ALPHA, b, constants, edges)
    if mat.shape != (85+6*len(edges), 25):
        raise ArithmeticError("unexpected base matrix dimensions")
    if raw or _direct(edges):
        return mat
    w = wronskians(ALPHA, b, constants)
    kind, count = row_plan(edges, _index(b, w, edges))
    if not count:
        return mat
    q = qforms(b, constants)
    rows = [_row(kind, p, q, w, constants) for p in _points(b, w, count)]
    return mat.col_join(SparseMatrix(rows))


def matrix79(b, constants, selected, *, raw=False):
    """Return the full decision matrix, or only the base matrix if raw=True.

    The base matrix has 25 columns and 85 + 6*len(selected) rows. Its rank
    alone need not implement the decision when additional rows are prescribed.
    """
    if not isinstance(raw, bool):
        raise ValueError("raw must be a Boolean")
    edges = _selection(selected)
    _, b, constants = validate(ALPHA, b, constants)
    return _assemble(b, constants, edges, raw)


def _solve(mat):
    if mat.cols != 25 or not 115 <= mat.rows <= 122:
        raise ArithmeticError("unexpected decision matrix dimensions")
    kernel = mat.nullspace()
    if not kernel:
        return 25, None
    if len(kernel) != 1:
        raise ArithmeticError("unexpected decision kernel dimension")
    values = iter(kernel[0])
    return 24, {i: pol(sum(next(values)*x**j for j in range(5))) for i in V}


def test79(b, constants, selected):
    """Return (25, None) on rejection or (24, s) on acceptance.

    Supply five or six distinct increasing pairs. The entries of s are
    affine representatives of quartics. To reconstruct the completion,
    use a = recover(b, constants, s) and then forms30(b, constants, a).
    """
    return _solve(matrix79(b, constants, selected))
