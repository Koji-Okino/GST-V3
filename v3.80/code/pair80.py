"""GST v3.80. Two Wronskians and a rank test for ten rational binary sextics.

Linux or WSL, Python 3.10+. Import x = X/Y from this module. Use a chart
preserving all ten sextic degrees. Supply trusted, exact polynomials b and
nonzero rational constants from the constant test. Both dictionaries use
the ten increasing integer pairs (i,j), 1 <= i < j <= 5. Invalid inputs
raise ValueError. weighted77 limits address space to 27,500,000,000 bytes.

Each decision computes only the two indicated Wronskians. A failed degree
test returns (None, None) before any matrix is built. Otherwise the result
is (rank, s), with s=None on rejection. On success, recover the quadratics
with a = recover(b, constants, s), then call forms30(b, constants, a).
Homogenize the syzygy, quadratics and final forms to degrees 4, 2 and 30.
"""
from weighted77 import V, E, x, pol, _pair, validate, matrix, kappa
from fixed78 import ALPHA, recover, forms30
from sympy import SparseMatrix

if not __debug__:
    raise RuntimeError("Run without -O")

__all__ = ["x", "eligible_pairs", "pair_gcd80", "matrix80", "test80",
           "lean_matrix80", "lean_test80", "recover", "forms30"]


def _edges(selected, sizes):
    """Require distinct increasing pairs, preserving the given row order."""
    try:
        edges = tuple(selected)
    except TypeError as exc:
        raise ValueError("an iterable of increasing pairs is required") from exc
    if len(edges) not in sizes:
        raise ValueError("expected " + " or ".join(map(str, sizes)) + " pairs")
    if not all(map(_pair, edges)) or len(set(edges)) != len(edges):
        raise ValueError("use distinct pairs (i,j) with 1 <= i < j <= 5")
    return edges


def _check_pair(pair):
    if not _pair(pair):
        raise ValueError("choose an increasing pair (i,j) with 1 <= i < j <= 5")


def eligible_pairs(selected):
    """Return all eligible Wronskian pairs in lexicographic order.

    For five or six tests, at least three of the pair itself and its three
    disjoint pairs must be tested. For four tests, require the disjoint
    triangle and one crossing pair. No eligible pair gives an empty tuple.
    """
    edges = _edges(selected, (4, 5, 6))
    if len(edges) == 4:
        return tuple(p for p in E if p not in edges and
                     sum(set(p).isdisjoint(e) for e in edges) == 3)
    return tuple(p for p in E if sum(e == p or set(p).isdisjoint(e)
                                      for e in edges) >= 3)


def _wronskian(b, constants, i):
    """Compute one residual decic in the affine chart, as in weighted77."""
    j, k, l, n = (r for r in V if r != i)
    U = b[j, k]*b[l, n]
    V0 = b[j, l]*b[k, n]
    Z = b[j, n]*b[k, l]
    scale = ((-1)**(i-1)*kappa(constants, i)*constants[j, k]*constants[l, n]
             *constants[j, l]*constants[k, n])
    # At Y=1 the homogeneous Jacobian divided by 12 is U' V0 - U V0'.
    w = scale*(U.diff()*V0-U*V0.diff()).exquo(Z)
    if w.is_zero or w.degree() > 10:
        raise ArithmeticError("expected a nonzero homogeneous decic")
    return w


def _pair_data(b, constants, pair):
    wi, wj = (_wronskian(b, constants, i) for i in pair)
    affine = wi.gcd(wj).monic()
    infinity = min(10-wi.degree(), 10-wj.degree())
    # The missing factor Y**infinity specializes to 1 in this chart.
    return affine.degree()+infinity, wi.exquo(affine), wj.exquo(affine)


def pair_gcd80(b, constants, pair):
    """Return (homogeneous gcd degree d, u, v) for any increasing pair.

    The two affine quotients have one common choice of scale. Homogenize
    them to degree 10-d, which equals two exactly when the pretest passes.
    """
    _check_pair(pair)
    _, b, constants = validate(ALPHA, b, constants)
    return _pair_data(b, constants, pair)


def matrix80(b, constants, selected, pair=None):
    """Return the 109-, 115- or 121-by-25 raw matrix, or None on gcd rejection.

    Use a tested triangle and a crossing pair, or any five or six distinct
    pairs. An omitted pair argument selects the first eligible Wronskian
    pair. An explicit pair must be eligible.
    Columns use label order and ascending powers within each quartic.
    """
    edges = _edges(selected, (4, 5, 6))
    choices = eligible_pairs(edges)
    if not choices:
        raise ValueError("four tests must form a triangle with one pendant edge")
    if pair is None:
        pair = choices[0]
    else:
        _check_pair(pair)
        if pair not in choices:
            raise ValueError("the Wronskian pair must belong to eligible_pairs(selected)")
    _, b, constants = validate(ALPHA, b, constants)
    d, _, _ = _pair_data(b, constants, pair)
    if d != 8:
        return None
    return matrix(ALPHA, b, constants, edges)


def _lift(constants, pair, u, v):
    """Map (rho, three free quartics) to the 25 coefficients of s."""
    entries = {}
    for i, factor in zip(pair, (u, v)):
        for (power,), value in (factor**2).terms():
            entries[5*(i-1)+power, 0] = value/kappa(constants, i)
    for k, i in enumerate(i for i in V if i not in pair):
        for power in range(5):
            entries[5*(i-1)+power, 1+5*k+power] = 1
    return SparseMatrix(25, 16, entries)


def _lean(b, constants, pair, cross):
    _check_pair(pair)
    allowed = tuple(e for e in E if len(set(e).intersection(pair)) == 1)
    edges = allowed[:2] if cross is None else _edges(cross, (2,))
    if any(e not in allowed for e in edges):
        raise ValueError("each tested pair must meet the Wronskian pair in one label")
    _, b, constants = validate(ALPHA, b, constants)
    d, u, v = _pair_data(b, constants, pair)
    if d != 8:
        return None, None
    lift = _lift(constants, pair, u, v)
    return matrix(ALPHA, b, constants, edges)*lift, lift


def lean_matrix80(b, constants, pair=(1, 2), cross=None):
    """Return the 97-by-16 matrix, or None on gcd rejection.

    Choose any increasing Wronskian pair and two distinct pairs crossing
    the split between it and its complement. The default uses the first
    two crossing pairs in lexicographic order. The first column corresponds
    to rho with (t_i,t_j)=rho*(u**2,v**2). The remaining columns give the
    three free s entries in label order, with ascending powers of x.
    """
    return _lean(b, constants, pair, cross)[0]


def _solve(mat, lift=None):
    if mat is None:
        return None, None
    if lift is None:
        if mat.shape not in ((109, 25), (115, 25), (121, 25)):
            raise ArithmeticError("unexpected raw matrix dimensions")
    elif mat.shape != (97, 16) or lift.shape != (25, 16):
        raise ArithmeticError("unexpected reduced matrix or lift dimensions")
    kernel = mat.nullspace()
    if not kernel:
        return mat.cols, None
    if len(kernel) != 1:
        raise ArithmeticError("unexpected decision kernel dimension")
    vec = kernel[0] if lift is None else lift*kernel[0]
    s = {i: pol(sum(vec[5*(i-1)+k]*x**k for k in range(5))) for i in V}
    return mat.cols-1, s


def test80(b, constants, selected, pair=None):
    """Use matrix80. Accept at (24, s). Reject at (25, None) or (None, None)."""
    return _solve(matrix80(b, constants, selected, pair))


def lean_test80(b, constants, pair=(1, 2), cross=None):
    """Use lean_matrix80. Accept at (15, s). Reject at (16, None) or (None, None)."""
    return _solve(*_lean(b, constants, pair, cross))
