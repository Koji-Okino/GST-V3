"""GST v3.80. Choose a pivot by repeated-root excess and test either
a raw two-pair system or the restricted polynomial equations alone.
Linux or WSL. Exact coefficients. Chart, constants and order as in pair80.
"""
from pair80 import _lift, _wronskian
from weighted77 import E, V, x, pol, matrix, validate
from fixed78 import ALPHA, recover, forms30
from math import prod

__all__ = ['x', 'adaptive_matrix80', 'adaptive_test80', 'recover', 'forms30']


def _pivot(excess):
    if sum(excess.values()) > 8:
        return None
    score = {p: sum(excess[e] for e in E if e == p or set(p).isdisjoint(e))
             for p in E}
    chosen = min(E, key=score.get)
    assert score[chosen] <= 2
    return chosen


def _adaptive(b, c, raw):
    if not isinstance(raw, bool):
        raise ValueError("raw must be Boolean")
    _, b, c = validate(ALPHA, b, c)
    pivot = _pivot({e: f.gcd(f.diff()).degree() for e, f in b.items()})
    if pivot is None:
        return None, None, None, ()
    inside = tuple(e for e in E if e == pivot or set(pivot).isdisjoint(e))
    selected = inside[:2] if raw else ()
    a, d = (_wronskian(b, c, i) for i in pivot)
    W = a.gcd(d).monic()
    deg = W.degree()+10-max(a.degree(), d.degree())
    if deg != 8 or W.gcd(prod(b[e] for e in inside)).degree() > 2:
        return None, None, pivot, selected
    # Two independent rows of P suffice over the function field.
    full = matrix(ALPHA, b, c, selected)
    base = full[:34, :].col_join(full[85:, :]) if raw else full[:34, :]
    if raw:
        return base, None, pivot, selected
    lift = _lift(c, pivot, a.exquo(W), d.exquo(W))
    return base*lift, lift, pivot, ()


def adaptive_matrix80(b, constants, *, raw=True):
    """Return (matrix or None, pivot or None, tested pairs).

    raw=True gives 46 by 25 with two internal pairs. raw=False gives
    34 by 16 after the two components have been prescribed up to scale.
    """
    mat, _, pivot, selected = _adaptive(b, constants, raw)
    return mat, pivot, selected


def adaptive_test80(b, constants, *, raw=True):
    """Return (rank, s) using the conventions of pair80."""
    mat, lift, _, _ = _adaptive(b, constants, raw)
    if mat is None:
        return None, None
    if mat.shape != ((46, 25) if raw else (34, 16)):
        raise ArithmeticError("unexpected decision matrix")
    ker = mat.nullspace()
    if not ker:
        return mat.cols, None
    if len(ker) != 1:
        raise ArithmeticError("unexpected kernel dimension")
    y = ker[0] if raw else lift*ker[0]
    ans = {i: pol(sum(y[5*(i-1)+j]*x**j for j in range(5))) for i in V}
    return mat.cols-1, ans
