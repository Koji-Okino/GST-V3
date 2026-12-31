"""GST v3.81. Two internal sextic congruences and one signed Wronskian.

Use Linux or WSL, Python 3.10+ and trusted exact rational data in x=X/Y.
All ten sextics retain degree six. Supply the normalized constants from
the constant test. weighted77 caps address space at 27,500,000,000 bytes.
"""
from local81 import _ALPHA, _BLOCK, _pivots, _row
from weighted77 import E, V, _pair, pol, qforms, validate, x
from sympy import Matrix

__all__ = ["x", "one81", "one_test81"]


def _matrix(b, q, pair, edges):
    """Coefficients of Q_ih v - Q_jh u, first u then v in ascending powers."""
    i, j = pair
    rows = []
    for e in edges:
        h = next(k for k in V if (k in e) != (i in e))
        cols = [(f*x**a).rem(b[e]) for f in (-q[j, h], q[i, h]) for a in range(3)]
        rows.extend([[col.nth(k) for col in cols] for k in range(6)])
    return Matrix(rows)


def _primitive(mat):
    # A coprime quadratic solution forces every other solution to be
    # proportional by a cross product of degree four modulo a sextic.
    ker = mat.nullspace()
    if len(ker) != 1:
        return None
    vec = ker[0]
    u, v = (pol(sum(vec[k+a]*x**a for a in range(3))) for k in (0, 3))
    # If both degrees drop, the degree-two homogenizations share Y.
    if (u.is_zero or v.is_zero or max(u.degree(), v.degree()) != 2
            or u.gcd(v).degree() != 0):
        return None
    return u, v


def _divides(w, u, modulus):
    # The affine quotient represents a homogeneous octic exactly when
    # there is no remainder and its degree is at most eight.
    quotient, rest = w.div(u)
    return rest.is_zero and quotient.degree() <= 8 and w.gcd(modulus).degree() == 0


def one81(b, constants, pair=None, selected=None):
    """Return (i, j, u, v) on acceptance, or None on rejection.

    The default pivot is the first eligible increasing pair. An explicit
    one must have a squarefree block after the preliminary tests. Select
    any two distinct increasing pairs in that block. The default uses the
    pivot and the first edge disjoint from it. Homogenize u,v to degree
    two. Invalid mathematical inputs and invalid choices raise ValueError.
    """
    if pair is not None and not _pair(pair):
        raise ValueError("expected (i, j) with 1 <= i < j <= 5")
    if selected is not None:
        try:
            selected = tuple(selected)
        except TypeError as exc:
            raise ValueError("expected two increasing pairs") from exc
        if len(selected) != 2 or not all(map(_pair, selected)) or len(set(selected)) != 2:
            raise ValueError("expected two distinct increasing pairs")
    _, b, c = validate(_ALPHA, b, constants)
    choices = _pivots({e: f.gcd(f.diff()).degree() for e, f in b.items()})
    if not choices:
        return None
    if pair is None:
        pair = choices[0]
    elif pair not in choices:
        raise ValueError("the pivot and its complementary triangle must be squarefree")
    if selected is None:
        selected = _BLOCK[pair][:2]
    elif any(e not in _BLOCK[pair] for e in selected):
        raise ValueError("both pairs must belong to the pivot block")
    solution = _primitive(_matrix(b, qforms(b, c), pair, selected))
    if solution is None:
        return None
    u, v = solution
    i, j = pair
    if not _divides(_row(b, c, i), u, b[pair]):
        return None
    return i, j, u, v


def one_test81(b, constants):
    """Use the default pivot and moduli. Return True exactly at completion."""
    return one81(b, constants) is not None


def _checks():
    import sys
    from itertools import combinations
    from math import prod
    from unittest.mock import patch
    from sympy import Rational, eye

    mod = sys.modules[__name__]
    b = {e: pol(x**6-n) for n, e in enumerate(E, 1)}
    c = {e: Rational(n+3, n) for n, e in enumerate(E, 1)}
    q0 = qforms(b, c)
    u, v = pol(x**2+1), pol(x+2)
    vec = Matrix([1, 0, 1, 2, 1, 0])
    trials = 0
    for pair in E:
        i, j = pair
        block = _BLOCK[pair]
        # Independent synthetic plane. The chosen pivot minor is the
        # product of its four moduli. Other minors need not be input minors.
        Q = prod(b[e] for e in block)
        a = {k: pol(k+1) for k in V}
        a[i], a[j] = u, v
        z = dict.fromkeys(V, pol(0))
        z[i] = (Q*v.invert(u)).rem(u)
        z[j] = (z[i]*v-Q).exquo(u)
        q = {(k, l): z[k]*a[l]-z[l]*a[k] for k in V for l in V if k != l}
        assert q[pair] == Q and all(q[i, h].gcd(Q).degree() == 0
                                    for h in V if h not in pair)
        for edges in combinations(block, 2):
            # Check the signed matrix against direct remainders of the
            # original product minors, independently of the plane above.
            expected = []
            for e in edges:
                h = min(set(V)-set(pair)) if e == pair else e[0]
                f = (q0[i, h]*v-q0[j, h]*u).rem(b[e])
                expected.extend(f.nth(k) for k in range(6))
            mat = _matrix(b, q0, pair, edges)
            assert mat.shape == (12, 6) and mat*vec == Matrix(expected)
            assert _matrix(b, q, pair, edges).rank() == 5
            W = pol((x+5)**(trials % 9))
            with patch.object(mod, "validate", return_value=(None, b, c)), \
                 patch.object(mod, "qforms", return_value=q), \
                 patch.object(mod, "_row", return_value=W*u) as row:
                r, s, U, V0 = one81(b, c, pair, edges)
                row.assert_called_once_with(b, c, i)
                assert (r, s) == pair and U*v == V0*u
                scale = U.exquo(u)
                assert not scale.is_zero and scale.degree() == 0
                for h in V:
                    if h not in pair:
                        recovered = (q[i, h]*V0-q[j, h]*U).exquo(Q)
                        assert recovered == scale*a[h]
            trials += 1
    assert trials == 60
    print("10 pivots, 60 selections: signed actions and synthetic rank-five kernels.")
    print("One Wronskian call per acceptance, 180 reconstructed entries, infinity orders 0 to 8.")

    # Isolate the degree and kernel conditions from any global input.
    for n in range(3):
        for m in range(11-n):
            f = pol((x+2)**n)
            assert _divides(f*pol((x+3)**m), f, b[E[0]]) == (m <= 8)
    assert not _divides(pol(x**10), u, b[E[0]])
    assert not _divides(u*b[E[0]], u, b[E[0]])
    assert _primitive(eye(6)) is None and _primitive(eye(6)[:4, :]) is None
    for bad in ([1,0,0,0,1,0], [0,1,0,0,0,1], [0,0,0,1,0,1], [1,0,1,0,0,0]):
        d = Matrix(bad)
        assert _primitive((d.T*d)[0]*eye(6)-d*d.T) is None
    print("30 homogeneous quotient tests, 2 division or overlap rejections, 6 kernel controls.")

    with patch.object(mod, "validate", return_value=(None, b, c)), \
         patch.object(mod, "_row", side_effect=AssertionError("unexpected row")):
        for edges in (1, (), E[:1], E[:2], (E[0], E[0]), ((True, 2), (3, 4))):
            try:
                one81(b, c, E[0], edges)
            except ValueError:
                continue
            raise AssertionError("invalid selection accepted")
        assert one_test81(b, c) is False
    print("6 invalid selections and a default kernel rejection before differentiation.")
    print("Synthetic planes and substituted rows only. No global example.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    _checks()
