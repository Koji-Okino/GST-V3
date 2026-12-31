"""GST v3.80. Detect a false positive of a raw six-pair system.

Use trusted rational data with x = X/Y in a chart preserving all ten
sextic degrees. Supply constants after the constant test. Both input
dictionaries use the ten increasing pairs of labels 1 through 5.
weighted77 installs the 27,500,000,000-byte address-space limit.
Run this module as a script to check the graph and binary-form algebra.
"""
from weighted77 import E, x, pol, _pair, validate
from pair80 import _wronskian
from itertools import combinations
from math import prod
from sympy import Matrix

if not __debug__:
    raise RuntimeError("Run without -O")

__all__ = ["x", "obstruction_pairs", "obstruction80"]


def _six(selected):
    try:
        edges = tuple(selected)
    except TypeError as exc:
        raise ValueError("expected six increasing pairs") from exc
    if len(edges) != 6 or not all(map(_pair, edges)) or len(set(edges)) != 6:
        raise ValueError("use six distinct pairs (i,j) with 1 <= i < j <= 5")
    return edges


def obstruction_pairs(selected):
    """List pivots with all four factors of Q tested, in increasing order."""
    edges = _six(selected)
    return tuple(p for p in E if p in edges and
                 all(e in edges for e in E if set(p).isdisjoint(e)))


def _unique(columns, rhs):
    """Solve in S_24 with independent columns, preserving powers of Y."""
    polys = list(columns) + [rhs]
    if any(p.degree() > 24 for p in polys):
        raise ArithmeticError("degree exceeds 24")
    # Row k represents X**k Y**(24-k), including zero coefficients.
    aug = Matrix([[p.nth(k) for p in polys] for k in range(25)])
    rref, pivots = aug.rref()
    n = len(polys)-1
    if pivots[:n] != tuple(range(n)):
        raise ArithmeticError("unexpected dependent columns")
    if n in pivots:
        return None
    return [rref[k, n] for k in range(n)]


def _quartic(coeff):
    return pol(sum(a*x**k for k, a in enumerate(coeff)))


def _obstruction(u, v, q, d):
    """Internal test on pivot decics u,v and coprime degree-24 forms q,d."""
    if (u.is_zero or v.is_zero or max(u.degree(), v.degree()) > 10
            or q.degree() != 24 or d.degree() != 24 or q.gcd(d).degree()):
        raise ValueError("expected two nonzero decics and coprime inputs of degree 24")
    # If both degrees drop, Y is a common projective factor.
    if max(u.degree(), v.degree()) < 10 or u.gcd(v).degree():
        return None
    values = _unique([p*x**k for p in (v**2, -u**2) for k in range(5)], q)
    if values is None:
        return None
    A, B = _quartic(values[:5]), _quartic(values[5:])
    if A*v**2-B*u**2 != q:
        raise ArithmeticError("incorrect quartic representation")
    uv = u*v
    quotient, rem = d.div(uv)
    # An affine quotient of degree >4 would require a pole at infinity.
    if rem.is_zero and quotient.degree() <= 4:
        return "zero", A, B, None, None
    # In the second branch, a common root of d and uv would kill q.
    if d.gcd(uv).degree():
        return None
    values = _unique([d]+[-2*uv*x**k for k in range(5)], A*v**2+B*u**2)
    if values is None or not values[0]:
        return None
    c, h = values[0], _quartic(values[1:])
    if c*d != A*v**2+B*u**2+2*h*uv:
        raise ArithmeticError("incorrect scalar relation")
    return "nonzero", A, B, c, h


def obstruction80(b, constants, selected, pair=None):
    """Return a certificate exactly for a raw false positive, else None.

    Choose any six tested edges with at least one obstruction_pairs pivot.
    By default the first such pivot is used. An invalid choice raises
    ValueError. A certificate means that a nonzero raw syzygy exists and
    completion is impossible. None alone does not decide completion.

    Return ("zero", A, B, None, None) when w_i w_j divides D, or
    ("nonzero", A, B, c, h) when c D = A w_j^2 + B w_i^2 + 2 h w_i w_j.
    In both cases Q_ij = A w_j^2 - B w_i^2. Homogenize A, B and h (when
    present) to degree four. The names refer to the two scalar branches.
    """
    edges = _six(selected)
    choices = obstruction_pairs(edges)
    if not choices:
        raise ValueError("no pivot has all four factors of Q tested")
    if pair is None:
        pair = choices[0]
    elif not _pair(pair) or pair not in choices:
        raise ValueError("choose a pivot from obstruction_pairs(selected)")
    _, b, constants = validate((2,)*5, b, constants)
    u, v = (_wronskian(b, constants, i) for i in pair)
    q = constants[pair]*b[pair]*prod(b[e] for e in E if set(pair).isdisjoint(e))
    d = prod(b[e] for e in E if e not in edges)
    return _obstruction(u, v, q, d)


def _checks():
    from collections import Counter
    from sympy import Rational, symbols, expand

    counts = Counter()
    for edges in combinations(E, 6):
        omitted = set(E)-set(edges)
        expected = tuple(p for p in E if all(len(set(p) & set(e)) == 1
                                             for e in omitted))
        assert obstruction_pairs(reversed(edges)) == expected
        counts[len(expected)] += 1
    assert counts == {0: 75, 1: 120, 2: 15}
    print("210 six-pair sets. Pivots: 75 with none, 120 with one, 15 with two.")

    X, Y = symbols("X Y")

    def affine(f):
        return pol(f.subs({X: x, Y: 1}))

    def binary(p):
        return sum(p.nth(k)*X**k*Y**(4-k) for k in range(5))

    A = X**4 + 2*Y**4
    B = 2*X**4 + 3*Y**4
    h = X**3*Y - X*Y**3
    c = Rational(-3, 2)
    F = X**4 + 7*Y**4
    U, V = X**10, (X-Y)**10
    cases = Counter()
    for u, v in ((U, V), (V, U), (Y**10, V), (V, Y**10),
                 (X**7*Y**3, V), (V, X**7*Y**3)):
        Q = A*v**2-B*u**2
        for kind in (("zero", "nonzero") if u in (U, V) and v in (U, V)
                     else ("nonzero",)):
            D = u*v*F if kind == "zero" else (A*v**2+B*u**2+2*h*u*v)/c
            branch, a, b, scalar, shift = _obstruction(*map(affine, (u, v, Q, D)))
            assert branch == kind and expand(binary(a)-A) == expand(binary(b)-B) == 0
            if kind == "zero":
                assert scalar is None and shift is None
                zi, zj = A*v, B*u
                assert expand(zi*u*F-A*D) == expand(zj*v*F-B*D) == 0
            else:
                assert scalar == c and expand(binary(shift)-h) == 0
                zi, zj, H = A*v+h*u, B*u+h*v, h**2-A*B
                assert expand(zi*v+zj*u-c*D) == 0
                assert expand(zi**2-H*u**2-c*A*D) == 0
                assert expand(zj**2-H*v**2-c*B*D) == 0
            assert expand(zi*v-zj*u-Q) == 0
            cases[kind] += 1
    assert cases == {"zero": 2, "nonzero": 6}
    print("Binary-form identities: 2 zero and 6 nonzero branch certificates.")
    print("Four nonzero cases include a pivot decic vanishing at infinity.")

    Q = A*V**2-B*U**2
    D = (A*V**2+B*U**2+2*h*U*V)/c
    bad = [
        (U, X*(X-Y)**9, Q, D),                # common finite zero
        (Y**10, X**9*Y, Q, D),    # common zero at infinity
        (U, V, Q+X**10*Y**14, D),             # no quartic representation
        (U, V, Q, D+Y**24),                   # no scalar relation
        (U, V, Q, U*(X+Y)**14),               # only one decic divides
        (Y**10, V, A*V**2-B*Y**20, V*X**14),  # only affine divisibility
    ]
    for args in bad:
        assert _obstruction(*map(affine, args)) is None
    print("Six negative algebra controls, including affine-only divisibility.")

    pivot_set = ((1, 2), (3, 4), (3, 5), (4, 5), (1, 3), (1, 4))
    valid_shape = {e: (x-i)**6 for i, e in enumerate(E)}
    constants = dict.fromkeys(E, 1)
    controls = [(None, None), (E[:5], None), (E[:5]+E[:1], None),
                (E[:5]+((True, 3),), None), (tuple(e for e in E if 1 not in e), None),
                (pivot_set, (2, 1)), (pivot_set, (1, 3)), (pivot_set, None)]
    for edges, pair in controls:
        try:
            obstruction80(valid_shape, constants, edges, pair)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input accepted")
    print("Eight selection, pivot or input validation controls.")
    print("Synthetic algebra only. No global sextic example is asserted.")


if __name__ == "__main__":
    _checks()
