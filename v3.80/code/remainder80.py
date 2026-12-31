"""GST v3.80. Two residual Wronskians and at most two remainder coefficients.

Linux or WSL, Python 3.10+. Use trusted rational data in x=X/Y in a chart
preserving all ten input degrees. The dictionaries b and constants use
increasing integer pairs from labels 1 through 5. Supply the constants
after the constant test. Invalid inputs raise ValueError. weighted77
limits address space to 27,500,000,000 bytes. Run this module directly
to reproduce the synthetic checks.
"""
from adaptive80 import _pivot
from pair80 import _wronskian
from weighted77 import E, V, pol, x, validate, qforms
from fixed78 import ALPHA, _forms30
from itertools import combinations
from math import prod

__all__ = ["x", "remainder_test80", "remainder_recover80"]


def _indices(b):
    excess = {e: f.gcd(f.diff()).degree() for e, f in b.items()}
    pivot = _pivot(excess)
    if pivot is None:
        return None
    # At most two excess degrees occur in the block, so its disjoint
    # triangle contains a squarefree edge. E is lexicographically ordered.
    l, m = next(e for e in E if set(pivot).isdisjoint(e) and not excess[e])
    k = next(h for h in V if h not in pivot and h not in (l, m))
    return (*pivot, k, l, m)


def _minor(b, constants, i, j):
    """Evaluate a single signed Q entry."""
    e = (i, j) if i < j else (j, i)
    sign = 1 if i < j else -1
    return sign*constants[e]*b[e]*prod(b[f] for f in E if set(e).isdisjoint(f))


def _top_zero(R, c):
    return all(R.nth(j) == 0 for j in range(5, 5-c, -1))


def _accepted(b, constants):
    """Internal test on validated data. Keep both quotients for recovery."""
    labels = _indices(b)
    if labels is None:
        return None
    i, j, k, l, m = labels
    wi, wj = (_wronskian(b, constants, h) for h in (i, j))
    W = wi.gcd(wj).monic()
    infinity = min(10-wi.degree(), 10-wj.degree())
    if W.degree()+infinity != 8:
        return None
    # Q_ij has affine degree 24. It cannot share any factor at infinity.
    c = W.gcd(_minor(b, constants, i, j)).degree()
    if c > 2:
        return None
    u, v = wi.exquo(W), wj.exquo(W)
    if c:
        modulus = b[l, m]
        qkl = _minor(b, constants, k, l)
        qil = _minor(b, constants, i, l)
        R = (u*qkl*qil.invert(modulus)).rem(modulus)
        if not _top_zero(R, c):
            return None
    return (i, j), u, v


def remainder_test80(b, constants):
    """Return True exactly for completion, with no matrix or third Wronskian.

    Reject excess above eight, a homogeneous pair gcd degree other than
    eight or overlap c above two. For c=0 accept immediately. For c=1
    inspect the coefficient of x**5. For c=2 also inspect that of x**4.
    """
    _, b, constants = validate(ALPHA, b, constants)
    return _accepted(b, constants) is not None


def _recover_pair(q, pivot, u, v):
    i, j = pivot
    a = {i: u, j: v}
    for h in V:
        if h not in pivot:
            a[h], rest = (q[i, h]*v-q[j, h]*u).div(q[i, j])
            if not rest.is_zero or a[h].is_zero or a[h].degree() > 2:
                raise ArithmeticError("inconsistent quadratic reconstruction")
    if any(q[r, s]*a[t] != q[r, t]*a[s]-q[s, t]*a[r]
           for r, s, t in combinations(V, 3)):
        raise ArithmeticError("inconsistent plane equations")
    return a, _forms30(q, a)


def remainder_recover80(b, constants):
    """Run the decision and recover (a, F) on acceptance, else return None.

    Call this directly if reconstruction is wanted. Homogenize a to degree
    two and F to degree thirty. The first entry of F is zero. All ten
    plane equations and all ten pair differences are checked.
    """
    _, b, constants = validate(ALPHA, b, constants)
    data = _accepted(b, constants)
    if data is None:
        return None
    return _recover_pair(qforms(b, constants), *data)


def _checks():
    from collections import Counter
    from itertools import product
    import sys
    from unittest.mock import patch
    from sympy import Rational

    module = sys.modules[__name__]

    # Given H of degree <= c+2 and C of degree c, construct R such that
    # C*R = H modulo a squarefree sextic. Include zero and all degree drops.
    B = pol(2*x**6-3*x+7)
    assert B.gcd(B.diff()).degree() == 0
    counts = Counter()
    for expr in (1, x-1, x+2, x**2+1, (x-1)**2, (x-1)*(x+2)):
        C = pol(expr)
        c = C.degree()
        inv = C.invert(B)
        for coeffs in product((-1, 0, 1), repeat=c+3):
            H = pol(sum(a*x**j for j, a in enumerate(coeffs)))
            R = (H*inv).rem(B)
            assert (C*R).rem(B) == H
            assert _top_zero(R, c) == (R.degree() <= 2) == H.rem(C).is_zero
            counts[c, _top_zero(R, c)] += 1
    assert [counts[c, True] + counts[c, False] for c in range(3)] == [27, 162, 729]
    print("Coefficient tests (c, passed, failed):",
          [(c, counts[c, True], counts[c, False]) for c in range(3)])

    b = {e: pol(x**6-n**6) for n, e in enumerate(E, 1)}
    constants = {e: Rational(-n-1, n) for n, e in enumerate(E, 1)}
    q = qforms(b, constants)
    assert all(_minor(b, constants, *e) == f for e, f in q.items())
    assert _indices(b) == (1, 2, 5, 3, 4)
    # Exactly eight double roots. The disjoint edges 34 and 45 are
    # repeated, so 35 is the first squarefree choice for pivot 12.
    rep = {e: pol((x-n)**2*((x-n)**4+1)) for n, e in enumerate(E, 1)}
    mixed = {**rep, (1, 2): b[1, 2], (3, 5): b[3, 5]}
    assert _indices(mixed) == (1, 2, 4, 3, 5)
    assert _indices(rep) is None
    print("20 oriented minors. Pivot checks at total excess 0, 8 and 10.")

    # Each original sextic is constant modulo each of the other nine.
    # These inputs bypass validation only for exercising the test branches.
    u, v = pol(x**2+2), pol(2*x+1)
    def check(data, W, expected):
        with patch.object(module, "validate", return_value=(None, data, constants)), \
             patch.object(module, "_wronskian", side_effect=(W*u, W*v)) as wr:
            assert remainder_test80(data, constants) is expected
            assert [call.args[2] for call in wr.call_args_list] == [1, 2]

    for c, C in enumerate((pol(1), pol(x-1), pol(x**2-1))):
        for infinity in range(9-c):
            check(b, C*pol(x+17)**(8-c-infinity), True)
        # Add a leading term of degree 5 or 4 to the remainder.
        for degree in range(5, 5-c, -1):
            changed = {**b, (3, 5): b[3, 5]+pol(x**(degree-2))}
            assert _indices(changed) == (1, 2, 5, 3, 4)
            check(changed, C*pol(x+17)**(8-c), False)
    check(b, pol((x**2-1)*(x-8)*(x+17)**5), False)
    with patch.object(module, "validate", return_value=(None, b, constants)), \
         patch.object(module, "_wronskian", side_effect=(pol(x**10), pol(1))):
        assert remainder_recover80(b, constants) is None
    with patch.object(module, "validate", return_value=(None, rep, constants)), \
         patch.object(module, "_wronskian", side_effect=AssertionError("early exit")):
        assert not remainder_test80(rep, constants)
    print("24 synthetic acceptances with varying orders at infinity.")
    print("3 leading-coefficient rejections and 3 preliminary rejections.")

    # Independent synthetic minors of a plane. The quadratics include
    # affine degrees 0, 1 and 2. No third Wronskian is available.
    a = {i: pol((x+i)**min(2, i-1)) for i in V}
    z = {i: pol((x-i)**22) for i in V}
    q = {(i, j): z[i]*a[j]-z[j]*a[i] for i in V for j in V if i != j}
    for i, j in E:
        h, F = _recover_pair(q, (i, j), a[i], a[j])
        assert h == a and F[1].is_zero
        assert all(F[s]-F[r] == q[r, s]*prod(a[t] for t in V if t not in (r, s))
                   for r, s in E)
    for edge in ((1, 3), (3, 4)):
        try:
            _recover_pair({**q, edge: q[edge]+pol(1)}, (1, 2), a[1], a[2])
        except ArithmeticError:
            pass
        else:
            raise AssertionError("inconsistent reconstruction accepted")
    print("Recovery: 10 synthetic pivots, 100 pair differences, 2 inconsistent minors.")

    for fn in (remainder_test80, remainder_recover80):
        for data in (b, {**b, (1, 2): x**5}, {**b, (1, 2): b[1, 3]}):
            try:
                fn(data, constants)
            except ValueError:
                pass
            else:
                raise AssertionError("invalid input accepted")
    print("6 input controls. No global sextic example is asserted.")


if __name__ == "__main__":
    _checks()
