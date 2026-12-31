"""GST v3.81. Determine the constants, decide and reconstruct on x = X/Y."""
from itertools import combinations, product
from math import prod

from local81 import _ALPHA, pair81
from one81 import one81
from weighted77 import E, V, pol, qforms, validate, x, _pair
from sympy import Matrix, Rational, symbols, expand

__all__ = ["x", "constants81", "recover81"]


def _combination(A, B, C):
    """Solve u A + v B = C for constants when A and B are independent."""
    r = A.degree()
    for t in range(max(r, B.degree()) + 1):
        det = A.nth(r)*B.nth(t)-B.nth(r)*A.nth(t)
        if det:
            u = (C.nth(r)*B.nth(t)-B.nth(r)*C.nth(t))/det
            v = (A.nth(r)*C.nth(t)-C.nth(r)*A.nth(t))/det
            return (u, v) if u and v and u*A+v*B == C else None
    raise ArithmeticError("independent polynomial products required")


def _solve(P):
    """P contains the ten unscaled squares. Also useful for synthetic tests."""
    c = dict.fromkeys([(1, i) for i in V[1:]]+[(2, 3)], Rational(1))
    for k in (4, 5):
        solution = _combination(P[1, 2]*P[3, k], -P[1, 3]*P[2, k],
                                -P[1, k]*P[2, 3])
        if solution is None:
            return None
        c[3, k], c[2, k] = solution
    left = P[1, 2]*P[4, 5]
    right = P[1, 4]*P[2, 5]*c[2, 5]-P[1, 5]*P[2, 4]*c[2, 4]
    c[4, 5] = right.nth(left.degree())/left.LC()
    if not c[4, 5] or right != c[4, 5]*left:
        return None
    p = {e: c[e]*P[e] for e in E}
    for i, j, k, l in combinations(V, 4):
        if not (p[i, j]*p[k, l]-p[i, k]*p[j, l]+p[i, l]*p[j, k]).is_zero:
            return None
    return c


def constants81(b):
    """Return the normalized constants, or None for an inconsistent system."""
    from collections.abc import Mapping
    if not isinstance(b, Mapping) or len(b) != 10 or not all(map(_pair, b)):
        raise ValueError("use the ten increasing pairs as keys")
    b = {e: pol(f) for e, f in b.items()}
    if any(f.degree() != 6 for f in b.values()):
        raise ValueError("choose a chart retaining all ten degrees")
    if any(f.gcd(g).degree() for f, g in combinations(b.values(), 2)):
        raise ValueError("the ten sextics must be pairwise coprime")
    return _solve({e: f**2 for e, f in b.items()})


def _recover(q, i, j, u, v):
    a = {i: u, j: v}
    for t in V:
        if t != i and t != j:
            quotient, remainder = (q[i, t]*v-q[j, t]*u).div(q[i, j])
            if not remainder.is_zero:
                raise ArithmeticError("inexact recovery")
            a[t] = quotient
    if any(f.is_zero or f.degree() > 2 for f in a.values()):
        raise ArithmeticError("invalid quadratic tuple")
    for r, s, t in combinations(V, 3):
        if q[r, s]*a[t] != q[r, t]*a[s]-q[s, t]*a[r]:
            raise ArithmeticError("plane identity failed")
    diff = {e: q[e]*prod(a[t] for t in V if t not in e) for e in E}
    F = {1: pol(0), **{h: diff[1, h] for h in V[1:]}}
    for r, s in E:
        if (F[s]-F[r] != diff[r, s] or diff[r, s].is_zero
                or diff[r, s].degree() > 30):
            raise ArithmeticError("invalid difference")
    return a, F


def recover81(b, constants=None, *, pair=None, single=False, selected=None):
    """Return (a,F) as Poly dictionaries on acceptance, else None.

    When constants are omitted the normalized constant test is included.
    Supply selected only for the single-Wronskian option.
    """
    if not single and selected is not None:
        raise ValueError("selected requires single=True")
    if constants is None:
        constants = constants81(b)
        if constants is None:
            return None
    _, b, c = validate(_ALPHA, b, constants)
    if c[2, 3] != 1 or any(c[1, i] != 1 for i in V[1:]):
        raise ValueError("expected normalized constants")
    out = one81(b, c, pair, selected) if single else pair81(b, c, pair)
    if out is None:
        return None
    return _recover(qforms(b, c), *out)


def _checks():
    # Normalized positions on an affine line give Pluecker coordinates.
    for n in range(1, 11):
        p = {1: None, 2: pol(0), 3: pol(1), 4: pol(x+n), 5: pol(x*x-n)}
        c = {e: Rational(1) if 1 in e or e == (2, 3) else Rational(n+e[0], e[1])
             for e in E}
        m = {e: pol(1) if i == 1 else (p[j]-p[i]).mul_ground(1/c[e])
             for e in E for i, j in [e]}
        assert _solve(m) == c
        assert _solve({**m, (4, 5): m[4, 5]+pol(1)}) is None
    b = {e: pol(x**6-i) for i, e in enumerate(E, 1)}
    assert constants81(b) is None
    assert recover81(b) is None and recover81(b, single=True) is None
    print("Constants: 10 synthetic solutions, 10 altered minors and an inconsistent sextic input.")
    a = {i: pol((x+i)**min(2, i-1)) for i in V}
    z = {i: pol((x-i)**22) for i in V}
    q = {(i, j): z[i]*a[j]-z[j]*a[i] for i in V for j in V if i != j}
    for i, j in E:
        rec, F = _recover(q, i, j, a[i], a[j])
        assert rec == a
        assert all(F[s]-F[r] == q[r, s]*prod(a[t] for t in V if t not in (r, s))
                   for r, s in E)
    for e in ((3, 4), (1, 3)):
        try:
            _recover({**q, e: q[e]+pol(1)}, 1, 2, a[1], a[2])
        except ArithmeticError:
            continue
        raise AssertionError("altered minor accepted")
    print("Synthetic reconstruction: 10 pivots, 100 differences and 2 altered minors.")
    # Degree passage at a simple pivot root. Outside rows are units.
    orders = [(i, j) for i, j in product(range(11), repeat=2) if min(i, j) <= 1]
    assert all(min(i, j)-min(i, j, 1) == 0 for i, j in orders)
    print("Simple pivot root: overlap removed for all", len(orders), "admissible order pairs.")
    R = Matrix([[int(k in e) for k in V] for e in E])
    assert all(sum(len(set(e) & set(f)) == 1 for f in E) == 6 for e in E)
    assert R.rank() == 5 and R*Matrix([-36]*5) == Matrix([-72]*10)
    assert all(sum(pattern) for pattern in product((-1, 1), repeat=5))
    d, y, t = symbols("d y t")
    vals = [4*d/5]+[-d/5]*4
    H = 30*sum(v**4 for v in vals)-7*sum(v**2 for v in vals)**2
    assert expand(H-8*d**4) == 0
    for sign in (-1, 1):
        # If T = sign*d + y*t mod t^2, the linear coefficient forces y=0.
        assert expand((sign*d+y*t)**2-d**2).coeff(t, 1) == 2*sign*d*y
    print("Residues: six separating edges per pair, unique sums -36, 32 sign patterns.")
    print("Centered quartic and both double-root signs verified symbolically.")
    print("Synthetic data are not global examples.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    _checks()
