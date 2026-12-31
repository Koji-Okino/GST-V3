"""GST v3.75. Exact arithmetic over Q in a chart preserving all sextic degrees."""
from base71 import E, V, coprime, pol, prod, solve_constants, x
from functools import reduce
from itertools import combinations
from sympy import sympify, Float


def kappa(c, i):
    return prod(c[i, j] if i < j else -c[j, i] for j in V if j != i)


def wr(U, V0):
    """Affine U'V - UV', the dehomogenized normalized Jacobian."""
    return U.diff() * V0 - U * V0.diff()


def residual(b, c, i):
    """Normalized w_i. Assumes the constant test has succeeded."""
    j, k, l, n = (r for r in V if r != i)
    U = b[j, k] * b[l, n]
    V0 = b[j, l] * b[k, n]
    Z = b[j, n] * b[k, l]
    alpha = c[j, k] * c[l, n]
    beta = c[j, l] * c[k, n]
    W = wr(U, V0).exquo(Z)
    if W.is_zero:
        raise ArithmeticError("unexpected zero Wronskian")
    return (-1)**(i-1) * kappa(c, i) * alpha * beta * W


def common(forms, degree):
    """Return monic affine gcd, order at infinity, homogeneous gcd degree."""
    forms = list(forms)
    if not forms or any(f.is_zero or f.degree() > degree for f in forms):
        raise ValueError("nonzero forms of the declared homogeneous degree required")
    h = reduce(lambda a, b: a.gcd(b), forms).monic()
    infinity = degree - max(f.degree() for f in forms)
    return h, infinity, h.degree() + infinity


def inputs(data):
    if set(data) != set(E):
        raise ValueError("ten keys i < j required")
    b = {}
    for e in E:
        if isinstance(data[e], (str, bytes)):
            raise ValueError("use polynomial expressions rather than strings")
        f = sympify(data[e])
        if f.has(Float):
            raise ValueError("supply exact rational coefficients")
        b[e] = pol(f)
    if any(f.degree() != 6 for f in b.values()) or not coprime(b.values()):
        raise ValueError("pairwise coprime sextics in a degree-preserving chart required")
    return b


def screen(b):
    counts = {e: b[e].gcd(b[e].diff()).degree() for e in E}
    N = 60 - sum(counts.values())
    return N, next((e for e in E if counts[e] == 0), None)


def classify(forms):
    """Apply the final test only to a valid complementary triple or all five."""
    if len(forms) not in (3, 5):
        raise ValueError("three or five forms required")
    _, _, g = common(forms, 10)
    if g > 8:
        raise ArithmeticError("gcd degree exceeds the proven bound")
    return ("completion" if g == 8 else "gcd"), g


def decide(data):
    b = inputs(data)
    c = solve_constants(b)
    if c is None:
        return "constants", None
    N, e = screen(b)
    if N < 52:
        return "roots", N
    if e is None:
        raise ArithmeticError("missing squarefree sextic")
    return classify([residual(b, c, i) for i in V if i not in e])


def qforms(b, c):
    Q = {}
    for i, j in E:
        Q[i, j] = c[i, j]*b[i, j]*prod(b[e] for e in E if set(e).isdisjoint((i, j)))
        Q[j, i] = -Q[i, j]
    return Q


def reconstruct(data):
    """Use all five residuals. Return (a,F) in the affine chart or None."""
    b = inputs(data)
    c = solve_constants(b)
    if c is None:
        return None
    w = {i: residual(b, c, i) for i in V}
    if classify(list(w.values()))[0] != "completion":
        return None
    h, _, _ = common(w.values(), 10)
    a = {i: w[i].exquo(h) for i in V}
    # The common power of Y disappears at Y=1. Rehomogenize each quotient to degree 2.
    Q = qforms(b, c)
    if any(Q[i, j]*a[k] != Q[i, k]*a[j]-Q[j, k]*a[i]
           for i, j, k in combinations(V, 3)):
        raise ArithmeticError("plane equation")
    if (any(p.degree() > 2 for p in a.values()) or
        sum(p.degree() < 2 for p in a.values()) > 1 or
        not coprime(list(a.values()) + list(b.values()))):
        raise ArithmeticError("factor check")
    D = {(i, j): Q[i, j]*prod(a[k] for k in V if k not in (i,j)) for i,j in E}
    F = {1: pol(0), **{j: D[1,j] for j in V if j > 1}}
    if any(F[j]-F[i] != D[i,j] for i,j in E):
        raise ArithmeticError("additivity")
    return a, F


def pair_divisions(Q, i, j, wi, wj):
    """Equation (12). The caller supplies two *normalized* residuals."""
    h, _, degree = common([wi, wj], 10)
    if degree != 8:
        return False
    u, v = wi.exquo(h), wj.exquo(h)
    for k in V:
        if k in (i, j):
            continue
        t, r = (Q[i, k]*v-Q[j, k]*u).div(Q[i, j])
        if not r.is_zero or t.degree() > 2:
            return False
    return True


def decide_pair(data, pivot=(1, 2)):
    """Alternative two-residual test. Return a Boolean."""
    if pivot not in E:
        raise ValueError("use a pair i < j")
    b = inputs(data)
    c = solve_constants(b)
    if c is None:
        return False
    i, j = pivot
    return pair_divisions(qforms(b, c), i, j, residual(b, c, i), residual(b, c, j))
