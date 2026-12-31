"""GST v3.77. Exact tests of (3) and (4), Python 3.10+, Linux or WSL.

Use a rational chart preserving every input degree. Forms are dehomogenized
at Y=1, with x=X/Y. The prescribed weights are in label order 1 through 5
or keyed by those labels. Both b and c use the ten keys (i,j) with i<j.
Only trusted, in-memory mathematical objects are supported.
"""
import resource
from collections.abc import Mapping, Sequence
from functools import reduce
from itertools import combinations
from math import prod
from numbers import Integral, Rational

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))

from sympy import Expr, Float, Poly, QQ, Rational as Rat, SparseMatrix, ZZ, symbols
from sympy.polys.polyerrors import CoercionFailed, PolynomialError

x = symbols("x")
V = (1, 2, 3, 4, 5)
E = tuple(combinations(V, 2))


def _integer(n):
    return isinstance(n, Integral) and not isinstance(n, bool)


def _pair(e):
    return (isinstance(e, tuple) and len(e) == 2 and all(_integer(i) for i in e)
            and e in E)


def weights(alpha):
    """Normalize nonnegative integer weights with positive total."""
    if isinstance(alpha, Mapping):
        if set(alpha) != set(V) or not all(_integer(i) for i in alpha):
            raise ValueError("use weight keys 1 through 5")
        values = tuple(alpha[i] for i in V)
    elif isinstance(alpha, Sequence) and len(alpha) == 5 and not isinstance(alpha, (str, bytes)):
        values = tuple(alpha)
    else:
        raise ValueError("five integer weights required")
    if not all(_integer(a) and a >= 0 for a in values) or not any(values):
        raise ValueError("nonnegative integer weights with positive total required")
    return dict(zip(V, map(int, values)))


def degrees(alpha):
    """The ten prescribed input degrees, including zero degrees."""
    a = weights(alpha)
    total = sum(a.values())
    return {(i, j): total-a[i]-a[j] for i, j in E}


def best_pairs(alpha, count=None):
    """Largest degrees first, breaking ties lexicographically.

    With no count, return the shortest initial segment reaching 4A.
    An explicit count selects that many pairs regardless of the threshold.
    """
    a = weights(alpha)
    d = degrees(a)
    order = tuple(sorted(E, key=lambda e: (-d[e], e)))
    if count is None:
        count, covered = 0, 0
        while covered < 4*sum(a.values()):
            covered += d[order[count]]
            count += 1
    if not _integer(count) or not 0 <= count <= len(E):
        raise ValueError("pair count must be an integer from 0 to 10")
    return order[:int(count)]


def pol(f):
    """Build a rational polynomial without converting approximate coefficients."""
    if isinstance(f, Poly):
        if f.gens != (x,) or f.domain not in (ZZ, QQ):
            raise ValueError("use a univariate Poly in x over ZZ or QQ")
    elif isinstance(f, Rational) and not isinstance(f, bool):
        f = Rat(f)
    elif not isinstance(f, Expr) or f.has(Float):
        raise ValueError("exact rational polynomial required")
    try:
        return Poly(f, x, domain=QQ)
    except (PolynomialError, CoercionFailed, TypeError, ValueError) as exc:
        raise ValueError("expected a polynomial in x over QQ") from exc


def _square_minors(b, c):
    p = {(i, j): c[i, j]*b[i, j]**2 for i, j in E}
    p.update({(j, i): -p[i, j] for i, j in E})
    return p


def validate(alpha, b, c):
    """Check input hypotheses and return (weight dict, Poly dict, rational dict)."""
    a = weights(alpha)
    d = degrees(a)
    for data in (b, c):
        if not isinstance(data, Mapping) or len(data) != 10 or not all(map(_pair, data)):
            raise ValueError("supply all ten pairs (i,j) with 1 <= i < j <= 5")
    if any(not isinstance(v, Rational) or isinstance(v, bool) or not v for v in c.values()):
        raise ValueError("nonzero rational constants required")
    c = {e: Rat(c[e]) for e in E}
    b = {e: pol(b[e]) for e in E}
    if any(b[e].degree() != d[e] for e in E):
        raise ValueError("nonzero forms of the prescribed affine degrees required")
    if any(f.gcd(g).degree() != 0 for f, g in combinations(b.values(), 2)):
        raise ValueError("pairwise coprime input forms required")
    p = _square_minors(b, c)
    for i, j, k, l in combinations(V, 4):
        if not (p[i, j]*p[k, l]-p[i, k]*p[j, l]+p[i, l]*p[j, k]).is_zero:
            raise ValueError(f"Pluecker relation failed on {(i, j, k, l)}")
    return a, b, c


def check_selection(alpha, b, selected=None):
    """Check only Theorem 1's selection rule, assuming valid input forms."""
    a = weights(alpha)
    d = degrees(a)
    if selected is None:
        return best_pairs(a)
    try:
        chosen = tuple(selected)
    except TypeError as exc:
        raise ValueError("expected an iterable of pairs") from exc
    if not all(map(_pair, chosen)) or len(set(chosen)) != len(chosen):
        raise ValueError("use distinct pairs (i,j) with 1 <= i < j <= 5")
    deficit = 4*sum(a.values()) - sum(d[e] for e in chosen)
    if deficit > 0:
        if deficit > 2 or not all(a.values()):
            raise ValueError("selected degree sum or weights outside Theorem 1")
        for e in E:
            if e not in chosen:
                f = pol(b[e])
                if f.gcd(f.diff()).degree() != 0:
                    raise ValueError(f"omitted factor {e} must be squarefree")
    return chosen


def kappa(c, i):
    """Use the antisymmetric extension of the ten given constants."""
    return prod(c[i, j] if i < j else -c[j, i] for j in V if i != j)


def qforms(b, c):
    """Off-diagonal Q entries for normalized data, in both orientations."""
    q = {e: c[e]*b[e]*prod(b[f] for f in E if set(e).isdisjoint(f)) for e in E}
    q.update({(j, i): -q[i, j] for i, j in E})
    return q


def matrix(alpha, b, c, selected):
    """Coefficient matrix of (4) for normalized data and a checked selection.

    Columns use label order, then increasing powers of x. All five polynomial
    rows are retained, even if some coefficient rows are redundant or zero.
    """
    a = weights(alpha)
    total = sum(a.values())
    d = degrees(a)
    p = _square_minors(b, c)
    entries = {}
    offset = {}
    cols = 0
    for i in V:
        offset[i] = cols
        cols += 2*a[i]+1
    rows = 0
    for i in V:
        for j in V:
            if i == j:
                continue
            for (power,), coeff in p[i, j].terms():
                for n in range(2*a[j]+1):
                    entries[rows+power+n, offset[j]+n] = coeff
        rows += 2*(total-a[i])+1
    for e in selected:
        if d[e] == 0:
            continue
        k = next(k for k in V if k not in e)
        for j in e:
            r = p[k, j].rem(b[e])
            for n in range(2*a[j]+1):
                for (power,), coeff in r.terms():
                    entries[rows+power, offset[j]+n] = coeff
                r = (r*x).rem(b[e])
        rows += d[e]
    return SparseMatrix(rows, cols, entries)


def linear_test(alpha, b, c, selected=None):
    """Return (rank, s) for (4). The generator s is None on nonsolvability."""
    a, b, c = validate(alpha, b, c)
    chosen = check_selection(a, b, selected)
    mat = matrix(a, b, c, chosen)
    kernel = mat.nullspace()
    if not kernel:
        return mat.cols, None
    if len(kernel) != 1:
        raise ArithmeticError("unexpected kernel dimension under Theorem 1")
    values = iter(kernel[0])
    s = {i: pol(sum(next(values)*x**n for n in range(2*a[i]+1))) for i in V}
    return mat.cols-1, s


def wronskians(alpha, b, c):
    """Equation (8) in the chart Y=1 for normalized data."""
    a = weights(alpha)
    total = sum(a.values())
    w = {}
    for i in V:
        j, k, l, n = (v for v in V if v != i)
        u = b[j, k]*b[l, n]
        v = b[j, l]*b[k, n]
        z = b[j, n]*b[k, l]
        scale = (-1)**(i-1)*kappa(c, i)*c[j, k]*c[l, n]*c[j, l]*c[k, n]
        # Dehomogenization already divides the Jacobian by m_i.
        w[i] = scale*(u.diff()*v-u*v.diff()).exquo(z)
        if w[i].is_zero or w[i].degree() > total+a[i]-2:
            raise ArithmeticError("unexpected Wronskian degree or zero")
    return w


def common(alpha, w):
    """Return the monic affine gcd, its missing order at infinity and total degree."""
    a = weights(alpha)
    total = sum(a.values())
    forms = {i: pol(w[i]) for i in V}
    if any(f.is_zero or f.degree() > total+a[i]-2 for i, f in forms.items()):
        raise ValueError("nonzero forms of the declared Wronskian degrees required")
    g = reduce(lambda f, t: f.gcd(t), forms.values()).monic()
    infinity = min(total+a[i]-2-forms[i].degree() for i in V)
    return g, infinity, g.degree()+infinity


def wronskian_test(alpha, b, c):
    """Return (homogeneous gcd degree, a) for (3), or (degree, None).

    Rehomogenize each returned entry a[i] to its own prescribed degree.
    """
    weights_by_label, b, c = validate(alpha, b, c)
    target = sum(weights_by_label.values())-2
    w = wronskians(weights_by_label, b, c)
    g, _, degree = common(weights_by_label, w)
    if degree > target:
        raise ArithmeticError("Wronskian gcd exceeds the proven bound")
    if degree < target:
        return degree, None
    a = {i: w[i].exquo(g) for i in V}
    q = qforms(b, c)
    if any(q[i, j]*a[k] != q[i, k]*a[j]-q[j, k]*a[i] for i, j, k in combinations(V, 3)):
        raise ArithmeticError("failure of the recovered plane equations")
    return degree, a
