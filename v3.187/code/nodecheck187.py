"""Alternative exact check of the node minors and resultant in (15)-(16).

Requires python-flint. No input data and no imports from generic187.py.
The two computations share the same mathematical minors and FLINT.
"""
from itertools import product
from math import factorial, gcd, prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
if Path(__file__).with_name("limit.py").is_file():
    run_path(str(Path(__file__).resolve().with_name("limit.py")))

from flint import fmpz_mat, fmpz_mpoly_ctx, fmpz_poly


def partitions(n, low=2):
    if n == 0:
        yield ()
    for a in range(low, min(7, n) + 1):
        for p in partitions(n - a, a):
            yield (a,) + p


def power(h, d):
    """Active roots' power sum from -h [z^h] log(1 + d_1 z + ...)."""
    ans = 0
    for a in product(*(range(h // i + 1) for i in range(1, len(d) + 1))):
        if sum(i * j for i, j in enumerate(a, 1)) != h:
            continue
        k = sum(a)
        c, r = divmod((-1)**k * h * factorial(k - 1), prod(map(factorial, a)))
        assert r == 0
        ans += c * prod(x**b for x, b in zip(d, a))
    return ans


def coefficients(mixed):
    if mixed:
        t, r, w, u, v = fmpz_mpoly_ctx.get(("t", "r", "w", "u", "v")).gens()
        d = (t*u + r*v, w)
        y = {h: power(h, d) + t*u**h + r*v**h for h in range(2, 8)}
        at = (2, 19)
    else:
        t, p, h, s, z = fmpz_mpoly_ctx.get(("t", "p", "h", "s", "z")).gens()
        d = (t*z, p, h, s)
        y = {j: power(j, d) + t*z**j for j in range(2, 8)}
        at = (19,)
    ctx = fmpz_mpoly_ctx.get(("t", "r") if mixed else ("t",))
    zero = ctx.constant(0)
    cols = list(partitions(15))
    assert len(cols) == 26
    rows = {}
    for j, L in enumerate(cols):
        for mon, c in prod(y[h] for h in L).terms():
            row = rows.setdefault(mon[len(at):], [zero] * 26)
            row[j] = row[j] + ctx.from_dict({mon[:len(at)]: c})
    # Pivot columns of the transpose implement the specified row selection.
    ordered = [rows[m] for m in sorted(rows, reverse=True)]
    points = [[f(*at) for f in row] for row in ordered]
    reduced, _, rank = fmpz_mat(points).transpose().rref()
    assert rank == 26
    pivots = [next(j for j, c in enumerate(row) if c) for row in reduced.tolist()]
    mat = [ordered[j] for j in pivots]
    bounds = [sum(max(f.degrees()[i] for f in row) for row in mat)
              for i in range(len(at))]
    assert bounds == ([106, 70] if mixed else [114])
    return mat, ctx


def determinant(A):
    """Bareiss elimination directly over the parameter ring. / is exact."""
    sign = 1
    last = A[0][0].context().constant(1)
    while len(A) > 1:
        k = min((j for j, f in enumerate(A[0]) if f), key=lambda j: len(A[0][j]))
        if k:
            for row in A:
                row[0], row[k] = row[k], row[0]
            sign = -sign
        pivot = A[0][0]
        A = [[(a*pivot - row[0]*b)/last for a, b in zip(row[1:], A[0][1:])]
             for row in A[1:]]
        last = pivot
    return sign*A[0][0]


def pure():
    A, ctx = coefficients(False)
    t, = ctx.gens()
    D = determinant(A)
    assert D.degrees() == (84,)
    linear = prod((t-j)**a for j, a in zip(range(-4, 4), (1, 1, 4, 6, 38, 17, 9, 1)))
    for a, b in [(2, 1), (3, 5), (3, 1), (4, 3), (4, 1)]:
        assert b % a
        linear *= a*t-b
    assert 41**2 < 4*5*88
    factors = linear * (5*t**2 - 41*t + 88)
    assert D and D * factors(19) == factors * D(19) and factors(19)
    print("Pure minor: degree 84, integer roots -4 through 3")


def sylvester(A, B, n, point):
    """Keep formal t-degrees even at a drop in leading coefficient."""
    def rows(F):
        p = F.subs({"r": point})
        coeff = [p[(i, 0)] for i in range(n, -1, -1)]
        return [[0]*i + coeff + [0]*(n-i-1) for i in range(n)]
    return fmpz_mat(rows(A) + rows(B)).det()


def interpolate(values, offset):
    """Exact interpolation in the falling-factorial basis."""
    x = fmpz_poly([0, 1])
    poly = fmpz_poly([])
    basis = fmpz_poly([1])
    k = 0
    while values:
        c, rem = divmod(values[0], factorial(k))
        assert rem == 0
        poly += c*basis
        basis *= x-offset-k
        k += 1
        values = [v-u for u, v in zip(values, values[1:])]
    return poly


def mixed():
    A, ctx = coefficients(True)
    t, r = ctx.gens()
    D = determinant(A)
    assert D.degrees() == (86, 70)
    divisor = ((t+1)*(t+2)*(t+r-2)**2*(t+r)**3*(t+r-1)**4
               * (r-1)**9*(t-1)**10*(t-r)**10*r**26*t**33)
    P = D / divisor
    assert divisor*P == D and P.degrees() == (22, 16) and P.total_degree() == 27
    P = P / P.content()
    print("Mixed minor: bidegree 86 70, residual bidegree 22 16, total 27")
    # The symbol r now stands for M. There are 16 rows from each polynomial.
    A, B = P.compose(t, r-2-t), P.compose(r-2-t, t)
    assert A.degrees() == (16, 16) and B.degrees() == (16, 22)
    n = 16
    degree_bound = n*(16+22)
    points = range(-degree_bound//2, degree_bound//2+1)
    values = [sylvester(A, B, n, j) for j in points]
    R = interpolate(values, points.start)
    assert R.degree() == 498 and all(R(j) == v for j, v in zip(points, values))
    R = R // gcd(*R.coeffs())
    x = fmpz_poly([0, 1])
    mult = (4, 16, 17, 2, 7, 28, 13, 40, 2)
    roots = prod((x-j)**a for j, a in zip(range(-2, 7), mult))
    Q = R // roots
    assert R == Q*roots and Q.degree() == 369 and all(Q(i) % 97 for i in range(97))
    print("Sylvester: 609 values, degree 498, integer roots -2 through 6")
    print("Multiplicities:", *mult)
    print("Remaining factor: degree 369, no root modulo 97")


if __name__ == "__main__":
    pure()
    mixed()
