"""Check the 18 locations by maximizing the original integrand at each node."""
import csv
import resource
from math import factorial
from pathlib import Path

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
cap = min(v for v in (soft, hard, 27_500_000_000) if v >= 0)
resource.setrlimit(resource.RLIMIT_AS, (cap, hard))
if not __debug__:
    raise SystemExit("Enable assertions")

from mpmath import mp

mp.dps = 46


def coefficients(K):
    """Extract c_k = (k-1)! [y^(k-1)] B'(y) using equation (3)."""
    # p[m][j] is [v^j] p_m(v). Differentiate the generating function in q.
    p = [[mp.mpf(0)] * K for _ in range(2 * K)]
    p[0][0] = mp.mpf(1)
    if K > 1:
        p[1][1] = mp.mpf(1)
    for m in range(2, 2 * K):
        for j in range(1, K):
            p[m][j] = ((2*m-1)*p[m-1][j-1] - (m-1)*p[m-2][j-1]) / m
    # h[j] is [v^j] (1-v)^(-3/2).
    h = [mp.mpf(1)]
    for j in range(1, K):
        h.append(h[-1] * (2*j+1) / (2*j))
    c = [0]
    for k in range(1, K+1):
        # Sum the constant 1 in (1-p_m) analytically. For j < k,
        # [v^j] p_m(v) vanishes when m > 2(k-1).
        total = h[k-1] * (1 - mp.power(2, -k-1)) * mp.zeta(k+2)
        for m in range(1, 2*k-1):
            coeff = mp.fsum(h[k-1-j] * p[m][j] for j in range(k))
            total += (-1)**m * coeff / m**(k+2)
        c.append(factorial(k-1) * total)
    return c


def grid(n):
    # Integrate on [0, 1/2] and double by reflection.
    nodes, weights = mp.gauss_quadrature(n, 'legendre')
    for r, weight in zip(nodes, weights):
        a = (1+r) / 4
        yield a, a*(1-a), weight/2


def maximize_at(x, a, b):
    # For 0 < a < 1/2 reflection allows 0 <= u <= 1/2. The objective
    # derivative is -8*x*g(u)/b with g = u-a+b*(1-2*u)*p and b = b(a).
    # g(0) < 0 < g(a). The derivative g' increases on [0,1/2] since
    # p, (1-2*u)^2 and p*(1-p) all decrease. The sole zero maximizes
    # the objective. Newton iteration starts on its right at u = a.
    u = a
    for _ in range(15):
        t = 1-2*u
        p = 1 / (1 + mp.exp(4*x*u*(1-u)))
        du = (u-a+b*t*p) / (1-b*(2*p+4*x*t*t*p*(1-p)))
        u -= du
        if abs(du) < mp.mpf('1e-39'):
            break
    else:
        raise ArithmeticError('stationarity iteration')
    assert 0 < u <= a
    bu = u*(1-u)
    q = mp.exp(-4*x*bu)
    penalty = 4*(u-a)**2 / b
    # Stationarity cancels the term proportional to du/dx.
    return 2*mp.log1p(q)-x*penalty, -8*bu*q/(1+q)-penalty


def solve(points, c, n, t):
    x = n + t - mp.mpf(1)/8
    for _ in range(15):
        assert x > 0
        f, df = 0, 0
        for a, b, weight in points:
            value, derivative = maximize_at(x, a, b)
            f += weight * value
            df += weight * derivative
        for k in range(1, n+2):
            term = (1 if k <= n else t) * c[k] / x**k
            f -= term
            df += k * term / x
        assert df > 0
        dx = f/df
        x -= dx
        if abs(dx) < mp.mpf('1e-33'):
            return x
    raise ArithmeticError('x iteration')


def check(path):
    with path.open(encoding='utf-8', newline='') as fp:
        rows = list(csv.DictReader(fp))
    assert len(rows) == 9
    expected = []
    for i, row in enumerate(rows):
        assert int(row['N']) == i
        assert row['z_N'] == ('NA' if not i else rows[i-1]['z_next'])
        expected.extend([row['w_N'], row['z_next']])
    c = coefficients(9)
    runs = []
    for nn in (144, 192):
        points = list(grid(nn))
        roots = []
        for i, s in enumerate(expected):
            n = i//2
            t = mp.mpf(1+i%2)/2
            x = solve(points, c, n, t)
            assert mp.nstr(x, 16) == s
            roots.append(x)
            label = f'w{n}' if i%2 == 0 else f'z{n+1}'
            print(nn, label, mp.nstr(x, 30), mp.nstr(abs(x-mp.mpf(s)), 6), flush=True)
        runs.append(roots)
    d_csv = max(abs(a-mp.mpf(b)) for a, b in zip(runs[-1], expected))
    d_quad = max(abs(a-b) for a, b in zip(*runs))
    print('Max CSV difference', mp.nstr(d_csv, 12))
    print('Max quadrature difference', mp.nstr(d_quad, 12))
    assert d_quad < mp.mpf('1e-30')
    print('PASS')


if __name__ == '__main__':
    check(Path(__file__).resolve().parents[1] / 'results' / 'roots.csv')
