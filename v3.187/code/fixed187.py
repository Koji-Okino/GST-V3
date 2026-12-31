"""Unbounded m: exact univariate certificates from the moment recursion."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from concurrent.futures import ProcessPoolExecutor
from math import gcd, comb
from functools import cache
from flint import fmpz_mat, fmpz_poly as Poly, nmod_mat

@cache
def parts(w, hi, lo=2):
    if w == 0:
        return ((),)
    return tuple(((i,) + p for i in range(lo, min(w, hi) + 1) for p in parts(w - i, i, lo)))

def join(*w):
    return tuple(sorted(sum(w, ())))

@cache
def center(p):
    if not p:
        return {(): 1}
    g = {}
    i = p[0]
    for h, t in center(p[1:]).items():
        for l in range(i + 1):
            key = join(h, (1,) * (i - l), (l,) if l else ())
            g[key] = g.get(key, 0) + t * comb(i, l) * (-1) ** (i - l)
    return {k: v for k, v in g.items() if v}

def matrix(e, m, i, j, z=11):
    """Rows of F(M_nu y_lambda), smallest part first, over Z[m]."""
    r = i * e + j * m

    @cache
    def F(key):
        if not key:
            return 1
        j, rest = (key[0] - 1, key[1:])
        if j == 0:
            return (r - sum(rest)) * F(rest)
        return (e * m + r - j * (e + m)) * F(join(rest, (j,))) + e * m * sum((F(join(rest, (u, j - u))) for u in range(1, j))) - sum((x * F(join(rest[:h] + rest[h + 1:], (x + j,))) for h, x in enumerate(rest)))
    b = [center(p) for p in parts(15, min(7, e))]
    for w in range(z + 1):
        for p in parts(w, w):
            yield [sum((v * F(join(key, p)) for key, v in f.items())) for f in b]
    F.cache_clear()

def cases():
    return [(e, i, j) for e in range(5, 15) for j in range(e - 2) for i in range(14) if 5 <= (i + 1) * (j + 1) <= 14 and (i or e < 8)]

def valid(e, i, j, m):
    return m > e and gcd(m, e) == 1 and (e * m - (i + 1) * e - (j + 1) * m > m)

@cache
def symbols():
    return run_path(str(Path(__file__).resolve().with_name('wronskian187.py')))

@cache
def coeffs(e):
    ctx = symbols()
    R, y, det = (ctx['R'], ctx['y'], ctx['determinant']())
    d = [R.one]
    for n in range(1, e + 1):
        d.append(-e * sum((y[i] * d[n - i] for i in range(1, n + 1))) / n)
    z = y[:e + 1]
    for n in range(e + 1, 8):
        z.append(-sum((d[i] * z[n - i] for i in range(1, e + 1))))
    if e < 7:
        det = det.compose({y[i]: z[i] for i in range(e + 1, 8)})
    dic = {}
    for key, c in det.items():
        t, i, j, l, *u = key
        assert t == 0
        p = tuple((k for k, v in enumerate(u, 2) for x in range(v)))
        dic.setdefault(p, {}).setdefault((i, j), [0] * 15)[l] = int(c * 5040 ** 3)
        assert int(c * 5040 ** 3) == c * 5040 ** 3
    return {k: {z: Poly(r) for z, r in h.items()} for k, h in dic.items()}

def raw(e, m, i, j):
    Q = e * m - (1 + i) * e - (1 + j) * m
    return [{z: v(Q) for z, v in coeffs(min(e, 7)).get(p[::-1], {}).items()} for p in parts(15, min(e, 7))]

def mac(eq, order):
    """Coefficients of all products of equations with monomials of bounded degree."""
    B = sorted(set().union(*eq))
    assert (0, 0) in B
    mult = [(u, h - u) for h in range(order + 1) for u in range(h + 1)]
    out = sorted({(c + u, d + v) for c, d in B for u, v in mult})
    return [[p.get((a - u, b - v), 0) for a, b in out] for u, v in mult for p in eq]

def interpolation(B):
    """Newton interpolation of the determinant at consecutive integers."""
    D = min((sum((max((x.degree() for x in row)) for row in mat)) for mat in [B, zip(*B)]))
    vals = [fmpz_mat([[x(i) for x in row] for row in B]).det() for i in range(-D // 2, -D // 2 + D + 1)]
    pol = Poly([])
    step = Poly([1])
    fac = 1
    for j in range(D + 1):
        u, v = divmod(vals[0], fac)
        assert not v
        pol += step * u
        vals = [b - a for a, b in zip(vals, vals[1:])]
        step *= Poly([-(-D // 2 + j), 1])
        fac *= j + 1
    assert pol(211) == fmpz_mat([[x(211) for x in row] for row in B]).det()
    return pol

def clean(mat):
    """Remove polynomial contents, retaining the factors for the root test."""
    fac = []
    rows = []
    for r in mat:
        g = Poly([])
        for x in r:
            g = g.gcd(x)
            if g.is_one():
                break
        assert g
        fac.append(g)
        rows.append([x // g for x in r])
    return (rows, fac)

def zeros(d):
    """Translation with weak one-sign coefficients excludes larger integers."""
    assert d
    if d.degree() <= 1:
        return [int(a) for a, n in d.roots()]
    z = Poly([0, 1])
    h = 16
    while h <= 2048:
        t = d(z + h)
        if all((c >= 0 for c in t)) or all((c <= 0 for c in t)):
            return [a for a in range(15, h + 1) if not d(a)]
        h *= 2
    return [int(a) for a, n in d.roots()]

def roots(A):
    B, f = clean(A)
    B, g = clean(zip(*B))
    d = interpolation(B)
    assert d
    return (d.degree(), max((x.degree() for x in f + g)), sorted({a for t in set_by_list(f + g + [d]) for a in zeros(t) if a >= 15}))

def set_by_list(L):
    return {tuple(g): g for g in L}.values()

def pivot(M):
    """Only select rows modulo a prime. All ensuing determinants are exact."""
    p = 1000000007
    M = nmod_mat([[int(x(211)) % p if isinstance(x, Poly) else int(x) % p for x in r] for r in M], p)
    RR, k = M.transpose().rref()
    return [next((j for j in range(RR.ncols()) if RR[i, j])) for i in range(k)]

def do(c):
    e, i, j = c
    m = Poly([0, 1])
    X = list(matrix(e, m, i, j, 11))
    J = pivot(X)
    if len(J) == len(X[0]):
        val = roots([X[h] for h in J])
        return (c, 'rank', val)
    if j == 0 and e * i <= 44:
        d = run_path(str(Path(__file__).resolve().with_name('low187.py')))['evaluate'](e, i)
        return (c, 'pure', (d.degree(), 0, sorted((int(x) for x, v in d.roots() if x >= 15))))
    C = raw(e, m, i, j)
    B = set().union(*C)
    eq = [{z: sum((x.get(z, 0) * k for x, k in zip(C, row))) for z in B} for row in X]
    for order in range(1, 5):
        A = mac(eq, order)
        J = pivot(A)
        if len(J) == len(A[0]):
            val = roots([A[h] for h in J])
            return (c, 'mac', order, val)
    raise RuntimeError(c)
if __name__ == '__main__':
    from collections import Counter
    tally = Counter()
    jobs = cases()
    assert len(jobs) == len(set(jobs)) == 220
    print('e i j method order degree maximum_factor_degree integer_roots_from_15')
    with ProcessPoolExecutor(4) as pool:
        for row in pool.map(do, jobs):
            (e, i, j), method = row[:2]
            h = row[2] if method == 'mac' else 0
            degree, g, roots_found = row[-1]
            assert all((not valid(e, i, j, m) for m in roots_found)), (e, i, j, roots_found)
            print(e, i, j, method, h, degree, g, *roots_found, flush=True)
            tally[method, h] += 1
    print(sorted(tally.items()))
    print('No admissible root of any selected minor or removed factor.')
