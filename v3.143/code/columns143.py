"""A second exact check of all 339 samples for (21)-(24).

Start at the 26 tests. Substitute in full monomial multiples without column
penalties, then use right relations and a formal logarithm. No modular data
or jet routines are used in the evaluation.
"""
import limit
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from math import gcd
from pathlib import Path
import json
from flint import fmpq, fmpq_mat, fmpq_poly, fmpz_mat, fmpz_poly
from endpoint137 import tests, ring, t, r, z, v, X, Y

INF = 'inf'
T = fmpz_poly([0,1])


def powers(d):
    return [(i, k-i) for k in range(d+1) for i in range(k+1)]


COL = {ij: n for n, ij in enumerate(powers(9))}
N = len(COL)
assert N == 55 and sum(i for i, j in COL) == sum(j for i, j in COL) == 165


def center(a):
    return {'1/2': (1, 2), '1/3': (1, 3), INF: (0, 1)}.get(a, (a, 1))


@lru_cache(None)
def originals():
    return list(tests())


@lru_cache(1)
def full_rows(a, b, s):
    # Substitute 1/x at infinity and clear x**du. At a finite center
    # substitute (u0+x)/ku and clear ku**du. Treat y the same way.
    u0, ku = center(a)
    v0, kv = center(b)
    assert s == 0 or a == b == 0
    xx = z**3*X-2*z-z**2 if a == INF else X
    yy = v**3*Y-2*v-v**2 if b == INF else Y
    out = []
    su = sv = 0
    assert len(originals()) == 26
    for _, poly in originals():
        du, dv = map(int, poly.degrees()[2:4])
        terms = {}
        deg = 0
        for (p, q, i, j, k, l), d in poly.to_dict().items():
            assert p == q == 0
            deg = max(deg, k+l)
            iu = du-i if a == INF else i
            jv = dv-j if b == INF else j
            terms[0, 0, iu, jv, k, l] = d*ku**(du-i)*kv**(dv-j)
        f = ring.from_dict(terms).compose(t, r, z+u0, v+v0+s*z, xx, yy)
        for h, k in powers(9-deg):
            row = (f * xx**h * yy**k).to_dict()
            out.append([(i, j, COL[l, m], int(d))
                        for (_, _, i, j, l, m), d in row.items()])
            su += du
            sv += dv
    assert len(out) == 55 and (su, sv) == (857, 852)
    return out


def phi(x, y):
    co = [-8, 28, -44, 37, -13, -3, 7]
    h = sum(d*x**i*y**(6-i) for i, d in enumerate(co))
    return x**9*(x+y)**4*(2*x-y)**5*(x*x+y*y)**5*h**4


def divisor(a, b, s, A, B, c):
    x, y = T**A, s*T**A+c*T**B
    u0, ku = center(a)
    v0, kv = center(b)
    p, q = (T**0, x) if a == INF else (u0+x, ku*T**0)
    l, w = (T**0, y) if b == INF else (v0+y, kv*T**0)
    d = phi(p, q)*phi(l, w)*(p*w-l*q)*(p*p-q*q)
    d *= (p*p*(l-w)-q*q*l)*(l*l*(p-q)-w*w*p)
    # Use affine F at finite centers and homogeneous F at infinity.
    # The full change of columns contributes 3*165 per infinite axis.
    d *= ku**(857-58) * kv**(852-56)
    if a == INF:
        d *= x**(857+495-58-322)
    if b == INF:
        d *= y**(852+495-56-326)
    assert d
    return d


def weighted(job):
    a, b, s, A, B, m, depth, margin = job
    rows = full_rows(a, b, s)
    mins = [min(A*i+B*j for i, j, _, _ in row) for row in rows]
    cols = [[] for _ in range(N)]
    for u, row in enumerate(rows):
        for i, j, k, d in row:
            cols[k].append((A*i+B*j-mins[u], j, u, d))
    base = [min(h for h, _, _, _ in col) for col in cols]
    # Full multipliers can cost extra layers in a reciprocal chart.
    # This is a working precision only. Check the remaining precision at
    # each division and again on return before accepting any coefficient.
    precision = margin+depth+6
    if INF in (a,b) and max(A,B) >= 3:
        precision = max(precision, 13*max(A,B)+depth+2)
    work = [[(N*(h-base[k])+u, j, d) for h, j, u, d in col if h-base[k]<precision]
            for k, col in enumerate(cols)]
    return work, sum(mins)+sum(base), precision


def regularize(cols, precision):
    # A free column minus the pivot combination is divisible by t.
    # Track the sign of reordering and all content factors.
    removed = 0
    scale = fmpq(1)
    while True:
        assert precision > 0
        # Put small columns first to control intermediate integer growth.
        order = sorted(range(N), key=lambda j: max(abs(x).bit_length() for x in cols[j][:N]))
        scale *= (-1)**sum(j > k for i,j in enumerate(order) for k in order[i+1:])
        cols = [cols[j] for j in order]
        ct = fmpz_mat([col[:N] for col in cols])
        rr, den, rank = ct.transpose().rref()
        if rank == N:
            return removed, scale, cols, precision
        piv = [next(j for j in range(N) if rr[i, j]) for i in range(rank)]
        assert len(set(piv)) == rank and all(rr[i,j] == den for i,j in enumerate(piv))
        free = [j for j in range(N) if j not in piv]
        relations = []
        for j in free:
            row = [0]*N
            row[j] = int(den)
            for i, k in enumerate(piv):
                row[k] = -int(rr[i, j])
            common = gcd(*row)
            relations.append([x//common for x in row])
        change = fmpz_mat(relations)
        assert (change*ct).is_zero()
        assert precision > 1, "Insufficient column precision"
        tails = (change * fmpz_mat([col[N:] for col in cols])).tolist()
        cols = [col[:-N] for col in cols]
        for j, rel, new in zip(free, relations, tails, strict=True):
            common = gcd(*new)
            assert common
            scale *= fmpq(common, rel[j])
            cols[j] = [x//common for x in new]
        precision -= 1
        removed += len(free)


def determinant(cols, depth):
    # Truncated exponential of tr(log(I+U)) where W=W0(I+U).
    def coeff(j):
        return fmpz_mat([c[j*N:(j+1)*N] for c in cols])
    w0 = coeff(0)
    result = [fmpq(w0.det())]
    assert result[0]
    if depth == 1:
        return result
    inv = w0.inv()
    U = [None]+[inv*coeff(j) for j in range(1, depth)]
    power = U
    logs = [fmpq(0) for _ in range(depth)]
    for k in range(1, depth):
        for j in range(k, depth):
            tr = sum(power[j][i,i] for i in range(N))
            logs[j] += (-1)**(k-1)*tr/k
        power = [None]*(k+1) + [
            sum((power[i]*U[j-i] for i in range(k, j)), fmpq_mat(N, N))
            for j in range(k+1, depth)]
    for j in range(1, depth):
        val = sum(i*logs[i]*result[j-i] for i in range(1,j+1))/j
        assert val.q == 1
        result.append(val)
    return result


def check(job, count, polys):
    a, b, s, A, B, m, depth, _ = job
    work, initial, prec = weighted(job)
    maxj = max(j for col in work for _, j, _ in col)
    values = [fmpq_poly([fmpq(x) for x in row]) for row in polys]
    assert len(values) in (0, depth)
    for c in range(3, 3+count):
        factor = divisor(a, b, s, A, B, c)
        val = next(i for i,x in enumerate(factor.coeffs()) if x)
        cpow = [c**j for j in range(maxj+1)]
        cols = [[0]*(N*prec) for _ in range(N)]
        for dst, entries in zip(cols, work, strict=True):
            for ix, j, d in entries:
                dst[ix] += d*cpow[j]
        removed, scale, regular, left = regularize(cols, prec)
        assert initial+removed == m+val and left >= depth
        result = determinant(regular, depth)
        for k in range(len(values)):
            expected = sum(factor[val+k-j]*values[j](c) for j in range(k+1))
            assert scale*result[k] == expected, (job, c, k)
    return (a, b, s, A, B, m, count, len(polys))


def run(row):
    job, low, high, count, polys = row
    assert count == max(low, high)+1
    return check(job, count, polys)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--jobs', type=int, choices=range(1,5), default=3)
    args = parser.parse_args()
    path = Path(__file__).resolve().parents[1] / 'data' / 'layers143.json'
    table = json.loads(path.read_bytes())
    assert len(table) == len({tuple(row[0][:6]) for row in table}) == 33
    with ProcessPoolExecutor(args.jobs) as pool:
        for record in pool.map(run, table):
            print(*record, flush=True)
    assert sum(row[3] for row in table) == 339
    assert sum(bool(row[4]) for row in table) == 23
    assert sum(len(row[4]) for row in table) == 44
    print("All 339 orders checked by column elimination from the 26 tests.")
    print("All 44 rational layers in 23 expansions agree at every assigned sample.")


if __name__ == '__main__':
    main()
