"""Compute Q directly in Taylor coordinates for (M,H,p,q)=(7,8,4,9).

Use the presentation (4) and the derivative kernel modulo the centered
image, without either Hilbert series identity (20) or (21). All ranks
are over the rationals, computed on integer matrices.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from collections import Counter
from functools import cache
from math import comb, factorial, gcd, prod

from flint import fmpz_mat

M, H, p = 7, 8, 4
EXPECTED = (1, 1, 1, 2, 2, 3, 3, 3, 3, 3, 2, 2, 1, 1)


@cache
def monomials(n, u, lo=1):
    """Sorted subscripts of monomials of weight n, using d_lo,...,d_u."""
    if n == 0:
        return ((),)
    return tuple((i,) + a for i in range(lo, min(u, n) + 1)
                 for a in monomials(n - i, u, i))


def primitive(row):
    g = gcd(*row.values())
    return {a: c // g for a, c in row.items() if c}


@cache
def tail(u, n):
    """Numerator of b_n, scaled first by n! M^n and then made primitive."""
    row = {}
    for a in monomials(n, u):
        r = len(a)
        scale = factorial(n) // prod(factorial(t) for t in Counter(a).values())
        row[a] = scale * M**(n-r) * prod(H - M*i for i in range(r))
    return primitive(row)


def relations(u, n):
    return [{tuple(sorted(a+b)): c for a, c in tail(u, j).items()}
            for j in range(H+1, min(n, H+u)+1) for b in monomials(n-j, u)]


def derivative(row):
    """Differentiate, then set d_p=0 in the target. Here d_0=1."""
    out = Counter()
    for a, c in row.items():
        for t, i in enumerate(a):
            b = a[:t] + ((i-1,) if i > 1 else ()) + a[t+1:]
            if p not in b:
                out[tuple(sorted(b))] += c * (M+1-i)
    return {b: c for b, c in out.items() if c}


@cache
def centered(a):
    """Products of centered coefficients, up to nonzero integer factors.

    Recover Z(X) by translating Z(T+X) by -T=-d_1/M. The i-th coefficient
    multiplied by M^i is sum_j binom(M-j,i-j) M^j (-d_1)^(i-j) d_j.
    """
    if not a:
        return {(): 1}
    i = a[0]
    out = Counter()
    for j in range(min(i, p)+1):
        c = comb(M-j, i-j) * M**j * (-1)**(i-j)
        b = (1,)*(i-j) + ((j,) if j else ())
        for d, v in centered(a[1:]).items():
            out[tuple(sorted(b+d))] += c*v
    return primitive(out)


def rank(basis, rows):
    index = {a: i for i, a in enumerate(basis)}
    mat = fmpz_mat(len(rows), len(basis))
    for t, row in enumerate(rows):
        for a, c in row.items():
            mat[t, index[a]] = c
    return mat.rank()


def check():
    # Test descent of the derivative on the generators. The projections
    # must also vanish in the target, by the product rule.
    for n in range(H+1, H+p+1):
        r = tail(p, n)
        for w, row in [(n, {a: c for a, c in r.items() if p not in a}),
                       (n-1, derivative(r))]:
            basis = monomials(w, p-1)
            rows = relations(p-1, w)
            assert rank(basis, rows+[row]) == rank(basis, rows)
    # The source B_p ends at weight pH, so these cover all possible Q_w.
    dims = []
    print("w source derivative centered cokernel")
    for w in range(p*H):
        src, tgt = monomials(w+1, p), monomials(w, p-1)
        s, t = relations(p, w+1), relations(p-1, w)
        images = [derivative({a: 1}) for a in src]
        const = [centered(a) for a in monomials(w+1, M, 2)]
        assert all(not derivative(r) for r in const)
        ds = rank(src, s)
        dr = rank(tgt, t+images) - rank(tgt, t)
        dc = rank(src, s+const) - ds
        dim = len(src) - ds - dr - dc
        print(w, len(src)-ds, dr, dc, dim)
        dims.append(dim)
    assert tuple(dims) == (0,)*7 + EXPECTED + (0,)*11, dims
    print("weights 7..20", ",".join(map(str, dims[7:21])))
    print("total dimension", sum(dims))


if __name__ == "__main__":
    check()
