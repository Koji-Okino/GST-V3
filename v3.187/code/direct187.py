"""Additional direct checks over Q, adapted from quotient186.py, GST v3.186."""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from math import gcd
from flint import fmpq


@cache
def monomials(e, w):
    if w == 0:
        return ((),)
    if w < 0 or e < 2:
        return ()
    return monomials(e-1, w) + tuple(v+(e,) for v in monomials(e, w-e))


def mul(a, b):
    return tuple(sorted(a+b))


@cache
def coefficient(e, q, w):
    """[z^w](1 + sum x_i z^i)^(q/e), by logarithmic differentiation."""
    if w == 0:
        return {(): fmpq(1)}
    out = {}
    for i in range(2, min(w, e)+1):
        factor = fmpq((e+q)*i-e*w, e*w)
        for a, c in coefficient(e, q, w-i).items():
            v = mul(a, (i,))
            out[v] = out.get(v, 0) + factor*c
    return {v: c for v, c in out.items() if c}


def insert(basis, row):
    """Sparse row elimination. Every pivot is normalized to one."""
    while row:
        key = min(row)
        factor = row[key]
        if key not in basis:
            basis[key] = {i: c/factor for i, c in row.items()}
            return key
        subtract(row, factor, basis[key])
    return None


def subtract(row, factor, other):
    for i, c in other.items():
        value = row.get(i, 0) - factor*c
        if value:
            row[i] = value
        else:
            row.pop(i, None)


@cache
def ideal(e, m, w):
    """Macaulay basis of D_m in weight w, over Q."""
    order = sorted(monomials(e, w), key=lambda v: (len(v), v))
    idx = {v: i for i, v in enumerate(order)}
    rows = {}
    for j in range(1, e):
        for b in monomials(e, w-m-j):
            insert(rows, {idx[mul(a,b)]: c for a, c in coefficient(e,m,m+j).items()})
    return idx, sorted(rows.items())


@cache
def normal(e, m, q, w, b):
    """Normal form of b times the weight w-wt(b) Laurent coefficient."""
    idx, rows = ideal(e,m,w)
    row = {idx[mul(a,b)]: c for a, c in coefficient(e,q,w-sum(b)).items()}
    for i, pivot in rows:
        if i in row:
            subtract(row, row[i], pivot)
    return row


def quotient_basis(e,m,w):
    columns, echelon = ideal(e,m,w)
    pivots = {key for key,row in echelon}
    return tuple(a for a,key in columns.items() if key not in pivots)


def dimensions(e,m,q,n,bound):
    v = [a for w in range(n+1) for a in quotient_basis(e,m,w)]
    system = {}
    for h in range(1,bound+1):
        rows = {}
        for j,b in enumerate(v):
            for key,c in normal(e,m,q,q+n+h,b).items():
                rows.setdefault(key,{})[j] = c
        for row in rows.values():
            insert(system,row)
    dim = len(v)-len(system)
    lead = bool(insert(system,{0:fmpq(1)}) is not None)
    return dim,lead


def check_fourth(e,m,q):
    # The weight-3 polynomial has exactly three coefficients.
    # A single negative term checks just the fourth coefficient condition.
    dim,lead = dimensions(e,m,q,3,1)
    f = e*m-e-m
    assert lead == (gcd(e,m)==1 and f-q in (0,e,m,2*e,2*m)), (e,m,q,dim,lead)
    return lead



if __name__ == '__main__':
    counts = Counter()
    for e in range(5, 15):
        for m in range(e+1, 27):
            for q in range(m+1, 27):
                if any((q-i*m) % e == 0 for i in range(q//m+1)):
                    continue
                d = gcd(e,m)
                counts['coprime' if d == 1 else ('divides' if q%d==0 else 'other'), check_fourth(e,m,q)] += 1
                ideal.cache_clear()
                normal.cache_clear()
    print('5 <= e <= 14, e < m < q <= 26')
    print('class yes no')
    for key in ('coprime','divides','other'):
        print(key,counts[key, True],counts[key,False])
    print('Total',sum(counts.values()),'direct tests PASS')
