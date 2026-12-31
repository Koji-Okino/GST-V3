"""Exact homogeneous linear systems over Q in the centered coefficient ring."""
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


def denominator(e, m, q):
    # W^(q/e) = Z^L/W^A = W^(b-A)/Z^B, with q=mL-eA=e(b-A)-mB.
    # For a monic denominator of degree s, a first negative term at
    # T^(-h), h>s, would survive at T^(s-h) on clearing it. Hence the
    # first s coefficients suffice, without using the differential test.
    d = gcd(e, m)
    a, b = e//d, m//d
    L = next(i for i in range(1, a) if (m*i-q) % e == 0)
    A, B = (m*L-q)//e, a-L
    assert 0 < A < b and 0 < B < a and q == e*(b-A)-m*B
    return min(e*A, m*B)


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


def check_minimum(e,m,q,k):
    s = denominator(e,m,q)
    z = [dimensions(e,m,q,n,s) for n in (k-1,k,k+1)]
    assert z[:2] == [(0,False),(1,True)] and z[2][0]>=2 and z[2][1], (e,m,q,k,z)
    d = gcd(e,m)
    end = sorted((i+1)*(j+1) for i in range(m) for j in range(e)
                 if i*e+j*m==e*m-e-m-q)
    assert len(end)==d and end[0]==k
    assert z[2][0]==2+int(d==2 and end[1]==k+1)
    return z[2][0]


def check_fourth(e,m,q):
    # The weight-3 polynomial has exactly three coefficients.
    # A single negative term checks just the fourth coefficient condition.
    dim,lead = dimensions(e,m,q,3,1)
    f = e*m-e-m
    assert lead == (gcd(e,m)==1 and f-q in (0,e,m,2*e,2*m)), (e,m,q,dim,lead)
    return lead


def main():
    data=Path(__file__).resolve().parents[1]/'data'
    cases={}
    for name,index in [('alternate185',3),('moments185',6)]:
        for line in (data/(name+'.log')).read_text().splitlines():
            if not line or not line[0].isdigit():
                continue
            row=list(map(int,line.split()))
            e,m,q=row[:3]
            k=row[index]
            if q+k+1+denominator(e,m,q)<=28:
                cases[e,m,q]=k
    counts=Counter()
    tests=Counter()
    print("e m q k dim(k-1) dim(k) dim(k+1)")
    for e in range(2,17):
        for m in range(e+1,31):
            d=gcd(e,m)
            for q in range(1,25):
                if (e,m,q) in cases:
                    k=cases[e,m,q]
                    higher=check_minimum(e,m,q,k)
                    counts[d,higher]+=1
                    print(e,m,q,k,0,1,higher,flush=True)
                if 5<=e<=12 and m<q and not any((q-i*m)%e==0 for i in range(q//m+1)):
                    value=check_fourth(e,m,q)
                    tests[('coprime' if d==1 else ('divisible' if q%d==0 else 'not-divisible')),value]+=1
            ideal.cache_clear()
            normal.cache_clear()
            coefficient.cache_clear()
    assert len(cases)==counts.total()
    print("Total minima",counts.total())
    for k,v in sorted(counts.items()):
        print("d / dimension one step higher / count",*k,v)
    print("Fourth tests",tests.total())
    for k,v in sorted(tests.items()):
        print("Fourth",*k,v)


if __name__=='__main__':
    main()
