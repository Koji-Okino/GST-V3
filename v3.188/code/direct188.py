"""Additional direct checks over Q, adapted from direct187.py, GST v3.187."""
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



def kmin(e,m,q):
    d=gcd(e,m)
    if q%d:
        return None
    a,b,Q=e//d,m//d,q//d
    B=(-Q*pow(b,-1,a))%a
    A=(a*b-Q-B*b)//a
    assert 1<=A<b and 1<=B<a and Q==a*b-A*a-B*b
    return A*B+(d-1)*min(a*A,b*B)


def run():
    rows=["e\tm\tq\th\td\tk\tdependent"]
    counts=Counter()
    noncop=[]
    for e in range(6,13):
        for m in range(e+1,24):
            for q in range(m+1,25):
                if any((q-i*m)%e==0 for i in range(q//m+1)):
                    continue
                d=gcd(e,m)
                k=kmin(e,m,q)
                for h in range(5,min(e,11,max(6,27-q))):
                    dim,lead=dimensions(e,m,q,h-1,1)
                    assert lead==(k is not None and k<h), (e,m,q,h,k,dim)
                    tag='coprime' if d==1 else ('divides' if q%d==0 else 'other')
                    counts[h,tag,int(lead)]+=1
                    rows.append('\t'.join(map(str,[e,m,q,h,d,k if k else 'inf',int(lead)])))
                    if h==5 and lead and d>1:
                        noncop.append((e,m,q))
                ideal.cache_clear()
                normal.cache_clear()
    print('h    coprime +/-   divides +/-   other +/-')
    for h in range(5,11):
        print(h,*(counts[h,c,v] for c in ('coprime','divides','other') for v in (1,0)))
    assert noncop==[(6,8,10),(6,10,14),(6,14,22)]
    assert sum(n for (h,c,v),n in counts.items() if h==5)==568
    print('Noncoprime positives at h=5',noncop)
    print('Total',len(rows)-1,'exact tests')
    return ('\n'.join(rows)+'\n').encode()


if __name__=='__main__':
    table=Path(__file__).resolve().parents[1]/'results'/'coeff188.tsv'
    assert run()==table.read_bytes()
