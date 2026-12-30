"""Supplementary series checks by Laurent multiplication in the original quotient.
Adapted from kernels188.py of GST v3.188. No node presentation is used
for the observed dimensions. Count the rank in each weight separately.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from math import comb, factorial, gcd, prod
from flint import fmpq as Q


def add(row, scale, other):
    for col, a in other.items():
        val = row.get(col, 0)+scale*a
        if val:
            row[col] = val
        else:
            row.pop(col, None)



def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            j = min(row)
            c = row[j]
            if j not in pivots:
                pivots[j] = {k: t/c for k, t in row.items()}
                break
            add(row, -c, pivots[j])
    return pivots


@cache
def gaussian(h, i):
    # Recursion for the product in the statement, including both edges.
    if not h or not i:
        return (1,)
    data = [0]*(h*i+1)
    for n, x in enumerate(gaussian(h, i-1)):
        data[n] += x
    for n, x in enumerate(gaussian(h-1, i)):
        data[n+i] += x
    return tuple(data)


def prediction(H, M, i):
    data = [0]*(H*i+M+1)
    for n, x in enumerate(gaussian(H, i)):
        data[n] += x
        data[n+M] += x
    for n, x in enumerate(gaussian(H-1, i)):
        for j in range(i+1, M):
            data[n+j] += x
    assert sum(data) == 2*comb(H+i, i)+(M-i-1)*comb(H+i-1, i)
    return data


def times(a,b):
    return tuple(sorted(a+b))


@cache
def monos(e,w):
    if w == 0:
        return ((),)
    if w < 2 or e < 2:
        return ()
    return monos(e-1,w)+tuple(a+(e,) for a in monos(e,w-e))


@cache
def coefficient(e,u,w):
    """Weight w of W^(u/e) in the expansion at infinity, by multinomials."""
    row = {}
    for a in monos(e,w):
        c = Q(prod(u-j*e for j in range(len(a))),
              e**len(a)*prod(factorial(t) for t in Counter(a).values()))
        if c:
            row[a] = c
    return row


def test(H,M,i):
    e,m=sorted([H,M])
    f=e*m-e-m
    r=i*H+M
    q=f-r
    assert q>0 and gcd(H,M)==1
    @cache
    def relations(w):
        rows = [{times(b,a):c for a,c in coefficient(e,m,m+j).items()}
                for j in range(1,e) for b in monos(e,w-m-j)]
        return rank(rows)

    @cache
    def normal(a):
        pivots = relations(sum(a))
        if a not in pivots:
            return {a:Q(1)}
        row = {}
        for b,c in pivots[a].items():
            if b != a:
                add(row,-c,normal(b))
        return row

    @cache
    def basis(w):
        return [a for n in range(w+1) for a in monos(e,n) if a not in relations(n)]

    def multiply(a,poly):
        row = {}
        for b,c in poly.items():
            add(row,c,normal(times(a,b)))
        return row

    def negative(a,w):
        # Weight f+1 is the top of A. Check every potentially nonzero term.
        row = {}
        for h in range(1,r-w+2):
            poly = coefficient(e,q,q+w+h-sum(a))
            row.update({(h,b):c for b,c in multiply(a,poly).items()})
        return row


    observed = [len(rank(negative(a, w) for a in basis(w))) for w in range(r+2)]
    assert observed == prediction(H, M, i)+[0]
    print(H, M, i, q, len(observed), sum(observed), flush=True)
    return len(observed)


cases = [(5, 7, 1), (3, 10, 2), (6, 7, 2), (7, 6, 2),
         (3, 13, 3), (4, 9, 3), (5, 7, 3), (4, 11, 3), (3, 14, 3),
         (3, 16, 4), (3, 17, 4), (4, 11, 4), (3, 19, 5), (3, 20, 5),
         (3, 22, 6)]
if __name__ == '__main__':
    print('H M i q weights dimension')
    count = sum(test(*case) for case in cases)
    print(len(cases), 'mixed quotients', count, 'weight ranks verified.')
