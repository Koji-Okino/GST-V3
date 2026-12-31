"""Mixed ideal kernels over Q. Adapted from gcombined187.py of v3.187."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, factorial, gcd, prod
from flint import fmpq as Q


def add(row, scale, other):
    for col, a in other.items():
        val = row.get(col, 0)+scale*a
        if val:
            row[col] = val
        else:
            row.pop(col, None)


def elimination(pairs):
    """Echelonize a sequence of (preimage, image), returning all dependencies."""
    pivots, kernel = {}, []
    for tag, image in pairs:
        while image:
            i = min(image)
            c = image[i]
            if i not in pivots:
                pivots[i] = ({j:v/c for j,v in tag.items()},
                             {j:v/c for j,v in image.items()})
                break
            other, row = pivots[i]
            add(image,-c,row)
            add(tag,-c,other)
        else:
            kernel.append(tag)
    return pivots, kernel


def rank(rows):
    return len(elimination(({},row.copy()) for row in rows)[0])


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


def test(H,M):
    e,m=sorted([H,M])
    f=e*m-e-m
    r=2*H+M
    q=f-r
    assert q>0 and gcd(H,M)==1
    @cache
    def relations(w):
        rows = [({}, {times(b,a):c for a,c in coefficient(e,m,m+j).items()})
                for j in range(1,e) for b in monos(e,w-m-j)]
        return elimination(rows)[0]

    @cache
    def normal(a):
        pivots = relations(sum(a))
        if a not in pivots:
            return {a:Q(1)}
        row = {}
        for b,c in pivots[a][1].items():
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

    def lift(v,j):
        # j=1 means T, j>=2 means the corresponding centered variable.
        image = {}
        for (i,a),c in v.items():
            for b,t in normal(a if j==1 else times(a,(j,))).items():
                add(image,c*t,{(i,b):1})
        return image

    def negative(a,w):
        # Weight f+1 is the top of A. Check every potentially nonzero term.
        row = {}
        for h in range(1,r-w+2):
            poly = coefficient(e,q,q+w+h-sum(a))
            row.update({(h,b):c for b,c in multiply(a,poly).items()})
        return row

    observed=Counter()
    kernels={}
    length=0
    for w in range(r+e+1):
        piv,ker=elimination(({(0,a):Q(1)},negative(a,w)) for a in basis(w))
        lower=[lift(v,j) for j in range(1,e+1) for v in kernels.get(w-j,())]
        delta=len(ker)-rank(lower)
        assert delta>=0
        if delta:
            observed[w]=delta
        kernels[w]=ker
        length+=len(piv)
    L=min(M+3,H+4+int(H<=5))
    D=8 if M==4 else min(10,H+4)
    assert observed==Counter([*range(6,L+1),*range(8,D+1)])
    print(H,M,q,r+e+1,length,*sorted(observed.elements()),flush=True)
    return sum(observed.values()),r+e+1


print("H M q weights length minimal generator weights")
pairs=[(3,10),(4,7),(5,6),(5,7),(6,5),(7,5),(9,4),(6,7),(7,6)]
tot=[test(H,M) for H,M in pairs]
print(len(tot),"pairs",sum(n for n,w in tot),"generators",sum(w for n,w in tot),"weights")
