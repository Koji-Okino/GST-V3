"""A second check on the two integer examples. Only Python's standard library."""
import limit
from pathlib import Path
from math import gcd
from itertools import combinations
from functools import reduce

def trim(a):
    a=list(a)
    while a and a[-1]==0:
        a.pop()
    return a

def primitive(a):
    a=trim(a)
    return [t//gcd(*a) for t in a]

def subtract(a,b):
    return trim(x-y for x,y in zip(a,b,strict=True))

def product(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return trim(out)

def remainder(a,b):
    # A positive multiple of the ordinary remainder, preserving Sturm signs.
    assert b
    a=primitive(a)
    while a and len(a)>=len(b):
        shift=len(a)-len(b)
        scale=a[-1]*(1 if b[-1]>0 else -1)
        a=[x*abs(b[-1]) for x in a]
        for j,x in enumerate(b):
            a[j+shift]-=scale*x
        a=primitive(a)
    return a

def common(a,b):
    a,b=map(primitive,(a,b))
    while b:
        a,b=b,remainder(a,b)
    return a

def sturm(a):
    b=primitive(i*a[i] for i in range(1,len(a)))
    chain=[a]
    while b:
        chain.append(b)
        a,b=b,[-x for x in remainder(a,b)]
    assert len(a)==1
    def variations(sign):
        vals=[p[-1]*sign**(len(p)-1) for p in chain]
        return sum(x*y<0 for x,y in zip(vals,vals[1:]))
    return variations(-1)-variations(1)

def check(forms,d,r,inf):
    assert len(forms)==5 and len({tuple(x) for x in forms})==5
    assert not trim(forms[-1]) and all(len(x)==10 for x in forms)
    assert any(x[-1] for x in forms) and len(reduce(common,forms))==1
    terms=[]
    for a,b,c in combinations(forms,3):
        terms.append(reduce(product,[subtract(a,b),subtract(b,c),subtract(c,a)]))
    assert len(terms)==10 and all(terms)
    g=reduce(common,terms)
    at_infinity=28-max(map(len,terms))
    affine=len(g)-1
    n=sturm(g)
    assert at_infinity==inf<=1 and affine+inf==d and n+inf==r
    print("Primitive tuple. Affine gcd degree",affine,"order at infinity",inf,
          "total",d,"squarefree, real roots",r)
    print("Primitive affine gcd, ascending coefficients:",[x*(1 if g[-1]>0 else -1) for x in g])

data=(Path(__file__).resolve().parents[1]/'data'/'integers153.txt').read_text('ascii')
rows=[list(map(int,line.split())) for line in data.splitlines()]
check(rows[:5],18,16,1)
check(rows[5:],16,0,0)
