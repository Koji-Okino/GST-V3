"""Homogeneous syzygy tests and finite gap checks over the rationals."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import cache
from fractions import Fraction
from math import gcd, prod, factorial
from collections import Counter
import sympy as s


@cache
def parts(e, n):
    # Exponents of the variables of weights 2,...,e in a monomial of weight n.
    if n < 0:
        return ()
    if n == 0:
        return ((0,) * (e-1),)
    if e == 2:
        return ((n//2,),) if n%2 == 0 else ()
    return tuple(p + (i,) for i in range(n//e+1)
                 for p in parts(e-1, n-i*e))


@cache
def coeff(e, q, p):
    # Coefficient of the monomial p in W^(q/e).
    if min(p) < 0:
        return 0
    return prod(Fraction(q,e)-j for j in range(sum(p))) / prod(factorial(a) for a in p)


def check(e, m):
    d = gcd(e,m)
    counts = Counter()
    failures = []
    for n in range(2,m+e+2):
        sources = [p for k in range(1,e) for p in parts(e,n-m-k)]
        target = parts(e,n)
        A = s.zeros(len(target),len(sources))
        for i,v in enumerate(target):
            for j,w in enumerate(sources):
                A[i,j] = coeff(e,m,tuple(x-y for x,y in zip(v,w)))
        rank = A.to_DM().rank()
        if rank < len(sources):
            failures.append((n,len(sources)-rank))
        q = n-1
        column = s.Matrix([coeff(e,q,p) for p in target])
        gap = all((q-j*m)%e for j in range(q//m+1))
        assert A.row_join(column).to_DM().rank() - rank == int(gap)
        counts['indivisible' if q%d else 'divisible' if gap else 'member'] += 1
    return counts, failures


counts = Counter()
exceptional = {}
pairs = [(e,m) for e in range(4,11) for m in range(e+1,2*e)
         if gcd(e,m)>1]
for e,m in pairs:
    c,f = check(e,m)
    counts.update(c)
    if f:
        exceptional[e,m]=f
assert exceptional == {(4,6): [(11,1)]}
print(f"Noncoprime pairs: {len(pairs)}. No low syzygy: {len(pairs)-1}.")
print("Only failure: e=4, m=6, weight 11, nullity 1.")
print("Gap tests by divisibility by gcd:",counts["indivisible"],counts["divisible"])
print("Semigroup members:",counts["member"])

# Unique exceptional relation and its specialization.
for p in parts(4,11):
    row = [coeff(4,6,tuple(x-y for x,y in zip(p,w)))
           for w in ((2,0,0),(0,0,1),(0,1,0),(1,0,0))]
    assert sum(x*y for x,y in zip(row,(11,4,-8,24))) == 0
# The two coefficients below are taken relative to A=binom(s/2,r).
# Modulo v^2 the normalized square root is B+v/(2B), B=T^2+u.
B,v = s.symbols("B v")
root = B+v/(2*B)
for power,polynomial in ((2,B**2+v),(3,B**3+s.Rational(3,2)*B*v)):
    assert s.rem(root**power-polynomial,v**2,v)==0
r = s.symbols("r", positive=True)
D = r*(r-1)/(2*r-3)
a = 2-1/(r+1)
b = s.Rational(1,6) + (2-1/(r-1))*D
c = (r+2)*(r+1)/(2*r+1)
assert s.cancel(a*c-b)==s.Rational(11,6)
print("Exceptional relation and normalized determinant 11/6 verified.")

def threshold(e):
    a = e//2+1
    r = {4:6,6:5}.get(e,4)
    return (r-1)*a+e-1


def full(e,m,k):
    # A submatrix of full column rank suffices.
    source = [p for i in range(1,e) for p in parts(e,k-i)]
    target = sorted(parts(e,m+k),key=sum)
    rows = []
    step = len(source)
    while len(rows) < len(target):
        for v in target[len(rows):len(rows)+step]:
            rows.append([coeff(e,m,tuple(x-y for x,y in zip(v,w))) for w in source])
        if s.Matrix(rows).to_DM().rank() == len(source):
            return True
        step *= 2
    return False


below = [(e,m) for e in range(4,12) for m in range(e+1,threshold(e))
         if m%e and gcd(e,m)>1]
assert set(pairs)<=set(below)
for e,m in sorted(set(below)-set(pairs)):
    # Any syzygy of lower weight can be multiplied up to m+e+1.
    assert full(e,m,e) and full(e,m,e+1)
print("Pairs below threshold:",len(below),sorted(Counter(e for e,m in below).items()))
