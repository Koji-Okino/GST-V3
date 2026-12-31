"""Arb Borel sign certificate, conditional on the certified z_j brackets."""
from math import comb, factorial
from fractions import Fraction
from pathlib import Path
import csv
import sys
import re
from certify import arb, coefficient
if not __debug__:
    raise SystemExit("Enable assertions.")

M = 32
def endpoints(path):
    with path.open(encoding="utf-8",newline="") as fp:
        rows = list(csv.DictReader(fp))
    assert len(rows)>=29
    z = [None]
    for n,row in enumerate(rows[:29],1):
        assert int(row['N'])==n
        a = arb(row['z_left_floor13'])
        b = arb(row['z_right_floor13'])
        err = arb(0,'1e-13')
        if n==1:
            z.append(a+err)
        else:
            assert z[-1].overlaps(a+err)
        z.append(b+err)
    return z

A = [0]+[coefficient(k)/factorial(k) for k in range(1,31)]

def coeff(m,l):
    # [v^(l-1)] of (U_m(y)-2(-1)^(m-1)/m)/sqrt(v), v=1-y/m.
    C = comb(2*l-2,l-1)//l
    J = sum(comb(l,j)*comb(m+l-j,m-l) for j in range(l+1))
    return arb((-1)**(m-l+1)*C*J)/(m*m*4**(l-1))

P = [None]+[[coeff(m,l) for l in range(1,m+1)] for m in range(1,M+1)]

def U(m,y):
    base = arb(2*(-1)**(m-1))/m
    if y>=m:
        return base
    v = 1-y/m
    p = 0
    for c in reversed(P[m]):
        p = p*v+c
    return base + p*v.sqrt()

def B(u,v):
    # Each U_m is monotone. The omitted tail is bounded by 3v/M^2.
    return sum(U(m,u).union(U(m,v)) for m in range(1,M+1)) + arb(0,3*v/M**2)

def slope(u,v,parity):
    # Bound sum |U'_m| for the specified parity on (u,v).
    s = arb(3)/M**2
    for m in range(1,M+1):
        if m<=u or m%2!=parity:
            continue
        if m<=v:
            return None
        if m==2:
            s += (1+3*v/4)/(8*(1-v/2).sqrt())
        else:
            s += 2/(m*(m-v)).sqrt()**3
    return s

def prove(n,Z):
    a = Z[n]
    s = (n+1)*A[n+1]/(Z[n+1]-a)
    assert a>0 and s>0 and all(x>0 for x in A[1:])
    # E(1)>0 and E(y)/y^n>0 on [8,infinity).
    assert B(arb(1),arb(1))-sum(A[1:n+1])+s*(a/(n+1)-1)>0
    assert s*(8*a/(n+1)-1) > (2+sum(A[k]*8**k for k in range(1,n+1)))/8**n
    def check(u,v,depth=0):
        assert depth<=16,(n,u,v)
        y = u.union(v)
        b = B(u,v)
        e = b/y**n - sum(A[k]*y**(k-n) for k in range(1,n+1))+s*(a*y/(n+1)-1)
        if e>0: return '+'
        if e<0: return '-'
        # T=yE'-nE. Its sign is that of the derivative of E/y^n.
        q = -n*b+sum((n-k)*A[k]*y**k for k in range(1,n))+s*a*y**(n+1)/(n+1)
        odd,even = slope(u,v,1),slope(u,v,0)
        if odd is not None and q+v*odd<0: return 'D'
        if even is not None and q-v*even>0: return 'I'
        return check(u,(u+v)/2,depth+1)+check((u+v)/2,v,depth+1)
    word = ''.join(check(arb(j),arb(j+1)) for j in range(1,8))
    # A decreasing block, then a negative interval. From there the only
    # possible crossings are increasing. The final interval is positive.
    assert re.fullmatch(r'D+-[-I+]*[+]',word), (n,word)
    print(n,len(word),word,flush=True)

if __name__ == '__main__':
    default = Path(__file__).resolve().parents[1]/'results'/'finite.csv'
    Z = endpoints(Path(sys.argv[1]) if len(sys.argv)>1 else default)
    for j in range(1,30):
        prove(j,Z)
    r = Fraction(2)
    for n in range(1,31):
        r = (4*n*r+6)/(6*n-3)
    assert r < Fraction(12,100)
    print("PASS")
