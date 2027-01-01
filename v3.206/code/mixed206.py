"""Finite checks for a conjecture at mixed index sum four."""
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from quotient206 import upper
from profile206 import gaussian,Poly,x,anti

def multiplier(m,h,i):
    return (1+x**m)*gaussian(h+i,i)+sum(x**j for j in range(i+1,m))*gaussian(h-1+i,i)

def numerator(x,X,eta):
    A=x**8+x**10+x**12-x**17-x**20+x**21
    B=x**15-x**7-x**8-x**9-x**10-x**11
    C=x**7+x**9
    num=A+X*B+X**2*C
    if eta:
        num+=eta*(1-x)*(x**16*(1+x+2*x**2+x**3+2*x**4+x**5+x**6)
                    -X*x**11*(1+x**2+2*x**3+2*x**4+x**5+2*x**6))
    return num

def verify_endpoints():
    # Work with X independent, then use X=x^H for differentiation at one.
    import sympy as sp
    t, X, H = sp.symbols("t X H")
    for eta in (0,1):
        N=numerator(t,X,eta)
        for sign in (-1,1):
            assert N.subs({t:-1,X:sign})==6*eta*(1+sign)
        Y=N.subs(X,t**H)
        assert Y.subs(t,1)==0 and sp.diff(Y,t).subs(t,1)==0
        assert sp.expand(sp.diff(Y,t,2).subs(t,1)-4*H*(H+1)-6*eta*(3*H-13))==0
    # A deliberate outside-domain control. M=6, H=14 are not coprime.
    assert numerator(x,x**14,1)(-1)==12

def conjecture(m,h):
    if m==6:
        assert h%2==1
    num=numerator(x,x**h,int(m==6))
    den=(1-x)*(1-x**2)
    assert not num%den
    return num//den

def check(m,h):
    q=(m-4)*h-2*m
    assert q>max(m,h) and gcd(m,h)==1
    F=(m-1)*(h-1)
    S={0}
    for n in range(1,F):
        if any(n-d in S for d in (m,h,q)):S.add(n)
    G=tuple(d for d in range(1,F) if d not in S)
    L=anti(G)(1)
    v=upper((m,h,q))
    assert sum(v)==L and len(v)==2*len(G)+1 and v[-1]==1
    A,rem=divmod(gaussian(m+h,m),sum(x**j for j in range(m+h)))
    assert not rem
    rev=x**(F-len(v)+1)*Poly(v[::-1])
    E=multiplier(m,h,2)+x**6*gaussian(h+1,3)
    D=rev-A+multiplier(m,h,3)-x*E
    assert D==x*conjecture(m,h)
    assert D(1)==h*(h+1)+(3*(3*h-13)//2 if m==6 else 0)
    print(m,h,q,L,D(1),len(G),*list(D)[1:],flush=True)
    return len(v),D.degree(),int(L)

def main():
    verify_endpoints()
    tests=[(m,h) for m in range(6,24) for h in range(4,15)
           if (m-1)*(h-1)<=60 and (m-4)*h-2*m>max(m,h) and gcd(m,h)==1]
    assert len(tests)==21
    tests+=[(6,17),(6,19),(7,12),(7,13),(7,15)]
    print("M H q L dimQ genus and Q coefficients from zero")
    values=[check(*t) for t in tests]
    print("Cases, C and Q coefficients, stable classes",len(tests),*map(sum,zip(*values)))
if __name__=='__main__':main()
