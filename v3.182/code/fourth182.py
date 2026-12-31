"""Exact coefficient checks for the fourth Laurent coefficient."""
from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

import sympy as S
from math import comb

a, q = S.symbols('a q')
z, t = q / 2, (q + 1) / 2

def fall(x, k):
    return S.ff(x,k) if k >= 0 else 1/S.ff(x-k,-k)

def C(n, i, j):
    # [h^i l^j] C_n(q), normalized by (-1)^t binom(z,t).
    if i<0 or j<0:
        return 0
    u = 2*i + 3*j
    c = S.ff(z/a, i+j)/S.factorial(i)/S.factorial(j)
    value = 0
    for r in range(u+1):
        if (r+n)%2==0:
            continue
        k = u - (r+n-1)//2
        value += (1 if k%2==0 else -1)*comb(u,r)*fall(t,k)*fall(z-t,u-k)/fall(z,u)
    return S.cancel(c*value)

def row(i,j):
    return (C(4,i,j),S.cancel(-a*C(2,i,j)+C(2,i-1,j)),
            S.cancel(2*C(1,i-1,j)+C(1,i,j-1)))

def determinant():
    L=[(1,0),(0,1),(2,0)]
    matrix=S.Matrix([row(i,j) for i,j in L])
    expected=-48*(q-1)*(q+1)**2*(q*q-6*q+12-a*(q-2))/(a*a*(q-6)*(q-4)**2*(q-2)**3)
    assert S.cancel(matrix.det()-expected)==0
    print('Odd q, gcd two: symbolic determinant verified')
    # Independent direct expansion in the original polynomial with h and l.
    v,h,l=S.symbols('v h l')
    for A,Q in [(3,9),(3,11),(4,11),(5,19)]:
        W=(1+v)**A*((1-v)**A+h*v*v*(1-v)**(A-2)+l*v**3*(1-v)**(A-3))
        # e W Y' = q W' Y in the reversed source variable v.
        W=S.Poly(W,v)
        Y=[S.Integer(1)]
        for n in range(1,Q+5):
            Y.append(S.expand(sum((Q*j-2*A*(n-j))*W.nth(j)*Y[n-j]
                                  for j in range(2,min(n,2*A)+1))/(2*A*n)))
        cols=[S.Poly(c,h,l) for c in [Y[Q+4],(h-A)*Y[Q+2],(2*h+l)*Y[Q+1]]]
        actual=S.Matrix([[c.nth(i,j) for c in cols] for i,j in L])
        scale=(-1)**((Q+1)//2)*S.binomial(S.Rational(Q,2),(Q+1)//2)
        assert actual==scale*matrix.subs({a:A,q:Q})
    print('Direct polynomial expansions: 4/4')

def mixed():
    x=S.symbols('x2:6')
    v=S.Symbol('v')
    U=sum(w*v**i for i,w in enumerate(x,2))
    def expand(j):
        return S.Poly(sum(S.binomial(S.Rational(j,5),k)*U**k for k in range(7)),v)
    F,G=map(expand,(6,8))
    D=[None]+[F.nth(6+i) for i in range(1,5)]
    u,w,y,z=x
    cols=[u*w*D[1],z*D[1],u*u*D[2],y*D[2],w*D[3],u*D[4],
          w*G.nth(9),u*G.nth(10),G.nth(12)]
    rows=[]
    for k5 in range(3):
        for k4 in range(4):
            for k3 in range(5):
                d=12-5*k5-4*k4-3*k3
                if d>=0 and d%2==0:
                    rows.append((d//2,k3,k4,k5))
    assert len(rows)==10 and rows[0]==(6,0,0,0)
    M=S.Matrix([[S.Poly(c,*x).nth(*r) for c in cols] for r in rows[1:]])
    assert M.det()==-S.Rational(4478976,5**25)
    print('Mixed gap (5,6,8): 9 by 9 minor equals -4478976/5^25')

if __name__=='__main__':
    determinant()
    mixed()
