"""Identities for the two lists of tail coefficients when r = 2H+M."""
from pathlib import Path
from runpy import run_path
if Path(__file__).with_name("limit.py").exists():
    run_path(str(Path(__file__).with_name("limit.py")))
if not __debug__:
    raise RuntimeError('Run without -O or -OO.')
import sympy as S

s,p,v,n,a=S.symbols('s p v n a')


def symmetric_test():
    # n=H, a=H/M, c=M/H. The four coefficients are (-1)^j b_j.
    c=1/a
    E=[1]+[S.expand(S.ff(c,j)/S.factorial(j)*v**j+
          S.ff(c,j-1)/S.factorial(j-1)*s*v**(j-1)+
          (S.ff(c,j-2)/S.factorial(j-2)*p*v**(j-2) if j>=2 else 0))
          for j in range(1,5)]
    L,B,C,D=E[1:]
    mul=[[1],[L],[B,L*L],[C,B*L,L**3],[D,C*L,B**2,B*L**2,L**4]]
    # Coefficients of F_0 and F_1 for the scaled T and W series.
    T=[[1,0],[0,1]]
    for j in range(2,6):
        T.append([S.expand((n+j-1-a)*s*T[j-1][k]
                 +(2*a+2-n-j)*p*(n+j-1)*T[j-2][k]) for k in range(2)])
    W=[None]+[[T[j][k]-(n+j)*v*T[j-1][k] for k in range(2)] for j in range(1,6)]
    rows=[(0,p*s**2),(0,p**2),(1,s**3),(1,p*s),(0,p*s*v),(1,p*v),(0,p*v**2)]
    mat=S.Matrix([[S.Poly(h*W[j][k],s,p,v).coeff_monomial(mon)
                 for j in range(1,5) for h in mul[4-j]] for k,mon in rows])
    value=-(a-1)*(2*a-n)**2*(3*a-n)*(4*a-n)*(n+1)**4*(n+2)**2*(n+3)/(2*a**4)
    assert S.cancel(mat.det(method='domain-ge')-value)==0
    print('Symmetric-node 7 by 7 minor verified')
    # Explicit identity for the last scaled coefficient. The vector is
    # grouped by W_1,...,W_5 and uses the listed order of multipliers.
    d=n*(a+1)*(2*a+1)
    P=(2*a-n)*(n+2)*(n+3)*(n+4)*(2*a-n-1)
    Q=-2*a*(n+3)*(n+4)*(a-n-1)*(2*a-n-1)
    Z=(4*a**3*n+6*a**3-2*a**2*n**2-6*a**2*n-9*a**2+2*a*n+3*a-n**2-3*n)
    coeff=[[2*(a+1)*P,2*(2*a-1)*P,(a-1)*(2*a-1)*P,0,0],
           [3*Q,(2*a-1)*Q,0],
           [-2*(n+4)*Z,(a+1)*(a-n)*(2*a-1)*(n+4)*(a-n-3)],
           [4*a*(a+1)*(a*n+2*a-n**2-4*n-1)],[d]]
    for k in range(2):
        total=sum(W[j][k]*sum(x*y for x,y in zip(coeff[j-1],mul[5-j],strict=True))
                  for j in range(1,6))
        assert S.expand(total)==0
    print('Scaled W_5 identity verified in both coordinates')


def single_test():
    # Here n=M+1 and c=M/H is an independent symbol.
    c=S.Symbol('c')
    A=lambda j:j/(j-1-c)
    V=lambda j:1-s*A(j)+p*A(j)*A(j-1)
    L=s+c
    B=p+c*s+c*(c-1)/2
    cols=[V(n+2),L*V(n+1),L**2*V(n),B*V(n)]
    mat=S.Matrix([[S.Poly(f,s,p).coeff_monomial(h) for f in cols] for h in [1,s,p,s*s]])
    value=-n**2*(n-1)*(n+1)*(2*c-n+1)*(2*c-n+2)*(3*c-n+1)/(
        (c-n)**2*(c-n-1)*(c-n+1)**3*(c-n+2))
    assert S.cancel(mat.det(method='domain-ge')-value)==0
    print('Single-node 4 by 4 minor verified')


if __name__=='__main__':
    symmetric_test()
    single_test()
