"""Exact elimination of the two trace moment systems for the third Laurent coefficient."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import sympy as S
from math import prod
q,r,s,l=S.symbols('q r s l') # s=e+m, r=em-e-m-q, l the proportionality constant
C,D,X,Y,Z,W,V=S.symbols('C D X Y Z W V')
p=[1,0,X,Y,Z,W,V]
# C,D have relative weights 0,1.  The following polynomials denote their derivatives.
c={1:(q+1)*C,2:(q+2)*D}
d={1:(q+2)*D}
for j in range(1,5):
    d[j+1]=l*X*c[j]+(2*l-1)*p[j+1]*C+(q+2)*p[j]*D
    c[j+2]=d[j+1]+(q+1)*p[j+1]*C
def deriv(j,a):
    assert all(i+j-1<=6 for i in range(2,7) if a.has(p[i]))
    return (c[j]*S.diff(a,C)+d[j]*S.diff(a,D)
            +sum(i*(p[i+j-1]-p[j]*p[i-1])*S.diff(a,p[i])
                 for i in range(2,8-j)))
def comm(j):
    return (deriv(2,d[j])-deriv(j,d[2])-(j-2)*d[j+1]
            +j*X*d[j-1]-2*p[j]*d[1])/2
trace={2:0,3:(2*(q+r)-s+3)*X,4:(2*(q+r)-2*s+4)*Y}
def row(j,a):
    # Implicitly multiply the input a by X^((r-w-j+1)/2), w its relative weight.
    w=sum(t*a.as_powers_dict().get(h,0) for t,h in enumerate([C,D]+p[2:]))
    return (deriv(j,a)+(r-w-j+1)*p[j+1]*a-trace[j]*a).subs(X,1)
def check(even):
    if even:
        mons=[C,C*Z,D*Y,C*Y**2,C*V,D*W,C*Z**2,C*Y*W,D*Y*Z]
        tests=[(2,D),(3,C),(2,C*Y),(4,D),(2,C*W),(2,D*Z),(3,C*Z),(4,C*Y)]
        last=[comm(3),Z*comm(3)]
        piv=[2,1,3,5,4,8,6,7]
    else:
        mons=[D,C*Y,C*W,D*Z,C*Y*Z,D*Y**2]
        tests=[(2,C),(3,D),(4,C),(2,C*Z),(2,D*Y)]
        last=[comm(4),Y*comm(3)]
        piv=[1,3,2,4,5]
    expr=[row(*a) for a in tests]+[a.subs(X,1) for a in last]
    matrix=[]
    for h in expr:
        poly=S.Poly(h,C,D,Y,Z,W,V)
        vals=[poly.coeff_monomial(m) for m in mons]
        assert S.expand(h-sum(a*m for a,m in zip(vals,mons)))==0
        matrix.append(vals)
    if even:
        # Two rows contain C*Y*W with identical coefficients.
        matrix[4]=[a-b for a,b in zip(matrix[4],matrix[7])]
    values=[1]+[None]*(len(mons)-1)
    den=[]
    for a,i in zip(matrix,piv):
        assert all(a[k]==0 or values[k] is not None or k==i for k in range(len(mons)))
        den.append(a[i])
        values[i]=S.cancel(-sum(v*z for v,z in zip(a,values) if z is not None)/a[i])
    assert den==([r-2,r-2,r-4,r-4,2,r-6,r-6,r-6] if even else
                 [r-1,r-3,r-3,r-5,r-5])
    polys=[S.factor(S.cancel(sum(v*z for v,z in zip(a,values))).as_numer_denom()[0])
           for a in matrix[-2:]]
    R=S.resultant(*polys,l)
    f=q+r
    P=f*(f+1)*(f-2*s+9)*(q+r**2-r*s+r+s)
    if even:
        target=-16*(q+1)*(q+3)**2*P*(f-s+4)*((q+1)*(f-2*s+9)-q+1)
    else:
        B=(q**3*(r-3)+q**2*(r**2-r*s-3*r+3*s-3)
           +q*(-4*r**2+3*r*s+r-3*s)+4*r**2-2*r*s)
        a,b,g,h=S.symbols('a b g h')
        positive=S.Poly(B.subs({q:a+b+g+6,r:2*a+h+8,s:2*a+b+9}),a,b,g,h)
        assert all(v>0 for v in positive.coeffs()) and positive.TC()==550
        target=(q+2)**4*P*(r-3)*B
    assert S.expand(R-target)==0
    print('even' if even else 'odd','trace identities',len(tests),'resultant verified')
for even in (True,False):
    check(even)
