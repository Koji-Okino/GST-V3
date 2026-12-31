"""Relative trace equations for the upper gaps. The row generator extends third180.py."""
from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

import sympy as S

q,r,s,l=S.symbols('q r s l') # Here the internal variable q stands for the moving gap u.
C,D,X,Y,Z,W,V=S.symbols('C D X Y Z W V')
p=[1,0,X,Y,Z,W,V]
# C,D have relative weights 0,1.  The following polynomials denote their derivatives.
h=S.symbols('h0:6')
hh=S.symbols('hh0:6')
c={1:(q+1)*C,2:(q+2)*D}
d={1:(q+2)*D}
for j in range(1,5):
    d[j+1]=l*X*c[j]+(2*l-1)*p[j+1]*C+(q+2)*p[j]*D+h[j]
    c[j+2]=d[j+1]+(q+1)*p[j+1]*C
def deriv(j,a):
    assert all(i+j-1<=6 for i in range(2,7) if a.has(p[i]))
    assert (j==2 or all(not a.has(v) for v in h[2:]))
    return ((sum(hh[i]*S.diff(a,v) for i,v in enumerate(h[2:],2)) if j==2 else 0)+(q+3)*h[j]*S.diff(a,h[1])+c[j]*S.diff(a,C)+d[j]*S.diff(a,D)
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
def build(even):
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
    return mons,expr,piv

e,m,mu=S.symbols("e m mu")
def P(i):
 return S.cancel(((mu-1)+(1-mu)**i)/mu)
def tau(j):
 if j==1:return q+r+1
 return (2*(q+r+s)-j*(s-1))*P(j-1)
def mult(i,j): # on T of weight q+3+i
 return S.expand(tau(j)-(r-2-i-(j-1))*(1-P(j)))
def kvals(expr,even):
 expr=S.expand(expr)
 val=0
 for z in S.Add.make_args(expr):
    z1=z
    wt=0
    for i,v in enumerate(p[2:],2):
        t=z.as_powers_dict().get(v,0)
        if t:
            z1=z1.subs(v,P(i))
            wt+=i*t
    for i in range(1,5):
        if z.has(h[i]):
            z1=z1.subs(h[i],mult(0,i));wt+=i+1
            break
        if z.has(hh[i]):
            z1=z1.subs(hh[i],mult(0,i)*mult(i-1,2));wt+=i+2
            break
    else:continue
    assert wt%2==(0 if even else 1), (wt,z)
    val+=z1/(mu-1)**((wt-(2 if even else 3))//2)
 return S.factor(val)

def determinant(even):
    mons,expr,piv=build(even)
    nodes=[e]
    params={l:1/(e-1)}
    rows=[]
    for g in expr:
        poly=S.Poly(g,C,D,Y,Z,W,V)
        vals=[poly.coeff_monomial(v) for v in mons]
        rem=S.expand(g-sum(v*a for v,a in zip(mons,vals)))
        assert not rem.has(C,D)
        k=kvals(rem,even)
        rows.append([S.cancel(S.sympify(z).subs(params)) for z in vals+[k.subs(mu,v) for v in nodes]])
    if even:
        rows[4]=[z-y for z,y in zip(rows[4],rows[7])]
    target=[r-2,r-2,r-4,r-4,2,r-6,r-6,r-6] if even else [r-1,r-3,r-3,r-5,r-5]
    assert [a[i] for a,i in zip(rows,piv)]==[S.sympify(t).subs(params) for t in target]
    free=[0]+[len(mons)+i for i in range(len(nodes))]
    matrix=[]
    for idx in free:
        values=[int(i==idx) if i in free else None for i in range(len(rows[0]))]
        for a,i in zip(rows,piv):
            assert all(v is not None or z==0 or j==i for j,(v,z) in enumerate(zip(values,a)))
            values[i]=S.cancel(-sum(v*z for v,z in zip(values,a) if v is not None)/a[i])
        matrix.append([S.factor(S.cancel(sum(v*z for v,z in zip(values,a))).subs({q:e*m-e-m-r,s:e+m}))
                       for a in rows[len(piv):]])
    return S.Matrix(matrix).det()

def check():
    x,y,z=S.symbols('x y z')
    for even in (True,False):
        den=2*(e-1)**3*(r-6)*(r-4)*(r-2)**2 if even else -2*(e-1)**2*(r-5)*(r-3)*(r-1)
        num=S.cancel(determinant(even)*den)
        a=S.Poly(num.subs({m:9+y+z,r:8+y,e:4+x}),x,y,z)
        assert all(c<0 for c in a.coeffs())
        assert (len(a.coeffs()),a.TC())==((168,-1010160) if even else (192,-410550))
        print('even' if even else 'odd',len(a.coeffs()),a.TC(),'all nonzero coefficients negative',flush=True)

if __name__=='__main__':
    check()
