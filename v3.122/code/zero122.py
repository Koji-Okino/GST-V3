"""The intersection K0 = ell = 0, over the rationals."""
import limit, cubics122 as cu
from sympy import QQ, groebner, symbols
import matrix120 as mat
from sympy.polys.rings import ring
from sympy import ZZ,Poly,gcd,factor
R,u,v=ring("u v",ZZ)
P=(u*u+1)*(v-1)*(v-3); Q=-(v*v+1)*(u-1)*(u-3)
X=(2*u-1)*(v-1)*(v-3);Y=-(2*v-1)*(u-1)*(u-3)
def at(f):
 z=[R.zero for i in range(5)]
 for (j,a,b,c,d,e,h),w in f.items():z[j]+=w*u**a*v**b*X**c*Y**d*P**e*Q**h
 return z
def h1(x,y,p,q):
 return p**2*u**2-p**2-2*p*q*u-2*p*q*v-2*p*u**2*x+2*p*u*x+2*p*y+q**2*v**2-q**2-2*q*v**2*y+2*q*v*y+2*q*x+2*u**2*x*y+2*v**2*x*y-x**2-y**2
def det(A,B,C):
 return sum(A[i]*(B[j]*C[k]-C[j]*B[k])for i,j,k in [(0,1,2),(1,2,0),(2,0,1)])
D,E,C,R0,S=mat.D,mat.E,mat.C,mat.R,mat.S
h=mat.det(D,E,C)
pol=[mat.det(D,C,R0),-mat.det(E,C,S),mat.det(D,C,S),-mat.det(E,C,R0),mat.r*h,h,mat.det(D,E,R0),mat.det(D,E,S)]
H=h1(X,Y,P,Q);print(H.degrees(),flush=True)
A=[at(f) for f in pol]
def minor(rows,cols):return det(*[[A[i][j] for j in cols]for i in rows])
U,V=u.as_expr(),v.as_expr()
coeff=cu.cf(cu.h,1)
sub={cu.x:X.as_expr(),cu.y:Y.as_expr(),cu.p:P.as_expr(),cu.q:Q.as_expr()}
assert R.from_expr(cu.relation.xreplace(sub))==R.from_expr(cu.ell.xreplace(sub))==0
assert H==R.from_expr(coeff.xreplace(sub)) and H.degrees()==(6,6)
def poly(f):
    return Poly.from_dict(dict(f),U,V,domain=ZZ).reorder(V,U)
B0,B1=[minor([i,4,5],[0,1,2]) for i in (0,1)]
assert (B0.degrees(),B1.degrees())==((34,33),(33,34))
a,b=[poly(H).resultant(poly(t)) for t in [B0,B1]]
assert (a.degree(),b.degree())==(368,360)
z=9*u**4-18*u**3-11*u**2+10*u+1
g=u**20*(u-3)**66*(u-1)**66*(2*u-1)**8*(u**2+1)**4*z
assert gcd(a,b).monic()==Poly(g.as_expr(),U).monic()
assert list(groebner([z.as_expr(),z.compose(u,v).as_expr(),H.as_expr()],V,U,domain=QQ))==[1]
print('Degrees',H.degrees(),B0.degrees(),B1.degrees(),'resultants',a.degree(),b.degree())
print('Primitive gcd of degree',g.degrees()[0],': u^20 (u-3)^66 (u-1)^66 (2u-1)^8 (u^2+1)^4 times',z)
print('Reflected pair of quartics and h1: unit ideal.')
for a,b in [(1,1),(1,3),(3,1),(3,3)]:
    s=symbols('s')
    def special(f):
        return [sum(w*a**i*b**j*s**(d+h)*2**(e+h)
                    for (k,i,j,c,d,e,h),w in f.items() if k==t) for t in range(3)]
    m=det(*[special(pol[i]) for i in [0,4,5]])
    k=coeff.xreplace({U:a,V:b,cu.x:1,cu.y:s,cu.p:2,cu.q:2*s})
    assert k==(4*a-5)+(4*b-5)*s**2-4*s
    assert gcd(Poly(k,s),Poly(m,s)).degree()==0
    print(a,b,'h1',k,'gcd degree 0')
