"""Collinearity obstruction. All operations are over the integers."""
import limit
from flint import fmpz_mpoly_ctx
ring=fmpz_mpoly_ctx.get(('u','v','t','x','p','y','q'))
u,v,t,x,p,y,q=ring.gens()

def flip(f):
    return f.compose(v,u,t,y,q,x,p)

def subst(f,a,b,c,d):
    return f.compose(u,v,t,a,b,c,d)

def co(f,i):
    return ring.from_dict({e[:2]+(0,)+e[3:]:z for e,z in f.terms() if e[2]==i})

def A(s,X,P):
    return (s**2-1)*P**2+2*s*(1-s)*X*P-X**2

a=A(u,x,p)
b=flip(a)
c=2*u**2*p*x*y-u**2*p*p*q+v**2*x*x*y
d=flip(c)
h=a+b+2*((u*u+v*v)*x*y+p*y+q*x-(u+v)*p*q)
K=(1+u**2)*x+(1-2*u)*p
assert a*(2*x-p)+K*x*x==(u-1)*(x-p)*((u+1)*(x*x+p*p)-(3*u+1)*x*p)
X,P=2*u-1,1+u**2
Y,Q=2*v-1,1+v**2
L=2*X-P
M=flip(L)
assert L==-(u-1)*(u-3)
def factors(s):
    return (s*s-2*s+2,s*s-s-1,s*s-s+1)
A0=A(u,X,P)
f,g,j=factors(u)
assert A0==f*g*j
C=subst(h-a-b,X,P,Y,Q)
for i,F in enumerate(factors(u)):
    for k,G in enumerate(factors(v)):
        R=C.resultant(G,1).gcd(F)
        assert R==(F if i==k and i<2 else 1)
assert not (u**4+4)%f
assert C.compose(u,1-u,t,x,p,y,q)%g==-50
print("Nine pairs of quadratic factors checked. Only (1,1),(2,2) can share a zero.")
print("First pair forces u^4=v^4=-4. Second has cross term -50 when v=1-u.")

def hat(F):
    return subst(F,X*M,P*M,-Y*L,-Q*L)
D,N=hat(a),hat(b)
e1,e2=hat(h),hat(a*d-b*c)
x0,p0=X*t-5,P*t-10
assert P*x0-X*p0==5*L and 2*x0-p0==L*t
poly=t*A(u,x0,p0)+5*x0**2
assert co(poly,3)==A0
H=co(poly,2)**2-3*co(poly,3)*co(poly,1)
e3=N**2*M**4*H-D**2*L**4*flip(H)
R=e1.resultant(e2,1)
S=e1.resultant(e3,1)
def prim(F):
    return F//F.content() if F.leading_coefficient()>0 else -F//F.content()
expected=u**2*f**2*g**4*(u-3)**26*(u-1)**28
assert prim(R.gcd(S))==expected
print('Bidegrees:',[tuple(map(int,F.degrees()[:2])) for F in (e1,e2,e3)])
print('Resultant degrees:',R.total_degree(),S.total_degree())
print('Primitive gcd u^2 (u^2-2u+2)^2 (u^2-u-1)^4 (u-3)^26 (u-1)^28')
