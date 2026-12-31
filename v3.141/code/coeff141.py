"""Rebuild the coefficients for the line proof from the two quotients."""
import limit
from flint import fmpz_mpoly_ctx
R=fmpz_mpoly_ctx.get(('r','s','u','v','X','Y'))
r,s,u,v,X,Y=R.gens()
x,p=4+(2*u-1)*X,2*u+1+(1+u*u)*X
y,q=4+(2*v-1)*Y,2*v+1+(1+v*v)*Y
assert (1+u*u)*x+(1-2*u)*p==(1+v*v)*y+(1-2*v)*q==5
def exact(f,g):
    a,b=divmod(f,g)
    assert not b
    return a
def mir(f):
    return f.compose(r,s,v,u,Y,X)
def ev(f,t):
    return f.subs({'s':t})
def at0(f):
    return f.subs({'r':0})
K=s-1
I=s*K+r*((1-s)*x+s*q)
L=s*K+r*((1-s)*p+s*y)
P=exact(L**2*(r*u**2*x-s)+(s-r*u*p)**2*I*K,r*s)
Q=exact(I**2*(K+r*v**2*y)-(K+r*v*q)**2*L*s,r*K)
a,b,c,d=[exact(ev(f,i),r) for f in (P-Q,Q) for i in (0,1)]
h,j=[exact(ev(f.derivative('s').derivative('s'),0),2) for f in (P-Q,Q)]
assert max(f.degrees()[0] for f in (a,b,c,d,h,j))==1
ell=5+p+q-2*x-2*y
Z=h*(j+ell)-ell*r*(b-a)
F=h*(a*d-b*c)-ell*a*b
G=a*Z-h*h*c
J=b*(Z+ell*h)-h*h*d
A=(u*u-1)*p*p+2*u*(1-u)*x*p-x*x
C=2*u*u*p*x*y-u*u*p*p*q+v*v*x*x*y
H=A+mir(A)+2*((u*u+v*v)*x*y+p*y+q*x-(u+v)*p*q)
assert (a,b,h)==(A+C*r,mir(A+C*r),-5+H*r)
G0=-5*((2*x-p)*A+5*x*x)
J0=-mir(G0)
assert (at0(G),at0(J))==(G0,J0)
assert b*G-a*J==h*F
poly=A*J0**2+mir(A)*G0**2-(A+mir(A)+H)*G0*J0
assert poly==5*at0(F)*(J0-G0)-H*G0*J0
assert max(e[4]+e[5] for e,k in poly.terms())==8
print('Both polynomial divisions exact. Coefficients of a, b, h, G and J verified.')
print('Syzygy and degree-eight identity verified in normalized coordinates.')
