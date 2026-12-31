"""Verify the affine-row and constant-term expansions before specialization."""
from construct129 import fmpz_mpoly_ctx, det, exact
ring=fmpz_mpoly_ctx.get(('t','r','u','v','x','p','y','q'))
t,r,u,v,x,p,y,q=ring.gens()
k=t-1
alpha,beta=r*u*p,1-r*v*q
A,B=t-alpha,t-beta
I,L=t*k+r*(x+(q-x)*t),t*k+r*(p+(y-p)*t)
W,V=r*u*u*x-t,k+r*v*v*y
N,O=(k*r*u*x,t*(alpha-1),t*k),(-k*beta,t*r*v*y,t*k)
R,S,D,E=[],[],[],[]
for n,o in zip(N,O):
    rho=(L*o*W+2*A*B*k*n)%I
    eta=(I*n*V-2*A*B*t*o)%L
    R.append(exact(rho.subs({'t':0}),r*r*x))
    S.append(exact(eta.subs({'t':1}),r*r*y))
    D.append(q*R[-1]-exact(rho.subs({'t':1}),r*r))
    E.append(p*S[-1]-exact(eta.subs({'t':0}),r*r))
C=[2*(r*u*x+beta),-2*(r*v*y+1-alpha),r*((1+u*u)*x-q)-2*beta]
for row,degree in zip((R,S,D,E,C),(2,2,1,1,1)):
    assert all(f.degrees()[1]<=degree for f in row)
def parts(a,b,c):
    return a+1,(a+1)*b+(1-3*a)*c,b+c,a*b+(1-2*a)*c
a,b,c,d=parts(u,x,p)
e,f,g,h=parts(v,y,q)
def zero(F):
    return F.subs({'r':0})
for row,m,prod in [(R,2*(u*p-x),a*b),([i-p*j for i,j in zip(E,S)],p*(p-x),c*d)]:
    assert zero(row[2])==m
    assert [zero(2*i+m*j) for i,j in zip(row,C)]==[-2*prod,0,0]
assert zero(det(D,C,R))==2*a*b*g*h
assert -zero(det(E,C,S))==2*e*f*c*d
print('Five degree bounds, two affine-row expansions and both quartic constant terms verified.')
