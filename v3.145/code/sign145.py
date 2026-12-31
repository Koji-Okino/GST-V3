"""Identities used in real sign tests, over the integers."""
import limit
from flint import fmpz_mpoly_ctx as Context
C=Context.get(('A1','A2','A3','H','x','y','z'))
a,b,c,h,x,y,z=C.gens()
p,q,r=b+c-h,a+c-h,a+b-h
Q=5*h*h-5*(p*p+q*q+r*r)+6*(p*q+p*r+q*r)
U,V=(a-p,b-q,c-r),(a-p-h,b-q-h,c-r-h)
assert Q==4*((a+b+c)**2-2*(a*a+b*b+c*c)-h*(a+b+c)+2*h*h)
assert Q.compose(C.constant(0),b,c,h,x,y,z)==4*(-h*(b+c-2*h)-(b-c)**2)
assert Q.compose(h,b,c,h,x,y,z)==4*(h*(b+c)-(b-c)**2)
assert Q.compose(z*h,(1+x)*h,-y*h,h,x,y,z)==h*h*(1-8*(x+y)-16*x*y-(2*z-1-2*x+2*y)**2)
assert (Q-4*(V[0]**2+V[1]*V[2])).compose(p,b,c,h,x,y,z)==0
assert (Q-4*(U[0]**2+U[1]*U[2])).compose(p+h,b,c,h,x,y,z)==0
print('Six integral identities for both real signs verified.')
