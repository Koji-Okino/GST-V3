"""Formal polynomial identities used before the elimination computations."""
import limit
from sympy import symbols, expand, resultant, Matrix


def zero(*args):
    assert all(expand(v)==0 for v in args)


u,v,x,p,q,t,l=symbols('u v x p q t l')
D = 1+v**2
Y = (1+u**2)*x+(1-2*u)*p-(1-2*v)*q
zero(u**2*x-v**2*l-(2*u*p+2*(1-v*q)+q-x-1+l-p-1) - (Y-D*l))
A,B,F,G,H,I,J,K,L,N,O,W,Z,C=symbols('A B F G H I J K L N O W Z C')
X3,X4=A*B*F*H*K*N,A*B*F*G*J*O
X1,X2=X4-B*H*J*L*N,X3-A*H*I*J*O
delta=X1-X2
cdef=A*I*O-B*L*N-F*C
lw=J*C-L*O*W-A*B*K*N
iz=H*C-I*N*Z+A*B*G*O
zero(delta-X4-F*H*L*O*W-F*H*lw-H*J*cdef,
     delta+X3-F*I*J*N*Z-F*J*iz-H*J*cdef)
zero(C*(J*L+A*F*K)-O*(L**2*W+A**2*I*K)-L*lw+A*K*cdef,
     C*(H*I+B*F*G)-N*(I**2*Z-B**2*L*G)-I*iz+B*G*cdef)
print('Coordinate equation and both factorizations in (3)-(6) verified.')
a,b,c,d,e,k=symbols('a b c d e k')
C0=a+b*t+c*t**2
P=2*t+d
R=2*t+e
cols=[D**2*C0*P,D*C0*R,D**2*C0*(P-R)*t]
M=Matrix([[expand(f).coeff(t,i) for f in cols] for i in range(4)])
zero(*(M.extract([j for j in range(4) if j!=i],[0,1,2]).det() for i in range(4)))
print('All four cubic minors vanish on the factored columns.')
X,r,m,w,k,f=symbols('X r m w k f')
zero(X*a**2-X*(b-1)**2-(2*a+2*b-2)-(a+b-1)*(X*(a-b+1)-2))
even=(a+c*t**2)*(2*t+d)
zero(expand(even).coeff(t,3)*expand(even).coeff(t,0)-expand(even).coeff(t,1)*expand(even).coeff(t,2))
zero(m*((q*w+r**2)*f-2*r*q*k)-f*(q*m*w-k*C+r**2*m)-k*(C*f-2*r*q*m))
zero(G*J*L*(L*O*W+2*A*B*K*N)-K*N*(H*L**2*W+2*A**2*B*F*G*K)
     -(G*J*O-H*K*N)*L**2*W-2*A*B*G*K*N*(J*L-A*F*K))
print('Reflection factorization and identities for M0, M2 and M3 verified.')
a,b,U,V,j,h=symbols('a b U V j h')
S=(t-a)*(t-b)
Q=t**2+j*t+h
zero((a*V-U)*(b*V-U)-(U**2-(a+b)*U*V+a*b*V**2),
     resultant(S,Q,t)-Q.subs(t,a)*Q.subs(t,b),
     resultant(S,Q,t)-resultant(Q,S,t))
print('Both products in (33)-(34) verified as identities, allowing a=b.')
