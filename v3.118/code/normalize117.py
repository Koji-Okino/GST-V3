"""Derive the signs and all eight normalized rows of Section 4 from (8)-(10)."""
import limit
import sympy as sy
import nine117 as local

t = local.t
A,B,F,H,I,J,L,N,O,Q,P,Z,S,W,V,T=sy.symbols('A B F H I J L N O Q P Z S W V T')
A0,B0,F0,H0,I0,L0,N0=sy.symbols('A0 B0 F0 H0 I0 L0 N0')
J0=A0*F0/L0
O0=-B0*L0*N0/(A0*I0)
r=-N0/I0
Q0=H0/r
lam=r*H0/L0
W0=A0**2*I0/L0**2
T0=2*A0*I0*O0/F0
V0=-2*B0*L0*H0/(I0*F0)
Z0=H0*I0/L0
S0=2*A0*F0/I0
u=B0*F0/(H0*I0)
Pscale=J0*L0/O0
assert all(sy.cancel(z)==0 for z in [
 A0*O0-B0*r*L0, J0*T0+2*A0*B0*N0,J0*T0-2*L0*O0*W0,
 H0*T0-I0*N0*V0, J0*O0+u*H0*N0])
K=t-1
raw=[H*K*N-t*J*O-lam*I*L,H*I+t*B*F-K*N*Q,J*L+A*F*K-t*O*P,
     H*I-t*B*F-L*Z,J*L-A*F*K-I*S,F*T-A*I*O+B*L*N,
     J*T-A*B*K*N-L*O*W,H*T+A*B*t*O-I*N*V]
sub=dict(zip([A,B,F,H,I,J,L,N,O,Q,P,Z,S,W,V,T],
  [A0*local.A,B0*local.B,F0*local.FF,H0*local.HH,I0*local.II,J0*local.JJ,
   L0*local.LL,N0*local.NN,O0*local.OO,Q0*local.Q,Pscale*local.P,Z0*local.Z,
   S0*local.S,W0*local.W,V0*local.V,T0*local.T]))
factors=[-H0*N0,H0*I0,J0*L0,H0*I0,J0*L0,F0*T0/2,J0*T0/2,H0*T0/2]
for given,factor,actual in zip(raw,factors,local.rows,strict=True):
    assert sy.cancel(given.xreplace(sub)/factor-actual.xreplace({local.u:u}))==0
print('Eight rows in (29) agree identically with (8) after normalization (28).')
# At each endpoint, divide the derivative by the nonzero evaluation.
# At 0, rH0=lambda L0. At 1, pJ1=-lambda I1.
h,l,j,i,p,J1,I1=sy.symbols('h l j i p J1 I1')
assert sy.cancel((2*r*(h-r)-lam*l)/(r*H0)-(2*h/H0-l/L0-2/Q0))==0
P1=J1/p
lam1=-p*J1/I1
assert sy.cancel((2*p*(j+2-p)+lam1*(i+2))/(p*J1)
                 -(2*(j+2)/J1-(i+2)/I1-2/P1))==0
print('Both endpoint logarithmic derivative identities have the stated signs.')

