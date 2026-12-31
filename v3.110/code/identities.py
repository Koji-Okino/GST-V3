"""Symbolic coefficient checks for the last two twelve-root classes."""
import limit
from sympy import symbols, expand, cancel, Poly, Matrix
t,Q,i,c,D,l,y=symbols('t Q i c D l y')
I=t**2+i*t+c
L=t**2+l*t+D
d=Q*y
h=(1+l*Q/(2*D))*y
v=-c*y
H=t**2+h*t+d
R=H*I
def ev(p):return p.subs(t,1)
S=2*ev(R)/ev(L)-c*d/D
n=h+i+1-(S+Q)/2
N=t**2+n*t+v
U=R-L*(S*t+c*d/D)
res=expand(R+U-(t-1)*N*(2*t+Q))
A=expand(2*i*d-D*S+(n-v)*Q)
for a in (res.coeff(t,0),res.coeff(t,1)-A,res.coeff(t,3),res.coeff(t,4),
          ev(R+U), l/D-2*h/d+2/Q, 2*h*c-l*c*d/D+2*v):
    assert cancel(a)==0
A1=cancel(A.coeff(y,1))
B1=cancel(A.subs(y,0))
S0=2*ev(I)/ev(L)
assert cancel(B1+D*S0-(i+1-S0/2)*Q+Q**2/2)==0
assert cancel(A-A1*y-B1)==0 and Poly(B1,Q).degree()==2
assert max(Poly(x,Q).degree() for x in (A1,-(1+l*Q/(2*D))*B1,-Q*B1))==3
h0,d0=symbols('h0 d0')
R0=(t**2+h0*t+d0)*I
U0=R0-L*((2*ev(R0)/ev(L)-c*d0/D)*t+c*d0/D)
assert Poly(U0,h0,d0).total_degree()==1
print('112202022: coefficient identities, degrees of the parameter tuple and linearity verified.')
a,b,gH,gI,gJ,gL,gF,H0,I0,J0,L0,F0=symbols('a b gH gI gJ gL gF H0 I0 J0 L0 F0')
H,I,J,L,F=[t**2+g*t+u for g,u in zip((gH,gI,gJ,gL,gF),(H0,I0,J0,L0,F0))]
assert expand(J*L-(t-a)*F*(t-1)).coeff(t,3)==gJ+gL-gF+a+1
assert expand(H*I-t*(t-b)*F).coeff(t,3)==gH+gI-gF+b
# Endpoint pole orders from (34), substituting the two equalities (33).
b,f,i,l=symbols('B F I L')
h=b+f-i
j=f-l
assert expand(i+j-l-f)==i-2*l
assert expand(b+l+h-i-f)==2*b+l-2*i
assert expand(j+l-i)==f-i
print('011222112: both cubic coefficients and endpoint pole substitutions verified.')
