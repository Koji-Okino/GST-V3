"""Additional identities for the first variation, the inverse image and the two centers."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import sympy as S

# Equations (18)-(21). Separate polynomial terms and use U'' to eliminate
# the term (W')^2 W^(a-2). The calculation is linear in c.
m=S.Symbol("m")
delta=m-8
s=2*m-8
a=(m+s)/4
a0=4*(a-1)
B=-delta*(delta+4)/(m*a*a0)
first=-delta/(m*a)
cross=S.cancel((2-8/m)*(m/4)*(-delta/m))
assert S.cancel(cross+delta*(m-4)/(2*m))==0
assert S.cancel(first-cross/(a*(a-1))-B)==0
second=S.cancel(cross/(a-1))
assert S.cancel(second+2*delta*(m-4)/(m*a0))==0
assert S.cancel(first-second/a-B)==0
assert S.Matrix([[4,1],[12,-2]]).det()==-20
print('Quartic variation, cancellation and two final rows verified.')

# Use the squared moduli in (35) directly, without hyperbolic functions.
p,k,t,w=S.symbols('p k t w')
D,E=k+t*t,k+t*t+2*p
diff=(D-4*t)**3*(E+6*t)**2-(D+4*t)**3*(E-6*t)**2
q=S.Poly(S.cancel(diff/(-16*t)),t)
assert all(i%2==0 for (i,),c in q.terms())
F=sum(c*w**(i//2) for (i,),c in q.terms())
a,b,c,d=S.Poly(F,w).all_coeffs()
disc=b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d
J=-125*k*k+3*k*p*p-140*k*p+900*k+4*p*p-144*p
assert S.expand(disc-9216*(k+p*p-4*p)**3*J)==0
assert S.expand(a-3*p+10)==S.expand(d-3*k*k*p*(k+2*p))==0
print('Squared moduli and the expanded cubic discriminant verified.')

# (54)-(58). Alternating determinants and the two coefficients at D_i.
B,A,F,G=[S.Matrix(S.symbols(name+'0:3')) for name in 'bafg']
def det(U,V,W):
    return S.Matrix.hstack(U,V,W).det()
assert all(S.expand(t)==0 for t in
           det(G,B,A)*F-det(F,B,A)*G+det(F,G,A)*B-det(F,G,B)*A)
l,m,L,M,a,b,c,d,z,r,w=S.symbols('l m L M a b c d z r w')
N=a*m+b*l
H=a*M+b*L
C=m*L-M*l
T=d*H*m-c*N*M
V=d*H*l-c*N*L
assert S.expand(d*H*m*(r-c*z)-c*N*M*(r-d*z)-r*T+c*d*b*z*C)==0
assert S.expand(d*H*l*(w-c*z)-c*N*L*(w-d*z)-w*V-c*d*a*z*C)==0
assert S.expand(a*T+b*V-(d-c)*N*H)==0
# Symmetric-square resultant in terms of the 2 by 2 minors.
p,q,r=B
s,t,u=A
syl=S.Matrix([[p,q,r,0],[0,p,q,r],[s,t,u,0],[0,s,t,u]])
assert S.expand(syl.det()-(p*u-r*s)**2+(p*t-q*s)*(q*u-r*t))==0
print('Alternating rows, two outside coefficients and the resultant formula verified.')
