"""Verify the five-equation reduction and the perturbation identities."""
import limit
from flint import fmpz_mpoly_ctx
U = fmpz_mpoly_ctx.get(tuple('uvtwzRABMNadXY'))
u,v,t,w,z,R,A,B,M,N,a,d,X,Y = U.gens()
P,Q=R+t*(2-t*w),1+R*w*(2-t*w)
D,S=P+R*Q,Q+z*P
diff=u*u-v*v*z
assert A*N-z*B*M==A*(v*v*z*B+N)-B*(u*u*A+z*M)+diff*A*B
assert (P*Q-D)==R*(t*w-1)*((t*w)**2-3*t*w+1)
# T=0 and H=0, in variables A,zB.
T0=A*Q-z*B*P
H0=A+R*z*B+S
assert D*A+P*S==R*T0+P*H0
assert D*z*B+Q*S==Q*H0-T0
assert D*(A+z*P)==(D*A+P*S)-P*Q*(1-z*R)
assert D*(a*(1-R*z)+d*(A+z*P))==(a*D-d*P*Q)*(1-z*R)+d*(A*D+P*S)
print('Linear solve, determinant D, cancellation of 1-Rz and open factors verified.')
A0,B0=(u*u-1)*t*t+2*u*(1-u)*t-1,(v*v-1)*w*w+2*v*(1-v)*w-1
a0,b0=1+u*u+(1-2*u)*t,1+v*v+(1-2*v)*w
J,K=(1-t)**2,(1-w)**2
d0=2-t+z*(2-w)
C=P*Q*d0
U0,V0=C-t*(1-t)*D-P*S,C-w*(1-w)*D*z-Q*S
aa,bb=(1+t)*J*D+U0-J*C,(1+w)*K*D*z+V0-K*C
e=A0*D+P*S
f=B0*D*z+Q*S
i,j=C-D*a0,C-D*z*b0
r,s=i-e,j-f
p,q=r-J*i,s-K*j
assert U0-D*J*u*u==r and V0-D*K*z*v*v==s
assert aa-2*t*D*J*u==p and bb-2*w*D*K*z*v==q
import rank130 as ref
args=(z,R,t,w)
F,G,H,L=[g.compose(*args) for g in (ref.F,ref.G,ref.H,ref.L)]
h=A0+z*z*B0+2*z*(u*u+v*v-(u+v)*t*w+t+w)
assert F==p*(aa+2*t*D*J*u)-4*t*t*D*J*r
assert G==q*(bb+2*w*D*K*z*v)-4*w*w*D*K*z*s
assert H==K*z*R*r-J*s+D*J*K*z*(R*u*u-v*v)
assert L-D*J*K*h==-J*K*(e+z*f)+2*K*z*r+2*J*s-w*K*z*p-t*J*q
print('The lift implies all four quadratics and the two recovery formulas.')
c1,c2=X,Y
assert u*u*(A+c1)+z*(M-c1*v*v)==u*u*A+z*M+c1*diff
assert v*v*z*(B+c2)+N-c2*u*u==v*v*z*B+N-c2*diff
from itertools import permutations
rows=[[1,1,0],[-B,A,A*B],[d,0,a]]
assert sum((-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])*
           rows[0][perm[0]]*rows[1][perm[1]]*rows[2][perm[2]]
           for perm in permutations(range(3)))==a*(A+B)+d*A*B
print('Two independent shifts on the diagonal and the local determinant verified.')
