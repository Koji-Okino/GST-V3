"""Symbolic checks on the constant branch, without specializing R."""
import limit
from flint import fmpz_mpoly_ctx

ring=fmpz_mpoly_ctx.get(('u','v','z','R','t','w'))
u,v,z,R,t,w=ring.gens()
P,Q=R+t*(2-t*w),1+R*w*(2-t*w)
D,S=P+R*Q,Q+P*z
J,K=(1-t)**2,(1-w)**2
A,B=(u*u-1)*t*t+2*u*(1-u)*t-1,(v*v-1)*w*w+2*v*(1-v)*w-1
X,Y=1+u*u+(1-2*u)*t,1+v*v+(1-2*v)*w
assert A+X==J*u*u+t*(1-t) and B+Y==K*v*v+w*(1-w)
# With k=zQ/P and delta=D/(PQ), clear the denominators in (42).
assert z*z*P==-z*z*Q*R+D*z*z
assert -z*z*P==z*Q-z*S
assert z*P*(-Q*S)==z*Q*(-P*S)
C=P*Q*(2-t+z*(2-w))
U=C-t*(1-t)*D-P*S
V=C-w*(1-w)*D*z-Q*S
a=(1+t)*J*D+U-J*C
b=(1+w)*K*D*z+V-K*C
# The endpoint equations and (43) give zero for each of these four defects.
e1,e2=C-D*X,C-z*D*Y
e3,e4=A*D+P*S,B*D*z+Q*S
au,bv=U-D*J*u*u,V-D*K*z*v*v
assert au==e1-e3 and bv==e2-e4
aa,bb=a-2*t*D*J*u,b-2*w*D*K*z*v
assert aa==au-J*e1 and bb==bv-K*e2
F=a*a-4*t*t*D*J*U
G=b*b-4*w*w*D*K*z*V
H=K*z*R*U-J*V
L=-J*K*S*(P+Q*z)+2*K*z*U+2*J*V-w*K*z*a-t*J*b+2*(t+w)*z*J*K*D
h1=A+z*z*B+2*z*(u*u+v*v-(u+v)*t*w+t+w)
assert F==aa*(a+2*t*D*J*u)-4*t*t*D*J*au
assert G==bb*(b+2*w*D*K*z*v)-4*w*w*D*K*z*bv
assert H==K*z*R*au-J*bv+D*J*K*z*(R*u*u-v*v)
assert L-D*J*K*h1==-J*K*(e3+z*e4)+2*K*z*au+2*J*bv-w*K*z*aa-t*J*bb
assert all(g.degrees()[2]<=2 for g in (F,G,H,L))
print("General identities (40)-(47) verified before specializing R.")
ap=a.derivative('z')
up=U.derivative('z')
cp=C.derivative('z')
assert F.derivative('z').derivative('z')==2*ap*ap
assert F.derivative('z')==2*a*ap-4*t*t*D*J*up
assert ap==up-J*cp and up-cp==-P*P
print("Derivative identities for the nonzero polynomial F verified.")
import opposite129 as o
for left,right in zip((F,G,H,L),(o.F,o.G,o.H,o.L)):
    assert left.subs({'R':-1})==right.compose(t,w,z)
print("All four polynomials agree with the R = -1 calculation.")
