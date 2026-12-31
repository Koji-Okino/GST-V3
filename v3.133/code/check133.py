"""Four moving points after the first perturbation, exact symbolic check.
Requires SymPy only. Run with python -B check133.py.
"""
import limit
from sympy import Matrix, symbols, hessian, cancel, discriminant, resultant, factor
u,v,t,w,z=vars5=symbols("u v t w z")
def blocks(u,t):
    return 1+u*u+(1-2*u)*t, (u*u-1)*t*t+2*u*(1-u)*t-1
a,A=blocks(u,t)
b,B=blocks(v,w)
M=u*u*t*(2-t*w)+v*v
N=v*v*w*(2-t*w)+u*u
d=2-t+z*(2-w)
D=u*u-v*v*z
K=a-z*b
h=A+z*z*B+2*z*(u*u+v*v-(u+v)*t*w+t+w)
X=u*u*A+z*M
Y=v*v*z*B+N
H=X+Y
T=A*N-z*B*M
P=a*D+d*X
theta=1+(v*w*z)**2
curve={v:(u-2)/(u-1),z:(u-1)**2,t:1,w:1}
p=u**4-2*u**3+2*u**2-4*u+4
q=1+(u-1)**2*(u-2)**2
def at(expr):
    return cancel(expr.subs(curve))
assert [at(f) for f in (K,H,T,P,h,theta,D)]==[0,0,0,0,p,q.expand(),4*u-4]
assert at(M)==cancel(p/(u-1)**2)
assert discriminant(p,u)==2304 and resultant(p,q,u)==925
print('Moving quartic confirmed, discriminant 2304, resultant 925.')
F=Matrix([K,H,T,P])
J=F.jacobian(vars5).subs(curve)
assert cancel(J.extract([0,1,2],[0,1,3]).det()+16*(u-1)*p)==0
a1=Matrix([1,1/(u-1)**2,0,0,2*(u-1)])
a2=Matrix([(u+1)*(u-1),3-2*u,2*(u-1),-2*(u-1),0])
L=Matrix([(u-2)**2,-(u-1)**2,0,1])
for mat in (J*a1,J*a2,L.T*J):
    assert all(cancel(f)==0 for f in mat)
# Choose the coefficients of L at the point before taking derivatives.
Q=sum((L[j]*hessian(F[j],vars5) for j in range(4)),Matrix.zeros(5)).subs(curve)
assert cancel(a1.dot(Q*a1))==cancel(a1.dot(Q*a2))==0
val=16*(u-1)**2*(u**2-2*u+2)*(u**2+2*u-4)
assert cancel(a2.dot(Q*a2)-val)==0
print('Tangent plane and contracted Hessian confirmed, quadratic evaluation',factor(val))
print('Four additional torus points of length two. Added contribution 8.')
