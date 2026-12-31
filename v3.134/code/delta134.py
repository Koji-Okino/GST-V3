"""Four moving points on Delta=0 in the auxiliary Q system (exact)."""
import limit
from sympy import Matrix, cancel, diff, discriminant, expand, hessian, resultant, symbols

# Formal identities for the coefficient family, with K and h independent.
a, d, A, B, M, N, u, v, z = symbols('a d A B M N u v z')
D = u**2 - v**2*z
X, Y = u**2*A + z*M, v**2*z*B + N
H, T, P = X+Y, A*N-z*B*M, a*D+d*X
Q = a*(A+B)+d*A*B
assert expand(d*(T-A*H)+(A+B)*P-D*Q) == 0
assert expand(Matrix([[1,1,0],[-B,A,A*B],[d,0,a]]).det()-Q) == 0
print('The product identity and local determinant hold for the coefficient family.')

u, v, t, w, z = xs = symbols('u v t w z')
s, eps = symbols('s eps')
def pair(u,t):
    return 1+u**2+(1-2*u)*t, (u**2-1)*t**2+2*u*(1-u)*t-1
a,A = pair(u,t)
b,B = pair(v,w)
M = u**2*t*(2-t*w)+v**2
N = v**2*w*(2-t*w)+u**2
d = 2-t+z*(2-w)
D = u**2-v**2*z
X,Y = u**2*A+z*M, v**2*z*B+N
K = a-z*b
h = A+z**2*B+2*z*(u**2+v**2-(u+v)*t*w+t+w)
theta = 1+v**2*w**2*z**2
H,T,P = X+Y, A*N-z*B*M, a*D+d*X
Q = a*(A+B)+d*A*B
F = Matrix([K,H,P,Q])
gamma = Matrix([1+s, (1+s)/s, 1, 1, s**2])
point = dict(zip(xs,gamma))
def at(f):
    return cancel(f.subs(point))
assert all(at(f)==0 for f in [*F,D,X,Y,T])
assert at(d)==1+s**2
p, q = (1+s)**2*(1+s**2), 1+s**2*(1+s)**2
assert at(h)==expand(p) and at(theta)==expand(q)
assert resultant(p,q,s)==5
disc = 16*eps*(1+eps)*(17*eps**4+56*eps**3+57*eps**2+25*eps+8)
assert discriminant(p+eps*q,s)==expand(disc)
print('Moving quartic confirmed. Resultant 5, discriminant has order one at zero.')

J = F.jacobian(xs).subs(point)
minor = J.extract([0,1,3],[0,1,2]).det()
assert cancel(minor-4*(s+1)**2*(1+s**2)**2)==0
V = gamma.diff(s)
W = Matrix([-s*(s+2),2*s+1,-2*s,2*s,0])
L = Matrix([(s+1)**2,-s**2,1,0])
for vec in (J*V,J*W,L.T*J):
    assert all(cancel(x)==0 for x in vec)
# Differentiate in the five ambient coordinates, with s held constant.
E = hessian(L.dot(F),xs).subs(point)
assert cancel(V.dot(E*V))==cancel(V.dot(E*W))==0
assert cancel(W.dot(E*W)-16*s**2*(s-1)*(s+1)**3)==0
print('Rank-three minor, two tangent vectors, left kernel and contracted Hessian confirmed.')
print('Four points of auxiliary length two. Further multiplicity 8.')
