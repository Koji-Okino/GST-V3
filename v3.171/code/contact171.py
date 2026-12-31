"""Symbolic checks for the marked tangent formula and the gap-three obstruction."""
import limit
import sympy as s
from math import prod

n, A, b = s.symbols('n A b')
E = 10*n - 6*A - 4*b
d = A+b
g = 7*n-3*d
assert s.expand(2*n + E/2 - d - (g-A)) == 0
assert s.expand(3*A + b + 2*E - 3*n - 6 - (g+E-6)) == 0
x, y, z = s.symbols('x y z')
v = s.Matrix([x, y, z])
X = v.applyfunc(lambda q: q*(q-1))
Y = v.applyfunc(lambda q: q*q*(q-1))
theta = s.Matrix([1/(q*(q-1)*prod(q-t for t in v if t != q)) for q in v])
assert s.cancel(theta.dot(X)) == s.cancel(theta.dot(Y)) == 0
assert s.cancel(theta.dot(Y.jacobian(v)*X - X.jacobian(v)*Y)) == 1
print('Degree identities and contact bracket verified.')

t = s.Symbol('t')
r = s.Symbol('r', nonnegative=True, integer=True)
U, C = (s.Function(k)(t) for k in ('U', 'C'))
u, c = t**r*U, t**r*C
def wr(f, h):
    return f*s.diff(h, t) - h*s.diff(f, t)
assert s.expand(wr(u,c) - t**(2*r)*wr(U,C)) == 0
u0, u1, c0, c1, a1 = s.symbols('u0 u1 c0 c1 a1')
u = t*(u0+t*u1)
c = t*(c0+t*c1)
b1 = -c-u
I = 27*u**2*t*a1 - 9*u*b1*c + 2*c**3 + 9*wr(u,c)
assert s.expand(I).coeff(t,2) == 9*(u0*c1-c0*u1)
assert s.expand((c+u)*X[0]+u*Y[0] - (b1*x+c*x**2+u*x**3)) == 0
M = s.Matrix([[c0+u0,u0],[c1+u1,u1]])
assert s.expand(M.det() + u0*c1-c0*u1) == 0
print('Wronskian cancellation and the independent second and third jets verified.')

a, gamma, f = (s.Function(k)(t) for k in ('a', 'gamma', 'f'))
fp = s.diff(f,t)
beta = (a*s.diff(a,t)+gamma)/2
f2 = beta*fp + a**2*s.diff(f,t,2)/2
assert s.expand(2*f2 - a*s.diff(a*fp,t) - gamma*fp) == 0
lam, k, q = s.symbols('lam k q')
a = lam/t + k
beta = -lam**2/(2*t**3) + q/t**2
def term(j):
    return s.expand(beta*s.diff(t**j,t)+a**2*s.diff(t**j,t,2)/2)
assert term(2).coeff(t,-2) == 0
assert term(3).coeff(t,-1) == 3*lam**2/2
print('Second variation and the nonzero transverse pole coefficient verified.')
