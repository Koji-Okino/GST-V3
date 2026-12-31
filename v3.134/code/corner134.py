"""Two more boundary charts. All computations use exact polynomials."""
import limit
from sympy import Poly, cancel, expand, symbols, discriminant, resultant, gcd, diff

if not __debug__:
    raise RuntimeError('Assertions must be enabled.')
u,v,t,w,z,r,l,x = symbols('u v t w z r l x')
a = 1+u**2+(1-2*u)*t
A = (u**2-1)*t**2+2*u*(1-u)*t-1
b,B = (p.xreplace({u:v,t:w}) for p in (a,A))
M = v**2 + u**2*t*(2-t*w)
N = u**2 + v**2*w*(2-t*w)
D = u**2-v**2*z
d = 2-t+z*(2-w)
X = u**2*A+z*M
K = a-z*b
H = X+v**2*z*B+N
T = A*N-z*B*M
P = a*D+d*X
h = A+z**2*B+2*z*(u**2+v**2-(u+v)*t*w+t+w)
def chart(f):
    p = expand(f.xreplace({t:l*x,w:1/x,z:r*x}))
    Poly(p,u,v,r,l,x)
    return p

k,g,j,y,bh = [chart(f) for f in (K,H/w,T+H,P,h)]
theta = chart(1+v**2*w**2*z**2)
reflected = chart(z**2+u**2*t**2)
assert theta == 1+v**2*r**2
assert reflected == expand(x**2*(r**2+u**2*l**2))
assert chart(D).subs(x,0)==u**2
def boundary(f):
    return f.subs(x,0)
for first,second in (
    (k,2*r*v-r+u**2+1),
    (g,v**2*(2-l+r*(v**2-1))),
    (y,u**2*(r+u**2-1)),
    (bh,(r*v-r+1)*(r*v+r-1))):
    assert expand(boundary(first)-second)==0
assert cancel(boundary(bh-(r*v+r-1)*(k-y/u**2)/2))==0
# The equations y=k=g=0 at x=0 give r, v and l, in this order.
R = 1-u**2
on = {r:R,v:-u**2/R,l:1/R}
def at(f):
    return cancel(boundary(f).xreplace(on))
f = u**4+2*u**3-u**2+1
assert all(at(e)==0 for e in (y,k,g,bh))
assert cancel(at(j)+u**4*f/((u-1)**2*(u+1)**4))==0
assert discriminant(f,u)==-848
assert at(theta)==u**4+1 and resultant(f,u**4+1,u)==17
assert gcd(f,u*R*(2*u-1))==1
# Subtract a combination of the four regular equations from h. The
# difference vanishes identically at x=0, so only its x derivative enters.
residual = bh-(r*v+r-1)*(k-y/u**2)/2
slope = at(diff(residual,x))
assert cancel(slope-2*u**5*(2*u-1)/R)==0
print('Four boundary centers. Discriminant -848, perturbation resultant 17.')
print('Residual derivative 2*u^5*(2*u-1)/(1-u^2) is a unit at each center.')
print('The reflected perturbation is divisible by x^2.')
print('Four simple points and four reflected simple points after the extra perturbation.')
