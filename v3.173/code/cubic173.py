"""Local leading terms of the cubic, degree identities and sharpness."""
import limit
import sympy as s
from itertools import combinations

p,l,m,u,v,n,A,b=s.symbols('p l m u v n A b')
def lead(values,p,l):
    c=-l-p
    z=[3*p*x+c for x in values]
    z.append(-sum(z))
    return s.factor(10*sum(x**3 for x in z)+33*(-9*p*l*c+2*c**3))

assert lead([0,0,0,1,1],p,l).equals(27*(2*l-p)*(3*l-p)*(7*l+2*p))
assert lead([0,0,0,0,1],p,l).equals(27*(p+l)*(2*p**2+15*l*p+42*l**2))
assert lead([0,0,0,1,0],p,0)==54*p**3
assert lead([0,0,0,1,l/p],p,l).equals(27*(p+l)*(p+2*l)*(2*p+l))
assert lead([0,0,1,1,l/p],p,l).subs(p,2*l)==0
assert s.discriminant(2*p**2+15*p+42,p)==-111
assert min(4*r+4/r-2 for r in (s.Integer(-2),s.Integer(-1),-s.Rational(1,2)))==-12
a=s.symbols('a:5')
z=[p,p,p,-p,-p,-p]
t,h=s.symbols('t h')
third=s.expand(sum((i+t*j)**3 for i,j in zip(z,[*a,-sum(a)])))
assert all(third.coeff(t,j)==0 for j in (0,1))
E=10*n-6*A-4*b
g=7*n-3*(A+b)
assert s.expand(3*A+b+E-3*n-6-(g-6))==0
assert s.expand(12*b-15*A-4*E-(19*n-22*g+19*E/2))==0
assert s.expand(12*b-15*A-4*E-(57*A-60*g+38*E))==0
print('Cubic: pair, singleton, 3+1+1, 2+2+1, balanced variation and degrees OK')
def q(f,i,j):
    sq=lambda ids:sum((f[k]-f[m])**2 for k,m in combinations(ids,2))
    return (sq(range(5))-3*sq(sorted(set(range(5))-{i,j})))/6
assert not s.expand(q(a,0,1)-q(a,0,2)-(a[1]-a[2])*(a[1]+a[2]-a[3]-a[4]))
assert not s.expand(q(a,0,2)+q(a,1,3)-q(a,0,3)-q(a,1,2)-(a[0]-a[1])*(a[2]-a[3]))
x,v,w,z=s.symbols('x v w z')
f=[(x+v+w)/2,(x-v-w)/2,(-x+v-w)/2,(-x-v+w)/2,z]
for i,(i1,i2,i3) in enumerate(((1,1,1),(-1,-1,1),(-1,1,-1),(1,-1,-1))):
    assert not s.expand(q(f,4,i)-(2*z**2/3-(x*x+v*v+w*w)/6+i1*x*v+i2*x*w+i3*v*w))
G=s.expand(q(f,0,1)+q(f,2,3)+q(f,4,0))
assert s.Poly(G,x,v,w).terms() and all(sum(M)==2 for M,c in s.Poly(G,x,v,w).terms())
print('Complementary quadrics and four parity formulas OK')
U,V,H=t*t-h*h,2*h*t-h*h,t*t-t*h+h*h
R,T=U-2*V,U*U-2*V*V
F=[s.expand(f) for f in [T+H*R,T-H*R,2*U*R,2*V*R,s.S.Zero]]
assert s.gcd_list(F)==1 and len(set(F))==5
assert s.Matrix([[f.coeff(t,i).coeff(h,4-i) for i in range(5)] for f in F]).rank()==4
D=s.gcd_list([s.expand((x-y)*(x-z)*(y-z)) for x,y,z in combinations(F,3)])
assert abs(s.cancel(D/(R*h*(h-t)*t*(h-2*t)*(h+t)*(2*h-t))))==2
assert s.gcd(s.diff(D,t),s.diff(D,h)).is_number
assert s.discriminant(R,t)==12*h**2
print('Quartic: gcd 1, rank 4, ten products, gcd degree 8, eight simple real roots')
