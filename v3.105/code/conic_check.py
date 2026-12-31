"""Check the identities for the ramification divisor, over Q and Q(i)."""
import limit
import sympy as sp

def same(a,b=0):
    assert sp.cancel(a-b)==0

p,s,z,x,t,y,h,a,b,u,d=sp.symbols("p s z x t y h a b u d",real=True)
# Two distinct roots, invariant of the coefficient conic.
D=sp.hessian(s*s-4*p*z,(p,s,z))/2
B=sp.hessian((a*p-2*s)*(b*z-2*s)-p*z,(p,s,z))/2
L=sp.eye(3)*x-D.inv()*B
v=(1-a*b)/4
same(L.det(),(x-v)*(x**2-(4+v)*x+1))
sigma=1+4*v+v*v
tr=4+2*v
Delta=tr**2-4*sigma
same(Delta,12)
same(3*(tr*Delta-24*v)**2,4*Delta**3)
print("Distinct roots: characteristic polynomial and sextic invariant verified.")

# Coincident ramification roots.
C=1+s*t+(3*s**2+b)*t**2/2
same(sp.diff(C**2*(1-2*s*t),s),-(b+15*s**2)*t**3*C)
for k in range(3):
    w=(s+a)**k*(b-s)**(2-k)
    E=sp.integrate(s**2*w,(s,-a,b))/sp.integrate(w,(s,-a,b))
    if k==0:same(E,3*a*a/8+(2*b-3*a)**2/40)
    if k==1:same(E,(a+b)**2/20+(a-b)**2/4)
    if k==2:same(E,3*b*b/8+(2*a-3*b)**2/40)
print("Double root: derivative and three weighted moments verified.")

# Distinct real roots with normalized coefficients h,1.
C=1+(h-x)*t/2+x*(h-x)*t**2/(x-1)
H=3*x**2-(h+5)*x+3*h
same(sp.diff(C**2*(1+x*t),x),-t**2*C*(x+1+2*x*t)*H/(2*(x-1)**2))
same(sp.discriminant(C,t),(x-h)*(x*x+(15-h)*x+h)/(4*(x-1)))
for P in ((x+1)*(x-1),(4*x+(h-x)*(x+1))*(x-1),x*x*(h-x)):
    g=sp.expand(P.subs(x,1+y))
    same(3*g.coeff(y,0)-(h-1)*g.coeff(y,1)+2*(h-1)*g.coeff(y,2))
print("Real roots: derivative, discriminant and three cubic constraints verified.")

# Nonreal conjugate roots. y parametrizes the unit circle.
N=y+sp.I
D=y-sp.I
C=D*(h*N-D)+(h*D-N)*(h*N-D)*t/2+N*(h*D-N)*t**2
f=sp.expand((D+N*t)*C**2)
m=(h+1)*(h+5)
k=(h-5)*(h-1)
n=(h-5)*(h+3)
e=(h-3)*(h+1)
r=(h-3)*(h+5)
a=(h+1)**2
b=(h-1)**2
A=a+k*y*y
B=y*(m+n*y*y)
C=y*y*(r+k*y*y)
E=y**3*(m+b*y*y)
P=sp.Matrix([[0,1,0,1],[-1,0,-1,0],[0,a/4,0,(a+4)/4],[-(b+4)/4,0,-b/4,0]])
same(P.det(),-1)
v0,v2=f.coeff(t,0),f.coeff(t,2)
for row in sp.Matrix([sp.re(v0),sp.im(v0),sp.re(v2),sp.im(v2)])-P*sp.Matrix([A,B,C,E]):
    same(row)
L=[A,B+d*E,C,E]
M=m+k*u
P2=a+n*u+3*d*u*(a+b*u)
P3=e+n*u-3*d*u*(e+b*u)
for j,form in enumerate((M*P2,2*M**2*P3,12*M**3*(e+(h-1)*(h+3)*u)),2):
    same(sp.wronskian(L[:j],y),form.subs(u,y*y))
R=-r/n
d0=-n**2/(12*h*r)
same(P2.subs({d:d0,u:R}))
same(sp.discriminant(P3.subs({d:d0,u:R*z}),z),
     (h-3)**2*(h**3-13*h**2-5*h+25)*(h**3+3*h**2-5*h+9)/(16*h**2))
print("Conjugate roots: basis, Wronskians, endpoint and discriminant verified.")

# Exact interval checks for (38)--(49). After substitution the variables
# in positive_coefficients range independently over nonnegative reals.
def positive_coefficients(expr, *variables):
    numerator, denominator = sp.cancel(expr).as_numer_denom()
    for part in (numerator, denominator):
        poly = sp.Poly(part, *variables, domain=sp.QQ)
        assert poly.TC() > 0 and all(c >= 0 for c in poly.coeffs())

disc38 = sp.discriminant(x**2+(15-h)*x+h, x)
disc39 = sp.discriminant(H, x)
same(disc38, (h-9)*(h-25))
same(disc39, (h-1)*(h-25))
# Put h=9+16z/(1+z) and handle the missing endpoint separately.
h_real = 9+16*z/(1+z)
same(disc38.subs(h,h_real), -256*z/(1+z)**2)
positive_coefficients(-disc39.subs(h,h_real), z)
assert disc38.subs(h,25) == disc39.subs(h,25) == 0
# At h=5 (42) is a positive constant, and its homogenization vanishes at infinity.
same((n*u+r).subs(h,5), 20)
for term in (a+k*u, M, P2, P3, e+(h-1)*(h+3)*u):
    positive_coefficients(term.subs({h:5+z, d:0}), z, u)
# For 3<h<5 write h=3+2z/(1+z) with z>0.
h_mid = 3+2*z/(1+z)
same(m-a, 4*(h+1))
same(a+k*R, 4*(h**2+6*h-3)/(h+3))
same(sp.diff(P2,u), n+3*d*(a+2*b*u))
for expr in (-n, -k, r/z, e/z, a+k*R, -sp.diff(P2,u).subs(d,d0)*z):
    positive_coefficients(expr.subs(h,h_mid), z, u)
pos_cubic = h**3+3*h**2-5*h+9
neg_cubic = h**3-13*h**2-5*h+25
same(pos_cubic.subs(h,3+z),z**3+12*z**2+40*z+48)
positive_coefficients(pos_cubic.subs(h,3+z),z)
positive_coefficients(-neg_cubic.subs(h,h_mid),z)
print("Interval signs verified by exact coefficient tests, including h = 5, 9 and 25.")
