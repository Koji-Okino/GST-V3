"""Interpolate the first row and check the two center congruences."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from sympy import Matrix, symbols, expand, cancel, degree, rem, invert, resultant, gcd, Poly
from itertools import combinations

a,b,c,r,t,x,y,k,j = symbols("a b c r t x y k j")
def v(s):
    return Matrix([int(h in s)-int('5' in s) for h in '1234'])
inv = Matrix.hstack(*map(v, ('1','12','15','14'))).inv()
z,o,u,l = inv*v('23')
inv = Matrix.diag(1,1,z/u,z/l)*inv
# Invert the indicator frame, fixing the fifth component to zero.
X0,Y0,Z0,W0 = symbols("X0 Y0 Z0 W0")
assert inv.inv()*Matrix([X0,Y0,Z0,W0]) == Matrix([X0+Y0-W0,Y0+Z0,Z0,Z0-W0])
for name,expected in {'13':(-3,-1,-1),'24':(-2,0,-1),'25':(-2,-1,0),
                      '34':(-1,-1,0),'35':(-1,0,-1)}.items():
    X,Y,U,V=inv*v(name)
    assert Y and (X/Y,U/Y,V/Y)==expected
assert expand(Matrix([[1,r],[c+r,c*r]]).det()+r**2)==0
assert rem((c+r)**2-c**2,r**2,r)==2*c*r
print('Row 1 record coordinates and double fixed point test verified.')

def bar(h):
    return h.subs(t,-t)
def coeff(h,n):
    return expand(h).coeff(t,n)
def residue(h,modulus):
    n,d=cancel(h).as_numer_denom()
    return rem(n*invert(d,modulus,t),modulus,t)
def f(h):
    return h.subs(t,x)
def norm(M,h):
    return resultant(M,h,t)

# General quartics in the normalized frame.
e1,e2,e3,f1,f2,f3=symbols('e1 e2 e3 f1 f2 f3')
E=t**4+e3*t**3+e2*t**2+e1*t+c
F=t**4+f3*t**3+f2*t**2+f1*t-c
p=cancel(-(F+bar(E))/t)
q=expand(t*p+2*F)
assert degree(p,t)==3 and degree(q,t)<=3
assert expand(t*bar(p)-bar(q)-2*E)==expand(t*p-q+2*F)==0
assert expand(t*bar(p)-E-bar(F))==0
Z=cancel((f(p)*q.subs(t,y)-f(q)*p.subs(t,y))/(x-y))
assert degree(Z,x)==degree(Z,y)==2
assert expand(Z.subs(y,-t)*(x+t)-bar(p)*(t*f(p)-f(q))+2*E*f(p))==0
assert expand(Z.subs(y,t)*(x-t)-p*(t*f(p)-f(q))-2*F*f(p))==0
print('Normalized cubic and both Bezoutian identities verified.')
# In affine parameter t, ell = J(t), m = -2 E(-t). At q = +/-t*p
# the homogeneous evaluations of the quartics reduce to p^4 times
# their respective values at +/-t, including repeated roots.
ell,mm = expand(t*p-q),expand(t*p+q)
assert expand(ell+2*F)==expand(mm+2*bar(E))==0
u0,v0=symbols("u0 v0")
for form,root in [(E,-t),(-2*F,t)]:
    homog=expand(sum(coeff(form,i)*u0**i*v0**(4-i) for i in range(5)))
    assert rem(homog,u0-root*v0,u0)==expand(v0**4*form.subs(t,root))
print('Inverse indicator frame and both quartic divisors in (40) verified.')

# Check the cubic coefficient functionals for all multiplicity patterns
# in two coprime monic quadratic factors. The coordinate swap is beta=-t,t.
for P in ((t-1)*(t-2),(t-1)**2):
    for R in ((t-4)*(t-5),(t-4)**2):
        for i in range(4):
            for m,other,sign in ((P,R,-1),(R,P,1)):
                z=other*residue(t**i/other,m)
                w=other.subs(t,-sign*t)
                h=w*residue((sign*t)**i/w,m.subs(t,sign*t))
                assert rem(h.subs(t,sign*t)-z,m,t)==0
                assert coeff(h,3)==sign*coeff(residue(t**i/bar(other),m),1)
        assert norm(P,bar(R))==norm(R,bar(P))!=0
print('Cubic coefficient functionals for four multiplicity patterns verified.')

P,Q,R,S,bP,bQ,bR,bS=symbols('P Q R S bP bQ bR bS')
cp=t*Q/(2*R*(bR*bS/t))
cr=t*S/(P*(-bP*bQ/t))
assert cancel((cp/R-k/bR)*2*R**2*bR*bS-(t**2*Q-2*k*R**2*bS))==0
assert cancel((cr/P+k/bP)*P**2*bP*bQ+(t**2*S-k*P**2*bQ))==0
PR,QS,PQ,RS,PS,RQ,P0,Q0,R0,S0=symbols('PR QS PQ RS PS RQ P0 Q0 R0 S0')
m1=4*k**2*PR**2*PS/(P0**2*PQ)
m2=k**2*PR**2*RQ/(R0**2*RS)
m3=4*j**2*QS**2*RQ/(Q0**2*PQ)
m4=j**2*QS**2*PS/(S0**2*RS)
assert cancel((m1*m3/(m2*m4)).subs(Q0,-R0*S0/P0)-16*RS**2/PQ**2)==0
print('Center congruences and the squared resultant ratio 16 verified.')

# The induced involution cannot preserve both quartic divisors.
from sympy import I
sigma,d,p,r=symbols('sigma d p r')
def reduces(h):
    return expand(h.subs(sigma,I))
assert reduces((1-d)-sigma*(1+d)).subs(d,-I)==0
assert reduces(1-b-2*sigma*(c-d)).subs({d:-I,b:I*c}).expand()==3-3*I*c
assert expand(b*(a+c)**2-a*(b+c)**2-(a-b)*(a*b-c*c))==0
assert expand((t**2+r*t+c)**3-(t**2-r*t+c)**3
              -2*r*t*(3*(t**2+c)**2+r**2*t**2))==0
P=t*t+p*t+1
R=t*t+r*t+I
assert rem(R-t*((1-I)*t+r-I*p),P,t)==0
assert rem(P-t*((1+I)*t+p+I*r),R,t)==0
r1=rem(((1-I)*t+r-I*p)**3,P,t)
r2=rem(((1+I)*t+p+I*r)**3,R,t)
assert expand(coeff(r1-r2,1)+2*(1+I)*(p*p+I*r*r))==0
assert norm(P,bar(P))==4*p*p and norm(R,bar(R))==4*I*r*r
print('The three factor patterns for two invariant quartics verified.')
