"""Exact symbolic checks in Section 4. Pole estimates and ramification are proved in the text."""
import limit
from itertools import combinations, combinations_with_replacement
from math import prod
import sympy as s


def zero(*expressions):
    for expr in expressions:
        assert s.cancel(expr)==0, expr


n,A,b=s.symbols("n A b")
E=10*n-6*A-4*b
d=A+b
g=7*n-3*d
zero(g-2*n+b-E/2, 3*A+2*b+E-4*n-(n+E/2),
     d-(2*n+E/2-2)-(A+2-g),3*A+b+2*E-3*n-6-(g+E-6))
for size in (1,2):
    for S in combinations(range(5),size):
        v=[int(i in S) for i in range(5)]
        same=[sum(v[i]==v[j] for j in range(5) if i!=j) for i in range(5)]
        assert sum(same)==(12 if size==1 else 8)
        assert all(4-size-same[i]>=v[i] for i in range(5))

# Clear the Vandermonde determinant from the five interpolation identities.
x=s.symbols("x0:5")
# The minors of the Vandermonde are cofactors in the last column.
for k in range(5):
    B=s.Matrix([[y**j for j in (0,1,2,3,k)] for y in x])
    if k<4:
        assert B[:,k]==B[:,4]
    else:
        assert s.expand(B.det(method="domain-ge")-prod(x[j]-x[i] for i,j in combinations(range(5),2)))==0
print("Incidences, Vandermonde and bundle degrees verified.")

# Cubic equation and affine changes, including derivatives of the frame.
a,b,c,u,dc,du=s.symbols("a b c u dc du")
l,m,dl,dm,y=s.symbols("l m dl dm y")
def I(a,b,c,u,dc,du):
    return 27*u**2*a-9*u*b*c+2*c**3+9*(u*dc-c*du)
f=(y-m)/l
poly=s.Poly(dl*f+l*(a+b*f+c*f**2+u*f**3)+dm,y)
U,C,B,A=poly.all_coeffs()
def deriv(f):
    return sum(s.diff(f,i)*di for i,di in [(u,du),(c,dc),(l,dl),(m,dm)])
zero(l**2*U-u, y+C/(3*U)-l*(f+c/(3*u)),
     l**3*I(A,B,C,U,deriv(C),deriv(U))-I(a,b,c,u,dc,du))
# l here is dt/ds, dl its derivative with respect to s.
zero(I(l*a,l*b,l*c,l*u,l**2*dc+dl*c,l**2*du+dl*u)-l**3*I(a,b,c,u,dc,du))
h=c/(3*u)
shift=s.Poly(a+b*(y-h)+c*(y-h)**2+u*(y-h)**3+deriv(h),y)
zero(shift.nth(2),shift.nth(3)-u,27*u**2*shift.nth(0)-I(a,b,c,u,dc,du))
print("Cubic shift, affine changes and reparametrization verified.")

# Possible multiplicities of equal values at a point. Primitivity
# excludes the one-block case. This finite check concerns partitions
# only. The proof for arbitrary local orders is given in Section 4.
def partitions(N,blocks):
    return {tuple(reversed(v)) for v in combinations_with_replacement(
            range(1,N+1),blocks) if sum(v)==N}

def internal_edges(part):
    return sum(v*(v-1)//2 for v in part)

assert partitions(5,5) == {(1,1,1,1,1)}
assert partitions(5,4) == {(2,1,1,1)}
assert partitions(5,3) == {(3,1,1),(2,2,1)}
assert partitions(5,2) == {(4,1),(3,2)}
assert min(map(internal_edges,partitions(5,3))) == 2
assert partitions(4,2) == {(3,1),(2,2)}
assert min(map(internal_edges,partitions(4,2))) == 2
print("Six block patterns and the two leading-value partitions of four verified.")

# Normalization to two fixed solutions 0 and 1.
t,m,p,q,k,L=s.symbols("t m p q k L")
delta=p*t+q*t**2
zero((b*y-(u+b)*y**2+u*y**3)-y*(y-1)*(u*y-b))
zero((-b*h+2*u*h**3-u*h*(h+1)*(2*h+1)).subs(b,-u-3*u*h))
zero(u*(delta-s.S.Half)*(delta+s.S.Half)*(2*delta)+u*delta/2-2*u*delta**3)
const=s.expand(s.diff(delta,t)-(2*m/t+k)*delta/2+2*(2*m/t+k)*delta**3).coeff(t,0)
zero(const-(1-m)*p)
res=I(0,L,-2*L-k,L+k,2*L+k,-L-k)
zero(res-(L-k)*(L+2*k)*(2*L+k))
# For the pole allowance m+2e=3 with e>0 the only possibility is m=e=1.
# m,e are positive, so both must be 1. Then k+3l=5.
assert [(m0,e0) for m0 in (1,2,3) for e0 in (1,2,3) if m0+2*e0<=3]==[(1,1)]
assert [(i,j) for i in range(1,6) for j in range(1,6)
        if i+3*j==5 and min(i,j)==1]==[(2,1)]
assert res.subs({k:2,L:1})==-20
print("Local logarithmic identity, cancellation and unique excess type (2,1) verified.")

v,r,z=s.symbols("v r z")
zero(-2*(u*y**3+v*y)/y**3+2*u+2*v/y**2,
     (-2*u-2*v*r)/z-r*(-2*v*z)/z**2+2*u/z)
print("Reciprocal-square derivatives verified.")
