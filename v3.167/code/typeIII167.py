"""Degree 20, residual pattern III. Exact square and residue tests."""
import limit
from functools import reduce
from math import prod
import sympy as S

a, b, t, s = S.symbols("a b t s")


def test(f):
    """For coefficients in descending order, return the square obstructions.

    If f_0 is nonzero, the square root of the reversed polynomial divided
    by f_0 starts with 1. Multiply coefficient j by 2*4**(j-1)*f_0**j.
    """
    m = (len(f)-1)//2
    assert len(f) == 2*m+1
    z = [None]
    for k in range(1, 2*m+1):
        z.append(4**(k-1)*f[0]**(k-1)*f[k] -
                 sum(z[j]*z[k-j] for j in range(1,k) if j<=m and k-j<=m))
    return z[m+1:]


def data(a,b,x):
    Q = t**2 + a*x*t + b*x**2
    return Q, (t-x)*Q, 28*Q-(t-x)*Q.diff(t)


def bracket(R,B,r,h):
    """Numerator after clearing 27 R^2 r^2 in the differential test."""
    return (3*(B*R*(h.diff(t)*r-h*r.diff(t))-h*r*(B.diff(t)*R-B*R.diff(t))) +
            2*B*h*(h*R-B*r))


# P4 = 0, P5 = infinity. Normalize P_i to 1, i = 2 or 3.
Q,R,B = data(a,b,1)
f = S.Poly(bracket(t, S.Integer(26), R, B)/26, t)
assert f.degree()==4 and S.expand(f.LC()-49*(a+28))==0
g,h = test(f.all_coeffs())
L = 729*a**2+4126*a-11119
M = 1296*a**2+17629*a+4624
# For each factor of the resultant, reduce a necessary vanishing
# polynomial, or its indicated power, modulo the two tests and the factor.
rows = [(a+2,6,(b-1)**2),
        (a+28,8,f.LC()),
        (4*a**2+37*a+16,1,a**2-4*b),
        (9*a**2+85*a+85,2,Q.subs(t,1)),
        (L,1,b-1), (M,1,61*a+16*b+16)]
res = S.Poly(S.resultant(g,h,b),a)
assert not res.is_zero and res.monic()==S.Poly(prod(p**m for p,m,v in rows),a).monic()
for p,m,v in rows:
    assert S.groebner([p,g,h],b,a,domain=S.QQ).reduce(v)[1]==0
print("Pattern III: quartic square tests give two quadratic parameter equations.")

# Check all ordered pairs in the compositum of the two quadratic fields.
D = S.sqrt(63070)
E = S.sqrt(39697)
assert all(S.sqrt(j).is_rational is False for j in (63070,39697,63070*39697))
A = [(-2063+14*d*D)/729 for d in (-1,1)]
C = [(-17629+85*d*E)/2592 for d in (-1,1)]
assert all(S.expand(L.subs(a,i))==0 for i in A)
assert all(S.expand(M.subs(a,i))==0 for i in C)
choices = [(i,1) for i in A]+[(i,-(61*i+16)/16) for i in C]
z = (796307+3995*E)/23232
K = S.QQ.algebraic_field(D,E)
previous = (t,s)
ring,t,s = S.ring("t,s",K)
pairs = [tuple(K.from_sympy(S.sympify(v)) for v in p) for p in choices]
for i in range(4):
    for j in range(4):
        Q,R,B = data(*pairs[i],1)
        q,r,H = data(*pairs[j],s)
        F = bracket(R,B,r,H)
        assert F.degree(t)==8
        obs = test([F.coeff_wrt(t,k).drop(t) for k in range(8,-1,-1)])
        common = reduce(lambda x,y:x.gcd(y),obs).monic()
        expected = s
        if i==j:
            expected *= (s-1)**5
        if {i,j}=={2,3}:
            root = z if i==2 else z.xreplace({E:-E})
            expected *= s-K.from_sympy(root)
        assert common==expected.drop(t)
t,s = previous
print("Octic gcds verified over a biquadratic field for all 16 ordered pairs.")
print("The only admissible scale left up to conjugacy is (796307+3995*sqrt(39697))/23232.")

# P1=t^2+v*t+w and the singleton term of 3*T_1j is (-30*t+h)/P1.
# Reduce the four columns (h,v,w,1) separately in the quadratic field.
K = S.QQ.algebraic_field(E)
Q = data(*choices[2],1)[0]
q = data(*choices[3],z)[0]
def conditions(Q,q,x):
    p = S.Poly(Q,t,domain=K)
    T = q*(t-x)
    H = q.diff(t)*(t-x)+28*q
    cols = [T,t*H,H,t*t*H-30*t*T]
    r = [S.Poly(S.expand(v),t,domain=K).rem(p) for v in cols]
    return [[v.rep.nth(i) for v in r] for i in (0,1)]

matrix = conditions(Q,q,1)+conditions(q,Q,z)
det = S.polys.matrices.DomainMatrix(matrix,(4,4),K).det()
assert det != K.zero
print("The last four linear equations have augmented rank four. Pattern III excluded.")
