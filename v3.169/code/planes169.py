"""Two quadratic ratios in the disjoint profile, in the two-mark normalization."""
import limit
import sympy as sp


def zero(*args):
    for expr in args:
        assert not sp.expand(expr), expr


x, y, z, w, b, c, h, t = sp.symbols("x y z w b c h t")
P, D, u, v = x+y, z+w, x-y, z-w
E, M = P-D, P+D
U = (3*P**2-4*P*D+5*u**2-4*v**2)/12
R = (3*D**2-4*P*D+5*v**2-4*u**2)/12
g, f = 3*(x-D)*(y-D), 3*(P-z)*(P-w)
X, Y = (x-z)*(x-w), (y-z)*(y-w)
Z, W = (x-z)*(y-z), (x-w)*(y-w)
zero(
    X*Y-Z*W,
    X-Y-E*u, W-Z-E*v,
    g-6*(X+Y)+9*U, f-6*(Z+W)+9*R,
    g-3*E**2+E*M+5*U+4*R,
    f-3*E**2-E*M+4*U+5*R,
    6*E**2-f-g-9*(U+R), 2*E*M-f+g+U-R,
)
# Work with the common factor T cleared. Check the subtraction in (70)
# and all four reconstructed entries after clearing Delta and E.
Delta = f+g+9*(U+R)
m_num, u_num, v_num = 3*(f-g-U+R), 6*(X-Y), 6*(W-Z)
zero(
    f-g-3*E*M-3*(z*w-x*y), U-R-E*M-3*(z*w-x*y),
    E*(m_num+Delta+2*u_num)-4*x*Delta,
    E*(m_num+Delta-2*u_num)-4*y*Delta,
    E*(m_num-Delta+2*v_num)-4*z*Delta,
    E*(m_num-Delta-2*v_num)-4*w*Delta,
)
for var, value, A, B, Q, S in (
    (x, D, X, Y, U, R), (y, D, Y, X, U, R),
    (z, P, Z, W, R, U), (w, P, W, Z, R, U),
):
    zero((2*A+Q+2*S).subs(var, value), (B-2*Q-S).subs(var, value))
zero(*[(3*A-U+R).subs(y, D-x) for A in (X, Y, -Z, -W)])
print("D: the four plane evaluations, the middle value and recovery identities hold.")

# Opposite collision with x=z, y=w. Use the quotient before differentiating
# at a simple zero of x-z. The common factor 1/T is a unit there.
zero(((x-w)+(y-z)).subs({x:z, y:w}))
U, R = 1+b*t, c*t+t**2
L = U**2+U*R+R**2-h*t**2
S = (U-R)**2-9*L
assert sp.LC(sp.Poly(S, t)) == -8
zero(L.subs({c:b,h:3*(b-1)**2})-(t+1)**2*(t**2+(3*b-2)*t+1))
a, X, Y = sp.symbols("a X Y")
zero(sp.cancel(sp.diff(L, t).subs(t,-a).subs(
    {b:1/a-X, c:a-Y, h:X**2+X*Y+Y**2}).subs(Y,X)
    -3*X*(1-a*a)))
print("D: opposite collision and exceptional parameters verified.")

# Exclude the opposite collision. r>1, k>0 and p>0.
from flint import fmpz_mpoly_ctx

r, k, p, d = sp.symbols("r k p d")
b = (r+1/r+2)/3
D = 2*r*k**2
S = 1+D**2-3*(b-1)*D/2
H0 = S + S/D**2 - 15*b/4
U = 1+b*t
R = b*t+t**2
W = U**2+7*U*R/4+R**2-3*(b-1)**2*t**2/2
l, m = (1+t)*(1+t/r), (1+t)*(1+r*t)
zero(W.subs(t, -1) - 9*(b-1)**2/4, t**4*W.subs(t,1/t)-W)
q = p/k**2
e = 1+q-(1-a+p)/k
f = 1+q/r-(1-d+r*p)/(r*k)
A, B = 1+a*t+p*t**2, 1+d*t+r*p*t**2
C, F = 1+e*t+q*t**2, 1+f*t+q/r*t**2
zero((A-k*C).subs(t,-1), (B-r*k*F).subs(t,-1))
V = sp.Poly(sp.expand(2*l*B**2+2*m*A**2-3*U*A*B-(1+S*t+D**2*t**2)*C*F),t)
T = (4*k**5*r**3-k**3*r**3+k**3*r**2-k**3*r+k**2*r**2+k**2*r
     - k*r**2-k*r-k-r-1)
zero(V.nth(0), V.nth(6),
     V.nth(1)-(a+d-e-f-S+3*b),
     V.nth(5)/(4*r*p)-(a+d/r-k**2*(e+r*f)-p*(3*b-S+H0)),
     k*r*(k*V.nth(1)+V.nth(5)/(4*r*p)+p*H0)-(p-k)*T)
print("D: reciprocal factors and the linear combination for the leading coefficient hold.")

context = fmpz_mpoly_ctx.get(("k","r","a"))
K, R, A = context.gens()


def numerator(expr):
    num, den = sp.cancel(expr).as_numer_denom()
    # Only units r, k and, after solving V_1, kr-1 occur.
    for factor, exponent in sp.factor_list(den)[1]:
        assert factor in (k, r, k*r-1)
    poly = sp.Poly(num, k, r, a, domain=sp.ZZ)
    return context.from_dict({m: int(c) for m, c in poly.terms()})


def proportional(P, Q):
    assert P and Q and P*Q.leading_coefficient() == Q*P.leading_coefficient()


H = numerator(H0)
Z = 4*R**2+11*R+12
proportional(H.resultant(numerator(T),"k"), R**19*(R+1)**4*(R-1)**6)
proportional(H.resultant(K*R-1,"k"), R**4*(R-1)*Z)
linear = V.nth(1).subs(p,k)
zero(sp.diff(linear,d) - (k*r-1)/(k*r))
d0 = -linear.subs(d,0)*k*r/(k*r-1)
J2,J4 = (numerator(V.nth(i).subs(p,k).subs(d,d0)) for i in (2,4))
assert J2.degrees() == (12,7,2) and J4.degrees() == (12,6,2)
final = H.resultant(J2.resultant(J4,"a"),"k")
Q, rem = divmod(final, R**131*(1+R)**16*(R-1)**28*Z**4)
assert not rem and Q.degrees() == (0,18,0)
Q = Q.primitive()[1]
if Q.leading_coefficient() < 0:
    Q = -Q
shifted = Q.compose(K, 1+R, A)
assert len(shifted) == 19 and all(v>0 for v in shifted.coeffs())
print("D: the three resultants exclude r>1. Coefficients of the shifted primitive factor:")
print(*(shifted[(0,j,0)] for j in range(18,-1,-1)))
