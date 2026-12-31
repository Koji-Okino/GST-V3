"""Disjoint pairs: two quartics, the cubic test and multiple-root identities."""

import limit
from itertools import combinations
from math import prod
import sympy as sp


def zero(*exprs):
    for expr in exprs:
        assert sp.cancel(expr) == 0, expr


def elementary(values, k):
    return sum(prod(I) for I in combinations(values, k))


# Work with three independent nonzero slopes. The fourth gives product one.
l1, l2, l3 = sp.symbols("l1 l2 l3", nonzero=True)
slopes = (l1, l2, l3, 1 / (l1 * l2 * l3))
e1, e2, e3 = (elementary(slopes, k) for k in (1, 2, 3))
aux = [(l1 * l + 1 / (l1 * l) - 2) / 4 for l in slopes[1:]]
S1, S2, S3 = (elementary(aux, k) for k in (1, 2, 3))
zero(
    4 * S1 - e2 + 6,
    16 * S2 - e1 * e3 + 4 * e2 - 8,
    64 * S3 - (e1 - e3)**2,
    64 * prod(1 + v for v in aux) - (e1 + e3)**2,
)
# The three differences give disc(cubic) = disc(quartic) / 4096.
for i, j in combinations(range(3), 2):
    k = 3 - i - j
    zero(4 * (aux[i] - aux[j]) - (slopes[i+1] - slopes[j+1]) * (l1 - slopes[k+1]))
print("Unit-product slopes, three cubic coefficients and discriminant identity verified.")

b, c, h, t = sp.symbols("b c h t")
M = b**2 + b*c + c**2 + 1 - h
lower = (b**2 + c**2)/2 - b*c/4 - 1
U, R = 1 + b*t, c*t + t**2
L = U**2 + U*R + R**2 - h*t**2
W = (2*L + (U + 2*R)*(2*U + R))/4
m1, m3 = 2*b + c, b + 2*c
n1, n3 = 2*b + 7*c/4, 2*c + 7*b/4
zero(
    L - (1 + m1*t + M*t**2 + m3*t**3 + t**4),
    W - (U**2 + 7*U*R/4 + R**2 - h*t**2/2),
    W - (1 + n1*t + (b**2 + 7*b*c/4 + c**2 + sp.Rational(7, 4) - h/2)*t**2
         + n3*t**3 + t**4),
    4*(h - lower) - (m1*m3 - 4*M + 8),
    (m1 - m3)**2 - (b - c)**2,
    16*lower - 3*b**2 - (m3**2 - 16 + 4*(b - c)**2),
    16*lower - 3*c**2 - (m1**2 - 16 + 4*(b - c)**2),
    4*(n1 + n3) - 15*(b + c),
)
for form in (L, W):
    zero(t**4 * form.subs(t, 1/t) - form.xreplace({b: c, c: b}))

# AM-GM for the three auxiliary roots and their pair products. With
# d = |b-c|^(2/3), S3 = d^3/64. Equality at positive S3 forces equal
# auxiliary roots, hence a triple slope by the differences above.
d = sp.Symbol("d", positive=True)
zero(12*(d/4) - 3*d, 12*(d/4)**2 - 3*d**2/4)
i, j, k = sp.symbols("i j k")
zero(
    (i+j+k)**2 - 3*(i*j+j*k+k*i) - ((i-j)**2+(j-k)**2+(k-i)**2)/2,
    (i*j+j*k+k*i)**2 - 3*(i+j+k)*i*j*k
    - ((i*j-j*k)**2+(j*k-k*i)**2+(k*i-i*j)**2)/2,
)
print("Disjoint L and W coefficients, lower-bound comparisons and equality identities verified.")

# Take the fifth value to be zero. These symbols refer to values of the
# original forms, not to coordinates on the conic used elsewhere.
x, y, z, w = sp.symbols("x y z w")
P, D, u, v = x+y, z+w, x-y, z-w
q = (3*P**2 - 4*P*D + 5*u**2 - 4*v**2)/12
r = (3*D**2 - 4*P*D + 5*v**2 - 4*u**2)/12
V0 = (x-z)*(x-w)*(y-z)*(y-w)
Cx, Cy, Cz, Cw = x-z-w, y-z-w, x+y-z, x+y-w
W0 = Cx*Cy*Cz*Cw/4
zero(
    4*W0 - 2*V0 - (q + 2*r)*(2*q + r),
    64*W0 - ((2*P-D)**2 - v**2)*((P-2*D)**2 - u**2),
)
assert all(sp.linear_eq_to_matrix(triple, (x,y,z,w))[0].rank() == 3
           for triple in combinations((x-z,x-w,y-z,y-w), 3))
mixed, same = {x: z+w, y: -w}, {x: z+w, y: z+w}
zero(
    Cx.subs(mixed), Cz.subs(mixed), (q+r).subs(mixed) - 2*w**2/3,
    Cx.subs(same), Cy.subs(same), (5*q+4*r).subs(same),
)

a, p = sp.symbols("a p", positive=True)
eta = (p + a**2/p)/a
double = (1/a, 1/a, p, a**2/p)
E1, E3 = elementary(double, 1), elementary(double, 3)
X, Y = b - 1/a, c - a
zero(
    E1 + E3 - (2 + eta)*(a + 1/a),
    eta - 2 - (p-a)**2/(p*a),
    W.subs(t, -a)/a**2 - (X**2 + 7*X*Y/4 + Y**2 - h/2),
    (U+R).subs(t,-a) + a*(X+Y),
)
# Differentiate with b,c,h fixed before imposing 5X+4Y=0.
derivative = sp.diff(W.subs(t, -a)/a**2, a)
zero(
    derivative.subs(c, a-5*X/4) - 3*X*(4*a**2-1)/(16*a**2),
    (5*X+4*Y).subs(a,sp.Rational(1,2)) - (2*m1 + m3 - 12),
)
print("W plane product, both collision types, reciprocal slopes and derivative verified.")

# For a double root of L solve 2b+c=E1, b+2c=E3. The formulas cover
# a repeated complementary root by taking p=a.
b0, c0 = (2*E1-E3)/3, (2*E3-E1)/3
X0, Y0 = b0 - 1/a, c0 - a
triple, opposite = {y:x, z:x}, {z:x, w:y}
zero(
    3*X0 - (eta-1)*(2*a-1/a),
    3*Y0 - (eta-1)*(2/a-a),
    X0 - Y0 - (eta-1)*(a-1/a),
    2*X0 + Y0 - (eta-1)*a,
    X0 + 2*Y0 - (eta-1)/a,
    q.subs(triple) + w**2/3,
    (2*q+r).subs(triple) + x*w,
    (q+2*r).subs(triple) + w*(2*x-w),
    q.subs(opposite) + x*y/3,
    r.subs(opposite) + x*y/3,
)
# Two distinct double roots require the shared-vertex case at each:
# opposite edges twice would give two real residual zeros of P-D.
d0 = 2*(a + 1/a)/3
zero(
    b0.subs(p,a) - d0, c0.subs(p,a) - d0,
    L.subs({b:d0, c:d0, h:3*d0**2/4-1}) - ((1+a*t)*(1+t/a))**2,
    d0 - sp.sqrt(2) - 2*(a-sp.sqrt(2))*(a-1/sp.sqrt(2))/(3*a),
)
print("L collision formulas, reciprocal double roots and the endpoint sqrt(2) verified.")
