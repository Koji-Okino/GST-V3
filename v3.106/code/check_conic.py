"""Exact determinant certificates for the real-ramification case of v3.105 (38)."""
import limit
from itertools import combinations, permutations, product
from math import prod
from sympy import ZZ
from sympy.polys.rings import ring

R, h, *X = ring("h x1 x2 x3 x4", ZZ)


def row(x):
    """Multiply the four free coefficients of f_x by 4(x-1)^2."""
    b, c = x-1, h-x
    return (4*b**2, b**2*(c**2+4*x*c)+8*b*x*c,
            b**2*x*c**2+4*b*x*c*(c+2*x), 4*x**3*c**2)


# Direct expansion and discriminant of 2(x-1)C_x.
x, t = X[:2]
a, b, c = 2*x*(h-x), (x-1)*(h-x), 2*(x-1)
f = (a*t**2+b*t+c)**2*(1+x*t)
coeff = [R.from_dict({e[:2]+(0,)+e[3:]:v for e,v in f.items() if e[2] == j})
         for j in range(6)]
assert sum(t**j*cj for j,cj in enumerate(coeff)) == f
assert row(x) == tuple(coeff[j] for j in (0, 2, 3, 5))
assert coeff[1] == h*coeff[0] and coeff[4] == coeff[5]
assert b**2-4*a*c == (x-1)*(x-h)*(x**2+(15-h)*x+h)

pairs = list(combinations(range(4), 2))
M = [row(x) for x in X]
det = sum((-1)**sum(p[i] > p[j] for i, j in pairs)
          * prod(M[i][p[i]] for i in range(4)) for p in permutations(range(4)))
V = prod(X[j]-X[i] for i, j in pairs)
D = det.exquo(16*V)
assert det == 16*V*D and D.degrees() == (4, 2, 2, 2, 2) and len(D) == 222
print("D: degrees", D.degrees(), "terms", len(D))
S, w, *Y = ring("w y1 y2 y3 y4", ZZ)


def cleared(H, v, pieces, mask):
    """Evaluate v^4 D prod(den_i^2) for h=H/v and x_i=num_i/den_i."""
    Q = {e: S(c) for e, c in D.items()}
    for i in range(3, -1, -1):
        num, den = pieces[i][mask[i]]
        powers = [den**2, num*den, num**2]
        table = {}
        for e, c in Q.items():
            table[e[:-1]] = table.get(e[:-1], S.zero) + c*powers[e[-1]]
        Q = table
    return sum(c*H**j*v**(4-j) for (j,), c in Q.items())


# h>25, v=1+w. Sort u_i=y_1+...+y_i, allowing ties across the two intervals.
v = 1+w
H = (v+4)*(1+4*v)
assert H-25*v == 4*w**2
assert (v+4)+v*(1+4*v) == H-15*v
pieces = []
for i in range(4):
    U = v+sum(Y[:i+1])
    pieces.append([(U+4, U), (H*U, v*(U+4))])
print("h > 25: mask (L lower, U upper), positive terms, pure w terms")
for mask in product(range(2), repeat=4):
    P = (1+Y[0])*cleared(H, v, pieces, mask)
    assert all(c > 0 for c in P.values()) and P.get((6,0,0,0,0), 0) > 0
    pure = [j for j, *e in P if not any(e)]
    print("".join("LU"[j] for j in mask), len(P), len(pure))

# h<=-3, V4=19+w. The two roots of x^2+(15-h)x+h are 1-V4 and 1-16/V4.
V4 = 19+w
H = (V4-16)*(1-V4)
phi = V4**2-20*V4+16
assert phi == w**2+18*w-3 == -H-3*V4
assert V4-16+V4*(1-V4) == H-15*V4
pieces = []
for y in Y:
    U = V4+y
    pieces.append([(U-16, U), (H*U, V4*(U-16))])
print("h <= -3: number on the negative interval, positive terms")
for count in range(5):
    mask = [1]*count+[0]*(4-count)
    sign = 1 if count in (0,4) else -1
    P = sign*cleared(H, V4, pieces, mask)
    if count in (1,3):
        for k in (0,2):
            group = S.from_dict({e:c for e,c in P.items() if e[1:] == (k,)*4})
            quotient = group.exquo(phi)
            assert group == phi*quotient
            P = P-group+quotient
    assert all(c > 0 for c in P.values()) and P.get((0,1,1,1,1), 0) > 0
    print(count, len(P))
print("Both determinant sign checks passed.")
