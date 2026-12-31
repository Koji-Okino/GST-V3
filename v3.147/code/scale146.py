"""Exact checks on length-two directions with K_0 = 0.

Uses the coefficient, determinant and row-space routines of v3.145.
Here t stands for xi, w for the ratio of the two direction multipliers.
"""
from unit145 import u, v, w, r, t, get, exact, minors, span


def coeff(poly, i):
    return get(poly, 3, i)


def det(mat):
    if len(mat) == 1:
        return mat[0][0]
    return sum((-1)**i * a * det([row[:i] + row[i+1:] for row in mat[1:]])
               for i, a in enumerate(mat[0]))


def primitive_equal(poly, expected):
    assert poly and expected
    assert exact(poly, expected).total_degree() == 0


x, p, y, q = 2*u-1, 1+u*u, (2*v-1)*w, (1+v*v)*w
ell = p+q-2*x-2*y
K = t-1
I = t*K+r*((1-t)*x+t*q)
L = t*K+r*((1-t)*p+t*y)
A, B = t-r*u*p, K+r*v*q
W, V = r*u**2*x-t, K+r*v**2*y
Pstar = exact(L**2*W+A**2*I*K, r*t)
Qstar = exact(I**2*V-B**2*L*t, r*K)
Dstar = Pstar-Qstar
a, b, c, d = [exact(poly.subs({'t': point}), r)
              for poly in (Dstar, Qstar) for point in (0, 1)]
j = get(Qstar, 4, 2)
h1 = exact(get(Dstar, 4, 2), r)
z = h1*(j+ell)-ell*(b-a)
G = a*z-r*h1**2*c
J = b*(z+ell*h1)-r*h1**2*d
assert G.degrees()[3] == J.degrees()[3] == 2
assert z.degrees()[3] == 1
assert all(e.degrees()[3] == 1 for e in (a,b,c,d))
for poly, reflected in ((a,b), (c,-d-b), (G,-J)):
    # Reflection without rescaling: swap u,v and divide by w,
    # then compensate by r -> rw and overall direction degree.
    weight = 2 if poly in (a,c) else 5
    expression = sum(coef*v**i*u**k*w**(weight+m-l)*r**m
                     for (i,k,l,m,n),coef in poly.terms())
    assert expression == reflected

phi = u*u-2*u+2
psi = u*u-u-1
chi = u*u-u+1
assert coeff(a,0) == phi*psi*chi
assert coeff(b,0) == w*w*(phi*psi*chi).compose(v,u,w,r,t)
H, P, Q = minors(u,v,p,q,x,y)
matrix = [[coeff(m,i) for i in range(1,5)] for m in (H,r*H,P,Q)]
U = exact(det(matrix), w**5)
assert U.degrees()[:3] == (50,50,13)
print("Reflection and affine expansions verified. Minor degrees 50 50 13.")

# a(0)=0. Reduce first, then divide by the indicated powers of w.
for f, power, rank in [(phi,21,None),(psi,18,30),(chi,1,56)]:
    k = f.compose(v,u,w,r,t)
    e1, e2 = [exact(coeff(G,i) % f, w**2) for i in (1,2)]
    m = U % f
    assert [g.degrees()[2] for g in (e1,e2,m)] == [2,3,13]
    def project(g):
        return (e1.resultant(g,2) % f).resultant(f,0)
    first, second = project(e2), project(m)
    primitive_equal(first.gcd(second), k**power)
    if rank is not None:
        assert span(f,k,[e1,e2,m],w*ell*h1,13) == rank
    print(f, "gcd power", power, "rank", rank if rank else "I=L")

# z(0)=0 and a(0) nonzero.
R = exact(coeff(a,1)*coeff(c,0)-coeff(a,0)*coeff(c,1), w*p*x**2)
E = exact(coeff(z,0),w)
F = exact(coeff(G,1),w)
assert R.degrees()[:3] == (4,3,0)
assert R.subs({'u':1}) == -2*(v*v-2*v+2)
def eliminate(g):
    return E.resultant(g,2).resultant(R,1)
first, second = eliminate(F), eliminate(U)
assert (first.degrees()[0], second.degrees()[0]) == (222,886)
primitive_equal(first.gcd(second), u**16*(u-1)**9*p**3*phi**15*psi**14)
print("Other resultants: 222 886. Gcd degree 89. At u=1, R=-2 phi(v).")
