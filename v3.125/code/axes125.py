"""Two additional equality cases on a cubic scale fiber. Needs cubics122.py."""
import limit
import sympy as sp
from sympy.polys.rings import ring
from cubics122 import u, v, x, y, p, q, a, b, h, F, G, J, r, relation


def scale_rows():
    # v3.120 (6)-(10). Work with independent endpoint symbols.
    Z, t, r, u, v, x, y, p, q = ring("t r u v x y p q", sp.ZZ)
    K = t-1
    a, b = r*u*p, 1-r*v*q
    A, B = t-a, t-b
    I = t*K + r*((1-t)*x+t*q)
    L = t*K + r*((1-t)*p+t*y)
    W, V = r*u**2*x-t, K+r*v**2*y
    columns = [(-(1-t)*r*u*x, (1-t)*b), (t*(a-1), t*r*v*y), (t*K, t*K)]
    D, E = [], []
    for N, O in columns:
        rho = (L*O*W+2*A*B*K*N) % I
        eta = (I*N*V-2*A*B*t*O) % L
        R = rho.compose(t, Z.zero).exquo(r*r*x)
        S = eta.compose(t, Z.one).exquo(r*r*y)
        D.append(q*R-rho.compose(t, Z.one).exquo(r*r))
        E.append(p*S-eta.compose(t, Z.zero).exquo(r*r))
    C = [2*(r*u*x+b), -2*(r*v*y+1-a), r*((1+u**2)*x-q)-2*b]
    assert all(f.degree(r) <= 1 and f.degree(t) <= 0 for row in (D,E,C) for f in row)
    return sp.Matrix([[f.as_expr() for f in row] for row in (D,E,C)])


U, V = sp.symbols("U V")
rows = scale_rows()
theta = h.coeff(r,1)*F - b.coeff(r,1)*G + a.coeff(r,1)*J


def check(w, sub, field):
    sub = {u:w, v:w, **sub}
    assert sp.expand(relation.xreplace(sub)) == 0
    H = sp.expand(rows.xreplace(sub).det())
    g = sp.expand(G.xreplace(sub))
    z = sp.expand(theta.xreplace(sub))
    assert sp.degree(H, r) <= 3 and sp.degree(z, r) == 2
    def poly(f):
        return sp.Poly(f, U, V, domain=field)
    f = poly(z.coeff(r,0))
    tests = [poly(z.coeff(r,i)) for i in (1,2)]
    tests.append(poly(H.coeff(r,1)*g.coeff(r,0)-H.coeff(r,0)*g.coeff(r,1)))
    a, b, c = [f.resultant(test) for test in tests]
    last = a.gcd(b).gcd(c).monic()
    assert last.as_expr() == sp.expand((V-1)**2)
    print("u = v =", w, "resultant degrees", (a.degree(),b.degree(),c.degree()),
          "monic gcd", sp.factor(last.as_expr()))


check(sp.Rational(1,2), {x:1,y:1,p:U,q:V}, sp.QQ)
check(sp.I, {x:U,y:V,p:1,q:1}, sp.QQ_I)
