"""Exact elimination for the all-even parameters, over Q unless specified."""
import limit
from math import prod

import flint as fl
import sympy as sp

R = fl.fmpq_mpoly_ctx.get(('r', 'k', 'l', 'x'))
r, k, l, x = R.gens()
one = R.constant(1)
A, B = r*r-1, r*r-6*r+1
base = r*A*B*(r-3)*(3*r-1)


def coef(f, i, j):
    return R.from_dict({m[:i]+(0,)+m[i+1:]: v for m, v in f.terms() if m[i] == j})


def sat(f, w):
    assert f and w
    while True:
        g = f.gcd(w)
        if g.is_constant():
            return f
        f = f/g


def det(p, q):
    return p.derivative('x')*q.subs({'x':0}) - q.derivative('x')*p.subs({'x':0})


def model(same):
    y, z = (1, r) if same else (1-3*r, 3-r)
    a, b = l*y-r*z, y+k*z
    c, d = k*y-r*z, y+l*z
    f = [a-l*b*x, r*l*(1+r*k)*x-(1+r*l), r*d+l*c*x]
    g = [k*a+r*b*x, r*k*(1+r*l)-(1+r*k)*x, c*x-k*d]
    for p, q, u, v in zip(f, g, [k, -r*k, -k], [1, 1, r]):
        assert (v*q-u*p).subs({'x':0}) == 0
    for p, q, u, v in zip(f, g, [-y, 1, -z], [z, 1, y]):
        assert (v*q-u*p).subs({'x':1}) == 0
    for p, q, u, v in zip(f, g, [-r, -1, 1], [l, r*l, l]):
        assert (v*q-u*p).derivative('x') == 0
    X = [f[i-2]*g[i-1]-g[i-2]*f[i-1] for i in range(3)]
    U = prod(X)
    E = 2*A*sum(X[i]**2*f[i]*g[i] for i in range(3))+B*U
    P = B*E+A*A*U
    J = (P**2-64*A**3*E*prod(f+g))/(x**2*(x-1)**2)
    assert J.degrees()[3] == 6
    return f, g, X, P, J


def interval_sign(f, interval):
    lo, hi = interval
    a = b = sp.Integer(0)
    for (m, j, n, e), v in f.terms():
        assert j == n == e == 0
        w = sp.Rational(str(v))
        a += w*(lo if w > 0 else hi)**m
        b += w*(hi if w > 0 else lo)**m
    assert a*b > 0
    return 1 if a > 0 else -1


def pseudo(f, g):
    m = g.degrees()[1]
    assert m >= 0
    while f.degrees()[1] >= m:
        n = f.degrees()[1]
        f = coef(g, 1, m)*f - coef(f, 1, n)*k**(n-m)*g
    return f


def gcdmod(a, b, p):
    a, b = a % p, b % p
    while b:
        a, b = b, pseudo(a, b) % p
    return a


def reciprocal(same, X, J):
    X = [p.compose(r,k,k,x) for p in X]
    J = J.compose(r,k,k,x)
    w = base*prod(p.discriminant('x')*p.resultant(X[i-1], 'x')
                  for i, p in enumerate(X))
    h = [coef(J, 3, i) for i in range(7)]
    assert h == h[::-1]
    a, b, c = h[6], h[5], h[4]-3*h[6]
    cases = []
    for t in (2, -2):
        F0 = J.subs({'x':t//2})
        G0 = (b+t*a)**2-4*a*(c+t*b+t*t*a)
        # Remove every power of every excluded factor from BOTH equations.
        F, G = sat(F0, w), sat(G0, w)
        if not same and t == 2:
            orders = [min(e[1] for e, _ in v.terms()) for v in (F0, G0, w)]
            assert orders == [2, 6, 6]
            assert F.subs({'k':0}).gcd(G.subs({'k':0})).is_constant()
            print("Case II, t=2: k-orders 2, 6, 6. Reduced equations coprime at k=0.")
        for p, _ in F.factor()[1]:
            res = sat(p.resultant(G, 'k'), base)
            for u, _ in res.factor()[1]:
                y = sp.Symbol('r')
                pol = sp.Poly(str(u).replace('^','**'), y)
                for (lo, hi), _ in pol.intervals(eps=sp.Rational(1,10**300)):
                    left, right = (1, 3) if same else (0, 1)
                    if hi <= left or right <= lo:
                        continue
                    assert left < lo <= hi < right and not same
                    v = gcdmod(p, G, u)
                    assert v.degrees()[1] == 1
                    m, n = -coef(v, 1, 0), coef(v, 1, 1)
                    if interval_sign((m*n) % u, (lo, hi)) > 0:
                        cases.append((t, pol.degree(), 'sign'))
                    else:
                        disc = X[1].discriminant('x')
                        z = disc.degrees()[1]
                        assert z % 2 == 0
                        check = sum(coef(disc,1,j)*m**j*n**(z-j) for j in range(z+1))
                        assert interval_sign(check % u, (lo, hi)) > 0
                        cases.append((t, pol.degree(), 'disc'))
    assert sorted(cases) == ([] if same else
                             [(-2,3,'disc'),(-2,3,'sign'),(-2,3,'sign'),(2,7,'sign')])
    print("Reciprocal candidates:", sorted(cases))


def moments(f, g, P, mixed):
    ts = f+g
    q = one
    d = [R.constant(0)]*(2 if mixed else 3)
    signs = [1,-1,1] if mixed else [1,1,1]
    for i, p in enumerate(ts):
        h, t = p.derivative('x'), -p.subs({'x':0})
        den = h*t*(t-h)*prod(det(p,w) for j,w in enumerate(ts) if i != j)
        num = sum(coef(P,3,n)*h**(6-n)*t**n for n in range(7))
        num *= signs[i%3]*(1 if i < 3 else -1)
        vals = [t,h] if mixed else [t*(h-t),h*(h-t),h*t]
        if not mixed:
            den *= h-t
        d = [v*den+q*num*z for v,z in zip(d,vals)]
        q *= den
        u = q
        for v in d:
            u = u.gcd(v)
        q = q/u
        d = [v/u for v in d]
    return d, q


def sym(P):
    assert P == P.compose(r,l,k,x)
    # k now denotes the sum, l the product.
    H = [2*one,k]
    for _ in range(max(P.degrees())):
        H.append(k*H[-1]-l*H[-2])
    return sum(v*r**i*l**t*(1 if j == t else H[j-t])
               for (i,j,t,e),v in P.terms() if j >= t)


def special(p):
    return p.subs({'r':2})


def elimination(same):
    f, g, X, P, J = model(same)
    reciprocal(same, X, J)
    w = base*prod(p.subs({'x':0})*p.subs({'x':1})*p.derivative('x') for p in f+g)
    w *= prod(det(f[i],g[i])*det(f[i],f[i-1])*det(g[i],g[i-1]) for i in range(3))
    if same:
        d, q = moments(f,g,P,True)
        T = r*r-r*k*l-k-l
        d = [sat(i,w) for i in d]
        assert (d[0]+d[1])/((k-l)*(3*r-1)**2*T) in (8,-8)
        assert det(f[0],g[2]) == -r*(r+k*l)*T
        assert sat(q,base*det(f[0],g[2])*det(f[2],g[0])).is_constant()
        print("Unequal assignments excluded, including collisions.")
    d, q = moments(f,g,P,False)
    # All signs agree. Any remaining denominator factors join opposite groups
    # or already divide the nonzero product in (9).
    cross = prod(det(fi,gj) for fi in f for gj in g)
    assert sat(q,w*cross).is_constant()
    print("All factors of the common denominator are nonzero on the allowed set.")
    a, b = [sat(i,w) for i in d[:2]]
    C = sat(J.subs({'x':1})*q**2-prod(f+g).subs({'x':1})**2*d[2]**2,w)
    a,b,c,q = sym((a+b)/(k-l)), sym(a-b), sym(C), sym(q)
    deg = [p.degrees()[:3] for p in (a,b,c)]
    assert deg == ([(9,4,6),(9,5,7),(30,10,18)] if same
                   else [(17,5,9),(17,5,10),(44,14,23)])
    print("Tridegrees:", deg)
    # No vertical line at fixed r and product.
    lead = coef(a,1,a.degrees()[1])
    u = R.constant(0)
    for p in (a,b):
        for i in range(p.degrees()[1]+1):
            u = u.gcd(lead.resultant(coef(p,1,i),'l'))
    assert sat(u,base*(r*r-r+1)).is_constant()
    S = a.resultant(b,'k')
    assert S.degrees()[:3] == ((75,0,33) if same else (168,0,64))
    T = sat(S,base*(r*r-r+1)*(3*r*r-2*r+3)*l*(r+l)*(r*r*l-1)*(r*l*l+1))
    assert T.degrees()[:3] == ((13,0,15) if same else (87,0,34))
    ac = special(a).resultant(special(c),'k')
    assert all(special(p).degrees()[1] == p.degrees()[1] for p in (a,b,c))
    lost, kept = [], []
    for p,e in T.factor()[1]:
        i,_,j,_ = p.degrees()
        assert j > 0
        if (i,j) in [(3,3),(5,5),(28,15)]:
            assert special(p).degrees()[2] == j and special(p).gcd(ac).is_constant()
            if (i,j) == (5,5):
                cyclic = l*k-l**3-1
                assert not pseudo(a,cyclic)%p and not pseudo(b,cyclic)%p
                assert (k*l*(k+l)-(k*l)**3-1) == -(k*k*l-1)*(k*l*l-1)
            if (i,j) == (3,3):
                cubic = (r-1)*(3*r*r-2*r+3)*(l**3-1)-(r+1)**2*(l*l+r*l)
                assert (cubic/p).is_constant()
            kept.append((i,j,e))
            continue
        # Rank lower bound at a point of p. Both leading coefficients
        # cannot vanish there. A common linear factor is then maximal.
        z = special(p).factor()[1][0][0]
        aa, bb = special(a)%z, special(b)%z
        assert aa.degrees()[1] == deg[0][1] or bb.degrees()[1] == deg[1][1]
        assert gcdmod(aa,bb,z).degrees()[1] == 1
        for v,_ in q.factor()[1]:
            if v.degrees()[1] < 1 or not coef(v,1,v.degrees()[1])%p:
                continue
            g = gcdmod(a,v,p)
            if g.degrees()[1] == 1 and not pseudo(b,g)%p:
                assert not pseudo(q,g)%p
                break
        else:
            raise AssertionError("No forbidden linear factor")
        lost.append((i,j,e))
    assert sorted(kept) == ([(3,3,1),(5,5,1)] if same else [(28,15,1)])
    assert sorted(lost) == ([(1,1,1)]+[(2,3,1)]*2 if same else
                            [(1,1,1)]+[(3,1,1)]*2+[(8,4,1)]*2+[(9,2,2)]*2)
    print("Excluded by the denominator:", sorted(lost))
    print("Factors for the cyclic or scalar test:", sorted(kept))


if __name__ == "__main__":
    for same in [True,False]:
        elimination(same)
    print("Case I excluded by cyclic relabeling. Case II finite, existence open.")

    # Total degrees of the coordinate maps on the remaining curves.
    dr, dp, ds = 15, 28, 17*10+17*9
    bound = 44*dr + 14*ds + 23*dp
    assert ds == 323 and bound == 5826
    print("Bounds on (r,s,p) and ordered normalized triples:",bound,2*bound)
