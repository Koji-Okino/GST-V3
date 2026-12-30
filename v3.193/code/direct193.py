"""Check the fixed map in a different chart by rational polynomial remainders.

Use z = 2 + 1/u and Q in the basis 1,u,u^2. Recover t directly as
three coefficients of Q by a cross product. Substitute the predicted
second point into both equations at h, keeping the same Q. This avoids
the reverse map and shares the necessary jet conditions of Section 6.
"""
from collections import Counter
from itertools import product, permutations
from math import prod
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq_poly as P

u, one, zero = P([0, 1]), P([1]), P()
x = 361*(u*u - (2*u+1)**2)
y = (2*u+1)*(931*u + 31*(2*u+1))
columns = [(x, y), (-y, x), (y, x), (x, -y)]

def forms(a, b):
    # Divide the first quadratic and its polarization by sqrt(-1).
    return (a*a+b*b, a*a-b*b, 2*a*b)

K = forms(x, y)
assert all(v.degree() == 4 for v in K)
assert x.gcd(y) == 1
signs = [[1 if f == g else -1 for f, g in zip(forms(a,b), K)] for a,b in columns]
assert all(f == s*g for (a,b),row in zip(columns,signs)
           for f,s,g in zip(forms(a,b),row,K))

def divide(f, g):
    q, r = divmod(f, g)
    assert not r
    return q

def inverse(f, g):
    d, a, _ = f.xgcd(g)
    assert d == 1
    return a

def options(s):
    # For this map the two irreducible quadratics have no real roots.
    # All other factors are rational linear forms.
    roots = [a/a[a.degree()] for a, _ in K[s].factor()[1]]
    assert sorted(a.degree() for a in roots) == ([2,2] if s == 0 else [1]*4)
    assert all(a[1]**2 < 4*a[0]*a[2] for a in roots if a.degree() == 2)
    for bits in product((0, 1), repeat=len(roots)):
        a = prod((r for r,b in zip(roots,bits) if b), start=one)
        b = prod((r for r,b in zip(roots,bits) if not b), start=one)
        # A quadratic cut is a whole target fiber iff x,y are
        # linearly dependent modulo it.
        v, w = x % a, y % a
        whole = a.degree() == 2 and v[0]*w[1] == v[1]*w[0]
        yield a, b, whole

def pieces(s, cut, label):
    if not cut.degree():
        return (zero, zero, zero)
    a, b = columns[label]
    # Polarize against the constant (1,2). Its bracket with this
    # column is invertible at every supported root.
    polar = (a+2*b, a-2*b, b+2*a)[s]
    coeff = 2*polar*inverse((b-2*a)*divide(K[s],cut), cut) % cut
    return [coeff*u**r % cut for r in range(3)]

def numerator(s, t, a, b, label, row):
    return [row[s]*b*r-row[t]*a*q for r,q in
            zip(pieces(s,a,label), pieces(t,b,label))]

def dot(v, w):
    return sum((a*b for a,b in zip(v,w)), start=zero)

def cross(v, w):
    return [v[a]*w[b]-v[b]*w[a] for a,b in [(1,2),(2,0),(0,1)]]

def at(p, B, n):
    return sum((p[i]*B[0]**i*B[1]**(n-i) for i in range(n+1)), start=zero)

def check(i, h, j, k, l, C, U, W, V, X, whole):
    c, d = C.degree(), U.degree()+W.degree()
    m, n = c+d-3, 6-d
    N = numerator(k,l,U,W,i,signs[i])
    M = numerator(k,l,V,X,h,signs[i])
    F = numerator(j,k,C,U,i,signs[i])
    f = numerator(j,k,C,V,h,signs[h])
    a = [p[d-1] for p in N]
    assert any(a) and a == [p[7-d] for p in M]
    T = cross(a,N)
    assert all(p.degree() <= d-2 for p in T)
    rho = divide(dot(T,[one,u,u*u]), U*W)
    assert rho == divide(dot(cross(a,M),[one,u,u*u]), V*X)
    assert (not rho) == (d == 3 and whole)
    if not rho:
        return 'degenerate'
    assert rho.degree() == 0
    Li = dot(T,[q[c+U.degree()-1] for q in F])
    Lh = dot(T,[q[c+V.degree()-1] for q in f])
    D = divide(dot(T,F),U)
    B = (u*D-Li*C,D)
    assert max(p.degree() for p in B) <= m
    G = dot(T,[at(q,B,n) for q in M])
    # Directly use (b-a) F_h(b;T) = L_h(T) C(b) U_h(b).
    # Homogenize in b with B, and in a with (u:1).
    r = c + V.degree()
    R = (B[0]-u*B[1])*dot(T,[at(q,B,r-1) for q in f])-Lh*at(C*V,B,r)
    # At least one equation excludes the point at infinity.
    assert G.degree() <= d-2+n*m and R.degree() <= d-1+r*m
    assert G.degree() == d-2+n*m or R.degree() == d-1+r*m
    g = divide(G,C).gcd(divide(R,C))
    if g.degree() == 0:
        return 'coprime'
    assert g.degree() == 4 and Li*Lh and not (Li*Lh) % g
    return 'forbidden'

cuts = [list(options(s)) for s in range(3)]
rows = {(3,2):3, (2,1):5, (2,2):8, (1,1):11, (1,2):13, (0,2):16}
total = Counter()
for i,h in permutations(range(4),2):
    a,b = columns[i]
    c,d = columns[h]
    j, = [s for s in range(3) if not (a*d-b*c) % K[s]]
    for k,l in permutations(s for s in range(3) if s != j):
        for (C,_,s1),(U,V,s2),(W,X,s3) in product(cuts[j],cuts[k],cuts[l]):
            if s1+s2+s3 > 1 or W.degree() != 2 or (U.degree() == 2 and l < k):
                continue
            row = rows.get((C.degree(),U.degree()))
            if row is not None:
                total[row,check(i,h,j,k,l,C,U,W,V,X,s3)] += 1
counts = [tuple(total[row,key] for key in ('degenerate','coprime','forbidden'))
          for row in sorted(rows.values())]
assert counts == [(0,384,0),(128,640,0),(0,744,24),(0,256,0),(0,384,0),(0,224,0)]
print("Rational chart z = 2 + 1/u, direct conditions at both positions")
print("Row   degenerate   coprime   forbidden quartic")
for row, values in zip(sorted(rows.values()),counts):
    print(row,*values)
assert sum(total.values()) == 2784
print("All 2784 ordered allocations excluded.")
