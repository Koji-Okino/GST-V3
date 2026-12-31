"""Exact check of the nine strict discriminants in the setup of v3.143.

Usage: python -B code/witness.py
Only python-flint (0.9.0) is needed. Rational entries of Q(sqrt(5)) are
stored as two real coefficients of 1, sqrt(5). The positive root is used.
"""
import limit
import json
from pathlib import Path
from math import comb
from flint import fmpq as Q, fmpq_mat as Matrix

if not __debug__:
    raise SystemExit('Assertions must be enabled.')


def elt(a, b=0):
    return Q(a), Q(b)


def add(u, v):
    return u[0]+v[0], u[1]+v[1]


def mul(u, v):
    a, b = u
    c, d = v
    return a*c+5*b*d, a*d+b*c


def inverse(u):
    a,b = u
    n = a*a-5*b*b
    assert n
    return a/n, -b/n


def power(u, n):
    a = elt(1)
    for _ in range(n):
        a = mul(a,u)
    return a


def sign(u):
    a,b = u
    if not b:
        return (a>0)-(a<0)
    if b<0:
        return -sign((-a,-b))
    if a>=0:
        return 1
    assert a*a != 5*b*b
    return 1 if a*a < 5*b*b else -1


def ratio(a, b, c, d):
    if a == b == elt(0):
        a,b = c,d
    return mul(b,inverse(add(a,mul(elt(7),b))))


def point(p,q,r,h):
    a = elt(5*(p+h)-3*(q+r))
    b = elt(4*q-6*r, -2*r)
    c = elt(-4*q+6*r, -2*r)
    d = elt(5*(p-h)-3*(q+r))
    assert mul(a,d) == mul(b,c)
    return ratio(a,c,b,d),ratio(a,b,c,d)


def rho(s):
    return mul(add(elt(1),mul(elt(-7),s)), inverse(add(elt(7),mul(elt(-48),s))))


def nodes():
    pts = []
    for h in (0, -1, 1):
        for i in range(3):
            v = [int(i==j)+int(h==0) for j in range(3)]
            pts.append(point(*v,h))
    assert len({tuple(str(e) for p in x for e in p) for x in pts}) == 9
    for i,(s,t) in enumerate(pts):
        assert (rho(t),rho(s)) == pts[[0,1,2,6,7,8,3,4,5][i]]
    return pts


def row(pt, a, b, m, n):
    x,y = pt
    return [mul(elt(comb(i,a)*comb(j,b)),mul(power(x,i-a),power(y,j-b)))
            if i>=a and j>=b else elt(0)
            for i in range(m+1) for j in range(n+1)]


def dot(line, coef):
    out = elt(0)
    for x,y in zip(line,coef,strict=True):
        out = add(out,mul(x,y))
    return out


def solve(pts):
    rows = [row(pt,a,b,4,5) for pt in pts for a,b in ((0,0),(1,0),(0,1))]
    rows += [row(pt,1,1,4,5) for pt in pts[:3]]
    target = [0]*27+[2,3,1]
    matrix = []
    for line in rows:
        matrix += [[v for a,b in line for v in (a,5*b)],
                   [v for a,b in line for v in (b,a)]]
    M = Matrix(matrix)
    assert M.ncols()==M.nrows()==60 and M.det()!=0
    sol = M.solve(Matrix([[v] for u in target for v in (u,0)]))
    values = [(sol[2*i,0],sol[2*i+1,0]) for i in range(30)]
    assert all(dot(line,values)==elt(b) for line,b in zip(rows,target,strict=True))
    print('27 homogeneous equations and three mixed coefficients have joint rank 30.')
    print('Unscaled mixed coefficients at the first three points: 2 3 1')
    return values


def transform(coef):
    # (7-48s)^5 (7-48t)^4 W(rho(t),rho(s)).
    def basis(n,i):
        return [sum(comb(i,k)*(-7)**k*comb(n-i,j-k)*7**(n-i-j+k)*(-48)**(j-k)
                    for k in range(max(0,j-n+i),min(i,j)+1)) for j in range(n+1)]
    result = [elt(0) for _ in range(30)]
    for k,x in enumerate(coef):
        i,j = divmod(k,6)
        for a,c in enumerate(basis(5,j)):
            for b,d in enumerate(basis(4,i)):
                result[5*a+b] = add(result[5*a+b],mul(x,elt(c*d)))
    return result


def check(coef,pts,m,n):
    assert any(coef[i*(n+1)+j] != elt(0) for i in range(m+1) for j in range(n+1) if i==m)
    assert any(coef[i*(n+1)+n] != elt(0) for i in range(m+1))
    disc = []
    for pt in pts:
        def value(a,b):
            return dot(row(pt,a,b,m,n),coef)
        assert value(0,0)==value(0,1)==value(1,0)==elt(0)
        A,B,C=value(2,0),value(1,1),value(0,2)
        D=add(mul(B,B),mul(elt(-4),mul(A,C)))
        assert sign(D)==-1 and sign(add(D,elt(Q(1,16))))==-1
        disc.append(D)
    print('Bidegree',m,n,'discriminant signs', ''.join('-' if sign(d)<0 else '+' for d in disc))
    print('Each normalized discriminant is strictly below -1/16.')
    return disc


def pack(vec):
    return [[str(a),str(b)] for a,b in vec]


def certificate():
    pts=nodes()
    v=solve(pts)
    records={}
    for m,n,w in [(4,5,v),(5,4,transform(v))]:
        records[f'{m},{n}']=dict(coefficients=pack(w),discriminants=pack(check(w,pts,m,n)))
    return records


if __name__=='__main__':
    assert certificate()==json.loads(Path(__file__).with_name('witness.json').read_bytes())
    print('Both coefficient lists and all 18 exact discriminants agree.')
