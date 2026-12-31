"""Three coefficient tests for the weight-15 determinant, all q, over Q."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from itertools import product
from math import gcd
import sympy as s
from sympy.polys.rings import ring
from flint import fmpz_poly

R,T,a,b,q,*Y = ring('T,a,b,q,y2,y3,y4,y5,y6,y7',s.QQ)
y = [R.one,R.zero,*Y]
P = T**3+a*y[2]*T-b*y[3]


def shift(f,j):
    assert all(f.degree(y[i]) <= 0 for i in range(8-j,8))
    return (sum(i*(y[i+j]-y[i-1]*y[j+1])*f.diff(y[i]) for i in range(2,8-j))
            +(T**(j+1)-y[j+1])*f.diff(T)
            +((j+1)*T**j+q*sum(y[i]*T**(j-i) for i in range(j+1)))*f)


def reduce_cubic(f):
    assert f.degree(T) <= 3
    z = f.coeff_wrt(T,3)
    assert z.degree(T) <= 0
    return f-z*P


def determinant():
    U = reduce_cubic((q+5)*shift(P,2)-shift(shift(P,1),1))
    V = reduce_cubic(shift(U,1))
    W = reduce_cubic(shift(V,1))
    rows = [[f.coeff_wrt(T,j) for j in range(3)] for f in (U,V,W)]
    (A,B,C),(D,E,F),(G,H,I) = rows
    return A*(E*I-F*H)-B*(D*I-F*G)+C*(D*H-E*G)


def coefficients(det,e):
    # e=7 represents every e>=7. Use Newton's identities for missing y_i.
    d = [R.one]
    for n in range(1,e+1):
        d.append((-e*sum(y[i]*d[n-i] for i in range(1,n+1)))/n)
    z = y[:e+1]
    for n in range(e+1,8):
        z.append(-sum(d[i]*z[n-i] for i in range(1,e+1)))
    if e < 7:
        det = det.compose({y[i]:z[i] for i in range(e+1,8)})
    def get(parts):
        r = det
        for i in range(2,8):
            r = r.coeff_wrt(y[i],parts.count(str(i)))
        return r
    assert get('555') == (-3*b*(q+1)*(q+2)*(q+3)*(-8*a+3*b*q-21*b)
                          *(-16*a*q+16*a+3*b*q**2-39*b*q-54*b+36))
    return get('3444'),get('2445'),get('222225')


def branches(c,d,h):
    # Give each coefficient its own natural clearing power deg_a.
    def clear(f,F,G):
        n = f.degree(a)
        return sum(f.coeff_wrt(a,i)*F**i*G**(n-i) for i in range(n+1))
    yield a, c.compose(b,R.zero), h.compose(b,R.zero)
    yield b, clear(c,3*b*(q-7),8),clear(h,3*b*(q-7),8)
    F,G = 3*b*(q*q-13*q-18)+36,16*(q-1)
    yield b, clear(d,F,G),clear(h,F,G)


def eliminate(var,F,G):
    def poly(f):
        return s.Poly(f.as_expr(),var.as_expr(),q.as_expr(),domain=s.QQ)
    res = poly(F).resultant(poly(G))
    assert not res.is_zero
    # Clear constant denominators. Check the integer roots by exact factorization.
    pol = fmpz_poly([int(v) for v in reversed(res.clear_denoms()[1].all_coeffs())])
    assert not any(z >= 7 for z,mult in pol.roots())
    return pol.degree()


def parts(n,e):
    if not n:
        yield ()
    for i in range(2,min(n,e)+1):
        for tail in parts(n-i,i):
            yield tail+(i,)


def coefficient(u,e,mon):
    return (s.prod(s.Rational(u,e)-j for j in range(len(mon)))
            /s.prod(s.factorial(mon.count(i)) for i in set(mon)))


def entry(e,mon,u,extra):
    z = list(mon)
    for t in extra:
        if t not in z:
            return 0
        z.remove(t)
    return coefficient(u,e,z)


def columns(e,m,w):
    return [(m,extra) for i in range(m+1,min(m+e,w+1)) for extra in parts(w-i,e)]


def small():
    cases = [(e,m,e*m-A*e-B*m) for m in range(6,15) for e in range(5,m)
             if gcd(e,m) == 1 for A,B in product(range(1,m),range(1,e))
             if A*B >= 15 and e*m-A*e-B*m > m]
    pairs = sorted({(e,m) for e,m,u in cases if e >= 8})
    for e,m in pairs:
        col = columns(e,m,15)
        mat = s.Matrix([[entry(e,z,*h) for h in col] for z in parts(15,e) if z[-1]>=8])
        assert mat.rank() == len(col) <= 5
    direct = sorted(t for t in cases if t[0] < 8)
    assert direct == [(7,12,13),(7,13,17)]
    for e,m,u in direct:
        w = u+4
        col = columns(e,m,w)+[(u,(2,)),(u,(3,)),(u,())]
        mat = s.Matrix([[entry(e,z,*h) for h in col] for z in parts(w,e)])
        assert mat.rank() > mat[:,:-1].rank()
    print('m < 15, k >= 15: triples, projected pairs, direct tests',
          len(cases),len(pairs),len(direct))


if __name__ == '__main__':
    det = determinant()
    for e in (5,6,7):
        degrees = [eliminate(*args) for args in branches(*coefficients(det,e))]
        assert degrees == [23,58,95]
        print('e' if e < 7 else 'e >=',e,'resultant degrees',*degrees,'integer roots >= 7: none')
    small()
