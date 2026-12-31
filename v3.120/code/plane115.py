"""Transverse length of a boundary plane after the first general cubic.

Run with the inherited degree112.py and boundary113.py on the import path.
The sample cubic is the coefficient of t^2 in E. The letters u,v below
are parameters in the transverse tangent space.
"""
from boundary113 import (
    R, T, z, U, V, A, B, O, J, H, F, N, X, Y, lam, p0, q0, openchart,
    homogeneous, Matrix, Rational, symbols, expand, factor, gcd, vanishes
)
import degree112 as model

u, v, s = symbols('u v s')
cols = [R,T,z,U,V,A,B,O,J,H,F]
center = {R:0,T:0,z:0,U:0,V:0,A:0,B:0,O:-1,J:-2,H:2,F:0,N:1}
sample = center | {X:2,Y:3}

def cubics():
    c, ev = model.coeff, model.val
    return list(map(homogeneous, (
        ev(model.U1, 0), ev(model.U2, 1),
        c(model.U3, 0), c(model.U3, 1), c(model.U4, 0), c(model.U4, 1),
        c(model.E, 2), c(model.RJ, 4), c(model.RH, 4)
    )))

def check():
    nine = cubics()
    all_rows = openchart + nine
    assert vanishes([g.xreplace(center) for g in all_rows + [lam-6,p0,q0]])
    assert sample[X] * sample[Y] != 0 and sample[N] * sample[O] != 0
    tangent = Matrix([0,0,0,0,0,-u-3*v,u+v,v,-u-2*v,u,v])
    assert vanishes(Matrix(all_rows+[p0,q0]).jacobian(cols).xreplace(center)*tangent)
    # Keep k1, k2, X1, the four quadrics, D0 and [t^2]E.
    keep = [0,1,2,4,5,6,7,8,10]
    rows = openchart + [nine[6]]
    # The formula with free X,Y uses C = the homogenization of [t^2]E.
    full = Matrix(rows).jacobian(cols).xreplace(center)
    determinant = factor(full.extract(keep, range(9)).det(method='domain-ge'))
    assert expand(determinant-9216*Y**2*(X-Y)) == 0
    jac = full.xreplace({X:2, Y:3})
    minor = jac.extract(keep, range(9))
    assert minor.det() == -82944
    def coefficient(g,vec,k):
        arc = sample | {c:sample[c]+s*w for c,w in zip(cols,vec)}
        return expand(g.xreplace(arc)).coeff(s,k)
    rhs = Matrix([coefficient(rows[k],tangent,2) for k in keep])
    corr = (-minor.inv()*rhs).col_join(Matrix([0,0]))
    direction = tangent + s*corr
    assert vanishes([coefficient(rows[k],direction,2) for k in keep])
    def second(g):
        return factor(coefficient(g,direction,2))
    r2,p2,P2,Q2 = map(second, (R,T,p0,q0))
    assert vanishes([r2+Rational(9,4)*(u+v)**2, p2+Rational(3,2)*(u+v)**2,
                     P2+13*u**2+28*u*v+17*v**2,Q2+10*(u+v)**2])
    quadratic = second(rows[9])
    sextic = factor(p2**2*P2+Rational(2,3)*r2**2*Q2)
    assert vanishes([quadratic-4*v*(u+2*v),
                     sextic+Rational(9,2)*(u+v)**4*(14*u**2+29*u*v+16*v**2)])
    assert gcd(expand(quadratic), expand(sextic)) == 1
    for a,b in [(1,0),(-2,1)]:
        assert quadratic.subs({u:a,v:b}) == 0
        assert sextic.subs({u:a,v:b}) == -63
    weight = 2*6
    bound = 3*(3*1800-weight)
    assert bound == 16164
    print('Plane: 10 rows and 9 cubics vanish. Both tangent directions verified.')
    print('Minor for homogenized [t^2]E:',determinant)
    print('Sextic at (1,0) and (-2,1): -63, -63')
    print('Minor',minor.det(),'r2',r2,'p2',p2,'P2',P2,'Q2',Q2)
    print('Initial forms',quadratic,sextic,'gcd 1')
    print('Plane weight',weight,'B',bound,'7B/2',7*bound//2,'3B',3*bound,
          '9B/2',9*bound//2,'10B',10*bound)
    return bound

if __name__ == '__main__':
    check()
