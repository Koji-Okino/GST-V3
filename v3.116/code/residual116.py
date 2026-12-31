"""Residual plane multiplicities on Sigma_2 and Sigma_3 of GST v3.114.

The cubic C witnesses nonvanishing. The identities without specialization
in X,Y hold for the entire cubic system. Use unoptimized Python.
"""
import limit
from sympy import I as ii, Matrix, Rational, cancel, expand
from plane115 import (
    R, T, z, U, V, A, B, O, J, H, F, N, X, Y, lam, p0, q0, openchart,
    cubics, vanishes
)

def check():
    if not __debug__:
        raise RuntimeError('Run without optimization.')
    nine = cubics()
    all_rows = openchart + nine
    C = nine[7] + nine[8]
    retained = openchart[:3] + openchart[4:] + [C]
    fixed = {z:0, R:0, T:0, U:0, V:0, F:0}
    total = 0
    for sign in [1,-1]:
        w = 2*sign*ii
        for k in [0,1]:
            owner, free, x, y = [(N,O,A,J),(O,N,B,H)][k]
            center = fixed | [{N:1, O:0, H:0, B:-2, A:w, J:w},
                              {O:1, N:0, J:0, A:-2, B:w, H:w}][k]
            assert center[owner] == 1 and center[free] == 0
            assert vanishes([g.xreplace(center) for g in all_rows + [p0,q0]])
            assert lam.xreplace(center) == (-1)**k*(1-w)
            sigma = center | {x:x, y:(3*x-4)/(x+3)}
            assert vanishes([g.xreplace(sigma) for g in openchart])
            value = cancel(C.xreplace(sigma))
            assert cancel(value-(-1)**k*2*(x**2+4)/(x+3)) == 0
            assert cancel(value.subs(x,w)) == 0
            assert cancel(value.diff(x).subs(x,w)) != 0
            sample = center | {X:2,Y:3}
            cols = [R,T,z,U,V,F,H,J,A,B,free]
            jac = Matrix(retained).jacobian(cols).xreplace(sample).applyfunc(expand)
            kept = jac[:,:10]
            det = expand(kept.det(method='domain-ge'))
            assert det == [334080+155520*w, -103680+190080*w][k]
            tangent = (-kept.inv(method='DM')*jac[:,10]).col_join(Matrix([1]))
            tangent = tangent.applyfunc(expand)
            assert vanishes(jac*tangent)
            r1,p1 = tangent[0], tangent[1]
            P1,Q1 = (Matrix([p0,q0]).jacobian(cols).xreplace(sample)*tangent).applyfunc(expand)
            assert (r1,p1) == [(-(4+w)/5, 0), (0, 2*(4+w)/15)][k]
            assert P1 == Q1 == -4*(4+w)/5
            # X1=0 gives X2=p^2 P + (I1/Y) r^2 Q.
            coeff = expand(p1**2*P1 + Rational(2,3)*r1**2*Q1)
            assert coeff == [-(128+352*w)/375, -(256+704*w)/1125][k]
            print('Sigma',k+2,'root',w,'minor',det,'cubic coefficient',coeff,
                  'length 3, removed 2, residual 1')
            total += 3-2
    bound = 3*(5388-total)
    assert (total,bound) == (4,16152)
    print('Residual weight',total,'B',bound,'7B/2',7*bound//2,'3B',3*bound,
          '9B/2',9*bound//2,'10B',10*bound)
    return bound

if __name__ == '__main__':
    check()
