"""Three more boundary threefolds for the GST v3.113 model.

Run with Python 3.10+ and boundary113.py, degree112.py on the import path.
The rows are k1,k2,X1,X2,u,e,v,w,D0,D1 in this order.
"""
from boundary113 import (R, T, z, U, V, F, N, O, A, B, H, J, X, Y,
                         openchart, transverse, vanishes, p0, q0, lam,
                         Rational, Matrix)

def additional_threefolds():
    # R=r, T=p, U=i, V=ell, X=I0, Y=L0.
    common = {R:0, T:0, z:0, U:0, V:0, F:0}
    rows = [
        # dict specifying the center, chart coordinate, sample, omitted coordinate,
        # expected 9 by 9 minor, r1, p1, residual quadratic coefficient
        ({A:1, N:0, O:0, H:B/(1-B), J:-B/(1-B)}, A,
         {B:3,X:5,Y:7}, J, Rational(-163195641,2),
         Rational(-6034,95941), Rational(-6130,287823), Rational(-1034476420,82842079329)),
        ({N:1, O:0, H:0, J:(3*A-4)/(A+3), B:-2}, N,
         {A:1,X:5,Y:7}, B, Rational(4256875,4),
         Rational(-72,695), Rational(75,556), Rational(-28125,1236544)),
        ({O:1, N:0, J:0, H:(3*B-4)/(B+3), A:-2}, O,
         {B:1,X:5,Y:7}, A, Rational(11325125,8),
         Rational(-525,3698), Rational(927,12943), Rational(-984375,54700816)),
    ]
    keep = [0,1,2,4,5,6,7,8,9]
    weight = 0
    for index, (d,fix,sam,omit,det,r1,p1,sigma) in enumerate(rows,1):
        center = common | d
        cols = [v for v in center if v != fix]
        assert len(cols)==10 and cols[-1]==omit and cols[:3]==[R,T,z]
        # transverse checks vanishing over the whole rational parametrization.
        M,data,m = transverse(openchart,center,cols,sam)
        assert all(g.xreplace(data)!=0 for g in (lam, Y, X+U+z))
        assert vanishes(Y*M[3,:]+X*M[2,:])
        minor = m[keep,:9]
        assert minor.det()==det!=0
        tangent = (-minor.inv()*m[keep,9]).col_join(Matrix([1]))
        assert vanishes(m*tangent)
        assert tuple(tangent[:3])==(r1,p1,0)
        value = p0.xreplace(data)*p1**2 + Rational(data[X],data[Y])*q0.xreplace(data)*r1**2
        assert value==sigma!=0
        degree, length = 2,2
        weight += degree*length
        print('Quadric',index,'columns',*cols,'minor',det,'r1',r1,'p1',p1,'residual',value)
    assert weight==12
    return weight

if __name__=='__main__':
    from boundary113 import boundary_checks
    boundary_checks()
    weight = additional_threefolds()
    bound = (2*(8*117-4)-52-weight)*9
    assert bound == 16200
    print('Extra weight',weight,'bound',bound)
