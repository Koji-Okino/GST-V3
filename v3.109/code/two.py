"""GST v3.109. Two degree-three cones, third cubic cut. Exact identities over Q."""
import limit
from centers import (a, b, h, i, j, l, n, o, f, r, p, z, X, Y, C, lam, P0,
                     zeros, Matrix, Fr, cancel)

def verify():
    d = {z:0, r:0, p:0, i:0, l:0, b:0, X:0, f:n+o, h:n-o,
         j:n*(n-o)/o, a:(o**2-n**2)/n}
    refl = {a:z-b, b:z-a, f:-f-2*z, h:-j-2*z, j:-h-2*z, i:-l-2*z,
            l:-i-2*z, n:-o-2*z, o:-n-2*z, X:Y+l+z, Y:X+i+z, r:-p, p:-r}
    assert len(C)==17
    zeros(g.xreplace(d) for g in C)
    zeros(g.xreplace(refl).xreplace(d) for g in C)
    zeros([lam.xreplace(d)-(n-o)*(2*o-n)/o, P0.xreplace(d)-(n-o)*(n+o)**2/(n*o)])
    assert X.xreplace(refl).xreplace(d)==Y and Y.xreplace(refl).xreplace(d)==0
    for sep in (n*o*(n-o)*(n+o), lam):
        for g in (sep, sep.xreplace(refl)):
            assert cancel(g.xreplace(d))!=0
    # k1,k2,X1,u,e,v,w,D1,D3,D5. Hold n,o,Y fixed and omit the p column.
    rows = [0,1,2,4,5,6,7,8,10,12]
    cols = [a,b,h,i,j,l,f,r,z,X]
    minor = Matrix([C[k] for k in rows]).jacobian(cols).xreplace(d).applyfunc(cancel)
    formula = 8*Y**2*(n-2*o)**2*(n-o)**7*(n+o)**4*(n**2-2*n*o-o**2)/n**3
    zeros([minor.det(method='domain-ge')-formula])
    # X1 forces z of order >=2. Thus the order-two term of X2 is P0*(delta p)^2.
    zeros([C[3]-p**2*P0-lam*(X+i+z)*z])
    zeros(Matrix([C[3]]).jacobian(cols+[p]).xreplace(d))
    test = {n:3,o:1,Y:7}
    assert minor.xreplace(test).det()==Fr(25690112,27)
    assert P0.xreplace(d).xreplace(test)==Fr(32,3)
    print('Both cones: 17 identities each. Symbolic minor and P verified.')
    print('At (3,1,7): minor 25690112/27, quadratic coefficient 32/3.')
    B = 30078 - 2*3*2*3
    assert (B,7*B//2,3*B,9*B//2,10*B,3*B+1)==(30042,105147,90126,135189,300420,90127)
    print('B = 30042, tangent 105147, level one 90126, finite 135189, double 300420.')

if __name__=='__main__':
    verify()
