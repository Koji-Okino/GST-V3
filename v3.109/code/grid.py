# Differentiate the pre-homogenization forms of v3.103. Verify the identity over Q[n,1/n,Y0]
# by tensor grid interpolation, using only Fraction and integer determinants.
from fractions import Fraction as Fr
from math import prod
import limit
from lifted import quads,cubics,deg
# natural indices variable t a b f h i X j l Y n o r p [z=14]
C=quads[4:]+cubics[7:9]+quads[:4]+cubics[:7]+cubics[9:]
assert list(map(deg,C))==[2,2,3,3]+[2]*4+[3]*9
assert all(not key[0] for c in C for key in c)
def table(poly):
    d=deg(poly)
    return [(int(w), tuple([i for i,e in enumerate(key) for j in range(e)]+[14]*(d-sum(key)))) for key,w in poly.items() if w == int(w)]
forms=[table(c) for c in C]
assert all(len(row)==len(c) for row,c in zip(forms,C))
def det(M):
    a=1; sign=1
    for i in range(len(M)-1):
        if M[i][i]==0:
            for j in range(i+1,len(M)):
                if M[j][i]!=0:
                    M[i], M[j] = M[j], M[i]; sign *= -1; break
            else:
                return 0
        b=M[i][i]
        for j in range(i+1,len(M)):
            for k in range(i+1,len(M)):
                M[j][k],rem=divmod(M[j][k]*b - M[j][i]*M[i][k],a)
                assert rem==0
        a=b
    return M[-1][-1]*sign
def check(n,y):
    # integral scaling n times natural coordinates o=1
    d=[0,1-n*n,0,n*(n+1),n*(n-1),0,0,n*n*(n-1),0,n*y,n*n,n,0,0,0]
    _,a,b,f,h,i,x,j,l,y0,n0,o,r,p,z=d
    dd=[0,-b,-a,-f,-j,-l,y0+l,-h,-i,x+i,-o,-n0,-p,-r,0]
    assert all(sum(w*prod(coords[k] for k in m) for w,m in c)==0 for c in forms for coords in (d,dd))
    def deriv(c,t):
        return sum(w*sum(prod(d[k] for q,k in enumerate(m) if q!=j) for j,s in enumerate(m) if s==t) for w,m in c)
    jac=[[deriv(forms[q],s) for s in [1,2,4,5,7,8,3,12,14,6]] for q in [0,1,2,4,5,6,7,8,10,12]]
    result = det(jac)
    assert result == n**11 * 8*y**2*(n-2)**2*(n-1)**7*(n+1)**4*(n*n-2*n-1), (n,y,result)
    assert all(deriv(forms[3],s)==0 for s in range(15))
    assert j+l+f-a+z-2*o == (n-1)*(n+1)**2
    assert h-j-z+n0-o == n*(n-1)*(2-n)
    return Fr(result,n**14)
assert check(3,7)==Fr(25690112,27)
# each coordinate: degree at most 3 in n and 1 in y. Derivative matrix has determinant
# homogeneous of degree 14=6*1+4*2. Bound n-degree 42 and y-degree 14.
for n in range(1,44):
    for y in range(1,16):
        check(n,y)
print('43 by 15 exact grid certifies homogeneous polynomial identities for both cones, Jacobian and leading coefficient.')
