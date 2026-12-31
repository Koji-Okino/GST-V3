"""Opposite endpoint ratios in the constant branch. All arithmetic is exact."""
import limit
from math import comb, factorial
from flint import fmpz, fmpz_poly, fmpz_mpoly_ctx
import sympy as sp

R = fmpz_mpoly_ctx.get(('s','c','t'))
s,c,t = R.gens()
u,v = c+t*s,c-t*s
U,V = u*u,v*v
K,L = 1+U+(1-2*u)*t,1+V-(1-2*v)*t
x,p,y,q = L,t*L,K,-t*K
D = (2-t)*L+(2+t)*K
A = (U-1)*t*t+2*u*(1-u)*t-1
B = (V-1)*t*t-2*v*(1-v)*t-1
M,N = V+U*t*(2+t*t),U-V*t*(2+t*t)
C = 2*(U+V+(u+v)*t*t)
H = U*L*A+K*M+V*K*B+L*N
J = A*L*L+B*K*K+C*K*L
T = A*N*L-B*M*K
E = K*L*(A+B)+D*A*B
W = A*B*(U*M+V*N)+(A+B)*M*N
Y = B*M*M+A*N*N+C*M*N

def exact(f,g):
    a,b = divmod(f,g)
    assert not b
    return a

def verify():
    assert (1+U)*x+(1-2*u)*p == (1+V)*y+(1-2*v)*q == K*L
    assert D == 2*x+2*y-p-q
    # Reconstruct the two quotients of v3.127 (20) in the independent variable Z.
    Q = fmpz_mpoly_ctx.get(('Z','r','s','c','t'))
    Z,r,S,F,G = Q.gens()
    def lift(f):
        return f.compose(S,F,G)
    xx,pp,yy,qq,uu,vv = map(lift,(x,p,y,q,u,v))
    I = Z*(Z-1)+r*((1-Z)*xx+Z*qq)
    L0 = Z*(Z-1)+r*((1-Z)*pp+Z*yy)
    P0 = exact(L0**2*(r*uu**2*xx-Z)+(Z-r*uu*pp)**2*I*(Z-1),r*Z)
    Q0 = exact(I**2*(Z-1+r*vv**2*yy)-(Z-1+r*vv*qq)**2*L0*Z,r*(Z-1))
    a = lift(L**2*A)+r*lift(L**2*K*M)
    b = lift(K**2*B)+r*lift(K**2*L*N)
    assert P0-Q0 == Z*(Z-1)*(-lift(K*L)+r*lift(J))+r*((1-Z)*a+Z*b)
    assert Q0.subs({0:0}) == r*xx**2*(1-r*vv**2*yy)
    assert P0.subs({0:1}) == -r*yy**2*(1-r*uu**2*xx)
    assert B*M*H+(V*B+M)*T == L*W
    assert M*N*J-K*L*Y == (L*M-K*N)*T
    print('Endpoint quotients, slope, constant terms and both auxiliary identities verified.')

def compress(f):
    # The third variable now denotes z=t^2. Integer content has no effect.
    assert f and all(k%2 == 0 for i,j,k in f.monoms())
    a = R.from_dict({(i,j,k//2):v for (i,j,k),v in f.terms()})
    assert a.compose(s,c,t*t) == f
    return a.primitive()[1]

def determinant(forms):
    # Rows are the coefficients in 1,s,...,s^8. Bareiss elimination.
    mat = [[R.constant(0) for _ in range(9)] for _ in forms]
    assert len(mat) == 9
    for row,f in zip(mat,forms):
        for (i,j,k),a in f.terms():
            assert 0 <= i <= 8
            row[int(i)][0,int(j),int(k)] = a
    prev = R.constant(1)
    for k in range(8):
        pivot = mat[k][k]
        assert pivot
        for i in range(k+1,9):
            for j in range(k+1,9):
                mat[i][j] = exact(pivot*mat[i][j]-mat[i][k]*mat[k][j],prev)
        prev = pivot
    return mat[-1][-1]

def interpolate(A,B):
    # Exact resultant in c by integer Lagrange interpolation in z.
    bound = int(A.degrees()[1]*B.degrees()[2]+A.degrees()[2]*B.degrees()[1])
    def unpack(U):
        vals = [fmpz_poly() for _ in range(int(U.degrees()[1])+1)]
        for (i,j,k),a in U.terms():
            assert i == 0
            vals[int(j)][int(k)] = a
        return vals
    left,right = unpack(A),unpack(B)
    def value(n):
        a,b = [fmpz_poly([f(n) for f in row]) for row in (left,right)]
        assert a.degree()+1 == len(left) and b.degree()+1 == len(right)
        return a.resultant(b)
    vals = [(-1)**(bound-i)*comb(bound,i)*value(i+7) for i in range(bound+1)]
    def tree(i,j):
        if i == j:
            return fmpz_poly([-i-7,1]), fmpz_poly([vals[i]])
        k = (i+j)//2
        l,a = tree(i,k)
        r,b = tree(k+1,j)
        return l*r,l*b+r*a
    numerator = tree(0,bound)[1]
    denom = fmpz(factorial(bound))
    out = numerator//denom
    assert out*denom == numerator and out(bound+8) == value(bound+8)
    print('Sylvester bound',bound,'interpolation points',bound+1,'degree',out.degree())
    return out

def terminal(forms):
    S,F = sp.symbols('s c')
    for z,basis in [(-1,[S*S,S*F,F**2-2*S]),(-2,[sp.Integer(1)])]:
        def at(f):
            a = {(i,j):int(v) for (i,j,k),v in f.subs({2:z}).terms()}
            return sp.Poly.from_dict(a,(S,F),domain=sp.QQ).as_expr()
        g = sp.groebner(list(map(at,forms)),S,F,order='grevlex',domain=sp.QQ)
        assert list(g) == basis
        print('z =',z,'basis',list(g))

if __name__ == '__main__':
    verify()
    F = list(map(compress,[exact(H,t*t),J,exact(T,t),E,exact(W,t*t),Y]))
    assert [f.degrees()[0] for f in F] == [6,6,6,6,8,6]
    common = F[:4]+[s*F[0]]
    extra = [(s*F[1],s*F[3],s*s*F[0],F[4]),
             (s*F[2],s*F[3],s*s*F[1],F[5]),
             (s*F[1],s*F[2],F[4],F[5])]
    dets = []
    for row,power,degree in zip(extra,(14,14,15),(18,21,20)):
        a = exact(determinant(common+list(row)), t**power).primitive()[1]
        assert a.degrees() == (0,19,degree) and a.subs({2:0})
        dets.append(a)
        print('Removed power',power,'bidegrees',19,degree)
    p0,p1 = [interpolate(dets[0],f) for f in dets[1:]]
    assert (p0.degree(),p1.degree()) == (691,668)
    gcd = p0.gcd(p1)
    z = fmpz_poly([0,1])
    assert gcd == gcd.content()*z**15*(z+2)**2*(z-1)**4*(z+1)**8
    print('Primitive gcd degree',gcd.degree(),'all four multiplicities verified.')
    terminal(F)
