"""Exact exclusions for ratios on the open set of v3.130, Lemma 3."""
import limit
from flint import fmpz_mpoly_ctx

ring = fmpz_mpoly_ctx.get(('z','R','t','w'))
z,R,t,w = ring.gens()
P,Q = R+t*(2-t*w), 1+R*w*(2-t*w)
D,S = P+R*Q, Q+P*z
T,W = t-1,w-1
J,K = T**2,W**2
m,n,q = t*w-1, (t*w)**2-3*t*w+1, t*w-2
C = P*Q*(2-t+z*(2-w))
U,V = C+t*T*D-P*S,C+w*W*D*z-Q*S
a,b = (1+t)*J*D+U-J*C,(1+w)*K*D*z+V-K*C
F,G = a*a-4*t*t*D*J*U,b*b-4*w*w*D*K*z*V
H = K*z*R*U-J*V
L = -J*K*S*(P+Q*z)+2*K*z*U+2*J*V-w*K*z*a-t*J*b+2*(t+w)*z*J*K*D
phi = (2-t*w)*(t*(t-2)**2+w*(w-2)**2)-2*(t-2)*(w-2)


def exact(f,g):
    v,r = divmod(f,g)
    assert not r
    return v


def coefficients(f):
    assert f.degrees()[0] <= 2
    return [sum(c*R**k*t**i*w**j for (l,k,i,j),c in f.terms() if l==r)
            for r in range(3)]


def det(A,B,C):
    a,b,c = map(coefficients,(A,B,C))
    return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))


f = exact(det(F,H,L),P*J*K*m**2*T)
g = exact(det(G,H,L),Q*J*K*m**2*W)
h = exact(H.resultant(L,'z'),m*P*Q*J**2*K**2)
k = exact(det(F,G,H),T*W*m**2)


def section(label,N,B,unit,expected,exceptional):
    # Substitute w=N/B, multiplying by B to the original degree in w.
    def sub(A):
        d = A.degrees()[3]
        return sum(c*R**i*t**j*N**l*B**(d-l) for (_,i,j,l),c in A.terms())
    Y = [exact(sub(p),unit) for p in (f,g,h,k)]
    A,D1,D2 = [Y[0].resultant(p,'R') for p in Y[1:]]
    Z = A.gcd(D1).gcd(D2)
    degrees = tuple(p.degrees()[2] for p in (A,D1,D2,Z))
    assert degrees == expected
    print('w =',label,'degrees',degrees,flush=True)
    allowed = sub(t*w*T*W*m*n*q)
    while True:
        v = Z.gcd(allowed)
        if v.degrees()[2] < 1:
            break
        Z = exact(Z,v)
    Z = Z.primitive()[1]
    if exceptional:
        S = sub(phi)
        while not S%t:
            S = exact(S,t)
        assert Z == (S**2).primitive()[1] and S.gcd(t*(t-2)).degrees()[2] == 0
        # When S=0, R0=(2-w)/(t-2) is forbidden. Remove it.
        A0,B0 = 2*B-N,B*(t-2)
        def deflate(p):
            a,b = divmod(B0**p.degrees()[1]*p,B0*R-A0)
            assert not b%S
            return a%S
        deflate(sub(D))
        res = deflate(Y[0]).resultant(deflate(Y[1]),'R')
        assert res.gcd(S).degrees()[2] == 0
        print('  exceptional degree',S.degrees()[2],'deflated gcd degree 0')
    elif label in ('2','t'):
        assert Z == (t-2)**4
    else:
        assert Z == 1


def verify():
    Z = R**0
    section('2',2*Z,Z,Z,(191,206,272,82),False)
    d0 = (f.subs({'t':2,'w':2}))
    for p in (g,h,k):
        d0 = d0.gcd(p.subs({'t':2,'w':2}))
    assert d0.primitive()[1] == 2*R**2-R+2
    assert D.subs({'t':2,'w':2}) == -2*(2*R**2-R+2)
    print('At t = w = 2 the common factor divides D.')
    section('t',t,Z,T**2,(318,320,462,189),False)
    section('2-t',2-t,Z,T**3,(306,312,441,141),False)
    section('-t',-t,Z,Z,(354,360,501,139),True)
    section('-1/t',-Z,t,t**5,(227,235,335,87),True)
    section('1/2',Z,2*Z,Z,(192,207,281,74),True)


if __name__ == '__main__':
    verify()
