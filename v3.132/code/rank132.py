"""Six independent rows and at most four ratios R for fixed t,w."""
import limit
from math import comb, factorial
from flint import fmpz_poly, fmpz_mpoly_ctx

# Reconstruct the octics in (40) of v3.131.
ring = fmpz_mpoly_ctx.get(('z','R','t','w'))
z,R,t,w = ring.gens()
T,W = t-1,w-1
J,K = T**2,W**2
m,n,q = t*w-1,(t*w)**2-3*t*w+1,t*w-2
P,Q = R-t*q,1-R*w*q
D,S = P+R*Q,Q+P*z
C = P*Q*(2-t+z*(2-w))
U,V = C+t*T*D-P*S,C+w*W*D*z-Q*S
a,b = (1+t)*J*D+U-J*C,(1+w)*K*D*z+V-K*C
F,G = a*a-4*t*t*D*J*U,b*b-4*w*w*D*K*z*V
H = K*z*R*U-J*V
L = -J*K*S*(P+Q*z)+2*K*z*U+2*J*V-w*K*z*a-t*J*b+2*(t+w)*z*J*K*D


def exact(a,b):
    q0,r = divmod(a,b)
    assert not r
    return q0


def split(A,index):
    out = [{} for _ in range(int(A.degrees()[index])+1)]
    for powers,c in A.terms():
        powers = list(map(int,powers))
        i,powers[index] = powers[index],0
        out[i][tuple(powers)] = c
    return [ring.from_dict(d) for d in out]


def determinant(M):
    # Fraction-free Gaussian elimination, with signed pivot exchanges.
    last = R**0
    for j in range(len(M)-1):
        i = next(i for i in range(j,len(M)) if M[i][j])
        if i!=j:
            M[i],M[j] = M[j],[-v for v in M[i]]
        pivot = M[j][j]
        for i in range(j+1,len(M)):
            for k in range(j+1,len(M)):
                M[i][k] = exact(pivot*M[i][k]-M[i][j]*M[j][k],last)
        last = pivot
    return M[-1][-1]


def octics():
    def bracket(A):
        return determinant([split(p,0) for p in (A,H,L)])
    f = exact(bracket(F),P*J*K*m**2*T)
    g = exact(bracket(G),Q*J*K*m**2*W)
    h = exact(H.resultant(L,'z'),m*P*Q*J**2*K**2)
    assert all(p.degrees()[:2]==(0,8) for p in (f,g,h))
    assert [split(p.compose(z,R,w,t),1)[::-1] for p in (f,g,h)] == [
        split(p,1) for p in (g,f,h)]
    return f,g,h


def sym(A):
    # Reuse the last two formal slots for s=t+w and d=tw.
    assert A and A.compose(z,R,w,t)==A
    A = A.primitive()[1]
    powers = [2*R**0,t]
    while len(powers)<=A.degrees()[2]:
        powers.append(t*powers[-1]-w*powers[-2])
    B = sum(v*w**j*(powers[int(i-j)] if i>j else 1)
            for (_,_,i,j),v in A.terms() if i>=j)
    assert B.compose(z,R,t+w,t*w)==A
    return B


def polynomials():
    rows = []
    for p in octics():
        c = split(p,1)
        rows += [c+[0*R],[0*R]+c]
    units = (t,w,T,W,q,n)
    exponents = [(2,2,3,3,2,3),(2,2,2,4,2,3),(0,2,0,5,1,3)]
    out = []
    for i,ee in zip((3,2,0),exponents):
        cols = [*range(i),*range(i+4,10)]
        Y = determinant([[a[j] for j in cols] for a in rows])
        for u,e in zip(units,ee):
            Y = exact(Y,u**e)
            assert Y%u
        print('Columns',''.join(map(str,cols)),'divided bidegree',Y.degrees()[2:])
        Y = Y.primitive()[1]
        flip = Y.compose(z,R,w,t)
        if i==2:
            Y = exact(Y-flip,t-w)
        elif i==0:
            Y += flip
        out.append(sym(Y))
    degrees = [(*v.degrees()[2:],v.total_degree()) for v in out]
    assert degrees==[(29,50,54),(31,51,56),(37,58,67)]
    print('Symmetric degrees (s,d,total)',degrees,flush=True)
    return out


def interpolate(values):
    # Lagrange interpolation at 7,...,7+n with common denominator n!.
    n = len(values)-1
    def combine(i,j):
        if i==j:
            y = (-1)**(n-i)*comb(n,i)*values[i]
            return fmpz_poly([-7-i,1]),fmpz_poly([y])
        k = (i+j)//2
        p,q = combine(i,k)
        a,b = combine(k+1,j)
        return p*a,p*b+q*a
    return exact(combine(0,n)[1],factorial(n))


def project(A,B):
    a,b = int(A.degrees()[2]),int(B.degrees()[2])
    N = int(a*B.total_degree()+b*A.total_degree()-a*b)
    def table(Y):
        out = [fmpz_poly() for _ in range(int(Y.degrees()[2])+1)]
        for (i,j,k,l),v in Y.terms():
            assert not (i or j)
            out[int(k)][int(l)] = v
        return out
    tables = [table(A),table(B)]
    def value(x):
        f,g = [fmpz_poly([c(x) for c in data]) for data in tables]
        assert f.degree()==a and g.degree()==b
        return f.resultant(g)
    res = interpolate([value(i) for i in range(7,N+8)])
    assert res(N+8)==value(N+8)
    print('Bound',N,'degree',res.degree(),flush=True)
    return res


def verify():
    A,B,C0 = polynomials()
    U,V = project(A,B),project(A,C0)
    G = U.gcd(V)
    assert (U.degree(),V.degree(),G.degree())==(2301,2765,390)
    d = fmpz_poly([0,1])
    assert G==d*(d-1)**134*(d-2)**123*(d*d-3*d+1)**66
    print('Gcd degree',G.degree(),'with four excluded factors.')
    print('The six rows are independent.')


if __name__=='__main__':
    verify()
