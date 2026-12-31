"""Nine independent rows and at most two ratios R for fixed t,w."""
import limit
from math import comb, factorial, prod
from flint import nmod_mpoly_ctx, nmod_poly, fmpz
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
    return N,[int(x) for x in res.coeffs()]


def symmetric_equations():
    rows = [[0*R]*i+split(p,1)+[0*R]*(2-i) for p in octics() for i in range(3)]
    assert len(rows)==9 and all(len(v)==11 for v in rows)
    def minor(omit,exponents,degrees):
        M = [[v[i] for i in range(11) if i not in omit] for v in rows]
        X = determinant(M)
        divisor = prod(x**e for x,e in zip((t,w,T,W,m,q,n),exponents))
        Y = exact(X,divisor).primitive()[1]
        assert Y.degrees()==(0,0)+degrees
        print('Omit',omit,'divide',exponents,'degrees',degrees,flush=True)
        return Y
    A0 = minor((4,5),(2,2,5,5,1,2,8),(80,81))
    B0 = minor((3,4),(2,2,5,5,1,2,8),(79,83))
    C0 = minor((5,10),(2,0,5,3,1,1,8),(89,88))
    def anti(Y):
        return sym(exact(Y-Y.compose(z,R,w,t),t-w))
    A,B = anti(A0),sym(A0+A0.compose(z,R,w,t))
    C1,E = anti(B0),anti(C0)
    degrees = [tuple(map(int,u.degrees()[2:]))+(int(u.total_degree()),)
               for u in (A,B,C1,E)]
    assert degrees==[(44,73,80),(45,74,81),(46,73,82),(46,80,88)]
    print('Symmetric degrees',degrees,flush=True)
    return A,B,C1,E


def worker(item):
    # Use plain integers for portable subprocess arguments.
    return project(*(ring.from_dict(Q) for Q in item))


def projections(A,B,C1):
    from multiprocessing import get_context
    def serialize(Y):
        return {tuple(map(int,k)):int(v) for k,v in Y.terms()}
    items = [(serialize(A),serialize(Y)) for Y in (B,C1)]
    with get_context('spawn').Pool(2) as pool:
        data = pool.map(worker,items)
    assert [(bound,len(v)-1) for bound,v in data]==[(5184,4965),(5264,5096)]
    for bound,v in data:
        print('Integer resultant bound',bound,'degree',len(v)-1,flush=True)
    return [fmpz_poly(v) for bound,v in data]


def exceptional(U1,V1):
    d = fmpz_poly([0,1])
    J9 = fmpz_poly([-421,4421,-16369,30620,-33128,21860,-8888,2164,-288,16])
    r = (d-3)*(d*d-d-1)*(2*d**3-6*d**2+4*d-1)
    k = 2*d-3
    l = d*d-d+1
    expected = d**17*(d-1)**401*(d-2)**198*(d*d-3*d+1)**228
    expected *= (d-4)*r*k**2*l**4*J9**3
    G1 = U1.gcd(V1)
    assert G1.degree()==1116 and G1==G1.content()*expected
    print('Integer gcd degree',G1.degree(),'all factors and exponents verified',flush=True)
    return d-4,r*k*l,J9


def adjusted(Y,F0,kappa):
    # Last two slots now mean s,d. Remove the forbidden s=kappa(d).
    Y0 = Y.compose(z,R,kappa,w)
    coeff = fmpz_poly()
    for (i,j,k,l),v in Y0.terms():
        assert not (i or j or k)
        coeff[int(l)] = v
    assert coeff%F0==0
    return exact(Y-Y0,t-kappa)


def modular_coprime(F0,X,Y,expected):
    p = 1000003
    assert fmpz(p).is_prime()
    modring = nmod_mpoly_ctx.get(('s','d'),p)
    def reduce_poly(Z):
        assert Z.degrees()[:2]==(0,0)
        L0 = modring.from_dict({tuple(map(int,k[2:])):int(v)%p for k,v in Z.terms()})
        assert L0.degrees()[0]==Z.degrees()[2]
        return L0
    X0,Y0 = reduce_poly(X),reduce_poly(Y)
    U0 = X0.resultant(Y0,'s')
    u = nmod_poly([],p)
    for (i,j),v in U0.terms():
        assert i==0
        u[int(j)] = int(v)
    f0 = nmod_poly([int(v)%p for v in F0.coeffs()],p)
    assert f0.degree()==F0.degree() and u.gcd(f0)==nmod_poly([1],p)
    degrees = (int(f0.degree()),int(X0.degrees()[0]),int(Y0.degrees()[0]),int(u.degree()))
    assert degrees==expected
    print('Mod',p,'deg F, s-degrees, resultant degree',degrees,'gcd 1',flush=True)


def main():
    A,B,C1,E = symmetric_equations()
    F1,F2,F3 = exceptional(*projections(A,B,C1))
    for F0,kappa,degrees in ((F1,4*w**0,(1,43,44,4856)),(F2,w+1,(9,43,44,4827))):
        modular_coprime(F0,adjusted(A,F0,kappa),adjusted(B,F0,kappa),degrees)
    modular_coprime(F3,A,E,(9,44,46,5376))
    print('Nine independent rows. At most two distinct R for each fixed t,w.')


if __name__=='__main__':
    main()
