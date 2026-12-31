"""The admissible fixed-pair scheme has length at most one.
Use --modular for the supplemental finite-field calculation alone.
"""
import limit
from functools import lru_cache
from math import comb, factorial, prod
from flint import fmpz, fmpz_mat, fmpz_poly, fmpz_mpoly_ctx
from flint import nmod_poly, nmod_mpoly_ctx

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


@lru_cache(None)
def vand(n,m,start):
    return fmpz_mat([[i**j for j in range(m+1)] for i in range(start,start+n+1)])
@lru_cache(None)
def inv(n,start):
    # Lagrange coefficient matrix for n+1 consecutive points, scaled by n!
    g=prod(fmpz_poly([-i,1]) for i in range(start,start+n+1))
    return fmpz_mat([list((exact(g,fmpz_poly([-i-start,1]))*((-1)**(n-i)*comb(n,i))).coeffs()) for i in range(n+1)]).transpose()
def vtable(p,a,b,x0=7,y0=7):
    n,m=map(int,p.degrees()[2:])
    if n<0:return fmpz_mat(a+1,b+1)
    C=fmpz_mat(n+1,m+1)
    for (_,_,i,j),v in p.terms():C[int(i),int(j)]=v
    return vand(a,n,x0)*C*vand(b,m,y0).transpose()
def recover(M,x0=7,y0=7):
    a,b=M.nrows()-1,M.ncols()-1
    V=inv(a,x0)*M*inv(b,y0).transpose()
    fac=factorial(a)*factorial(b)
    P={}
    for i in range(a+1):
        for j in range(b+1):
            if not V[i,j]:continue
            q,r=divmod(V[i,j],fac)
            assert not r
            P[(0,0,i,j)]=q
    return ring.from_dict(P)
def mat(system,counts,N,omit):
    rows=[]
    for count,p in zip(counts,system):
        coeff=split(p,1)
        for j in range(count):
            v=[0*R]*j+coeff+[0*R]*(N-j-len(coeff))
            assert len(v)==N
            rows.append([v[i] for i in range(N) if i not in omit])
    assert len(rows)==len(rows[0])
    return rows

def minor(sys,counts,bound,exps,degs):
    N=1+sum(counts)
    M=mat(sys,counts,N,{0})
    a,b=[sum(c*int(Y.degrees()[d]) for c,Y in zip(counts,sys)) for d in (2,3)]
    assert a==b==bound
    rows=[]
    P=[];key={}
    for row in M:
        inds=[]
        for v in row:
            k=tuple(v.terms())
            if k not in key:
                key[k]=len(P)
                P.append(vtable(v,a,b))
            inds.append(key[k])
        rows.append(inds)
    V=fmpz_mat(a+1,b+1)
    for i in range(a+1):
        for j in range(b+1):
            pt=[v[i,j] for v in P]
            V[i,j]=fmpz_mat([[pt[h] for h in k] for k in rows]).det()
    X=recover(V)
    # One extra point outside both grids.
    assert X(0,0,a+8,b+9)==fmpz_mat([[v(0,0,a+8,b+9) for v in row] for row in M]).det()
    den=prod(v**e for v,e in zip((t,w,T,W,m,q,n),exps))
    Y=exact(X,den).primitive()[1]
    assert X.degrees()[2:]+Y.degrees()[2:]==degs
    print('Rows',counts,'grid bound',bound,'degrees before and after',degs,flush=True)
    return Y


def symmetric_equations():
    f,g,h=octics()
    k2=exact(determinant([split(p0,0) for p0 in (F,G,L)]),T*W*m**2)
    assert split(k2.compose(z,R,w,t),1)[::-1]==split(k2,1)
    polys=f,g,h,k2
    assert [x.degrees()[1:] for x in polys]==[(8,15,13),(8,13,15),(8,14,14),(10,21,21)]
    X=minor(polys,(3,3,3,1),147,(0,2,4,6,2,1,12),(130,135,99,100))
    Y=minor(polys,(4,4,3,0),154,(0,4,5,8,2,2,12),(132,140,99,100))
    flip=lambda u:u.compose(z,R,w,t)
    A=sym(exact(X-flip(X),t-w))
    B=sym(X+flip(X))
    C0=sym(exact(Y-flip(Y),t-w))
    degrees=[u.degrees()[2:]+(u.total_degree(),) for u in (A,B,C0)]
    assert degrees==[(53,87,99),(54,87,100),(53,87,99)]
    print('Symmetric degrees',degrees,flush=True)
    return A,B,C0


def table(Y):
    out=[fmpz_poly() for _ in range(int(Y.degrees()[2])+1)]
    for (i,j,k,l),v in Y.terms():
        assert not (i or j)
        out[int(k)][int(l)]=v
    return out


def value(x,tables):
    f,g=[fmpz_poly([c(x) for c in data]) for data in tables]
    assert f.degree()==53 and g.degree()==53
    return f.resultant(g)


def component(task):
    a,b,data=task
    tables=[[fmpz_poly(row) for row in cols] for cols in data]
    return [int(value(x,tables)) for x in range(a,b)]


def integer_resultant(A,C0):
    from multiprocessing import get_context
    N=int(53*(A.total_degree()+C0.total_degree())-53**2)
    assert N==7685
    tables=[table(A),table(C0)]
    data=[[[int(n) for n in vec.coeffs()] for vec in tab] for tab in tables]
    tasks=[(a,min(a+256,N+8),data) for a in range(7,N+8,256)]
    with get_context('spawn').Pool(4) as pool:
        values=[fmpz(v) for block in pool.map(component,tasks,chunksize=1) for v in block]
    assert len(values)==N+1
    res=interpolate(values)
    assert res(N+8)==value(N+8,tables)
    return res


prime=1000003
field=nmod_mpoly_ctx.get(('s','d'),prime)


def reduce_poly(Y):
    assert Y.degrees()[:2]==(0,0)
    Z=field.from_dict({tuple(map(int,k[2:])):int(v)%prime for k,v in Y.terms()})
    assert Z.degrees()[0]==Y.degrees()[2]
    return Z


def univariate(U):
    V=nmod_poly([],prime)
    for (i,j),v in U.terms():
        assert i==0
        V[int(j)]=int(v)
    return V


def reduce_univariate(Y):
    return nmod_poly([int(v)%prime for v in Y.coeffs()],prime)


def factor_product():
    d=fmpz_poly([0,1])
    J5=d**5-9*d**4+18*d**3+42*d**2-162*d+106
    G0=d**14*(d-1)**512*(d-2)**112*(d*d-3*d+1)**263
    G0*=(d-4)**2*(d-3)*(d*d-d+1)**2*J5
    assert G0.degree()==1176
    return G0


def projections(A,B,C0,full=True):
    assert fmpz(prime).is_prime()
    a,b,c=map(reduce_poly,(A,B,C0))
    U=univariate(a.resultant(b,'s'))
    V=univariate(a.resultant(c,'s'))
    assert (U.degree(),V.degree())==(7418,7397)
    G0=factor_product()
    g0=reduce_univariate(G0)
    assert g0.degree()==1176
    assert U.gcd(V)==exact(g0,nmod_poly([-4,1],prime))
    quotient=exact(V,g0)
    assert quotient.degree()==6221 and U.gcd(quotient)==nmod_poly([1],prime)
    print('Mod',prime,'resultant degrees 7418 and 7397, gcd degree 1175.',flush=True)
    if full:
        V0=integer_resultant(A,C0)
        assert V0.degree()==7397 and reduce_univariate(V0)==V
        residual=exact(V0,G0)
        assert residual.degree()==6221 and reduce_univariate(residual)==quotient
        print('Integer resultant degree 7397, exact divisor degree 1176, quotient degree 6221.',flush=True)
        print('Quotient degree preserved. Coprime to the first projection in characteristic zero.',flush=True)


def exceptional(A,C0):
    # Reuse the two slots for r=3s and d.
    r,d=t,w
    terms=[(d-4,12*d**0),(d-3,12*d**0),(d**2-d+1,3*(d+1)),
           (d**5-9*d**4+18*d**3+42*d**2-162*d+106,464-578*d+26*d**2+85*d**3-16*d**4)]
    for i,(D0,K0) in enumerate(terms):
        H0=(2-d)*(K0**3-27*d*K0-12*K0**2+216*d+36*K0)-2*(27*d-18*K0+108)
        exclusion=(K0**2-36*d,K0-3*d-3,K0-3*d-3,H0)[i]
        assert not exclusion%D0
        def adjust(X):
            Y=ring.from_dict({(0,0,int(i),int(j)):v*3**(53-int(i)) for (_,_,i,j),v in X.terms()})
            assert Y.degrees()[2]==53
            U=[0*d]*54
            for (_,_,j,k),v in (Y%D0).terms():U[int(j)]+=v*d**int(k)
            for j in range(53,0,-1):U[j-1]=(U[j-1]+K0*U[j])%D0
            assert not U[0]
            W0=sum(U[j+1]*r**j for j in range(53))
            assert not ((r-K0)*W0-Y)%D0
            return W0
        x,y=[adjust(v) for v in (A,C0)]
        a,b=reduce_poly(x),reduce_poly(y)
        assert a.degrees()[0]==b.degrees()[0]==52
        d0=univariate(reduce_poly(D0))
        assert d0.degree()==D0.degrees()[3]
        v0=univariate(a.resultant(b,'s'))
        assert v0.degree()==(0,0,104,416)[i]
        assert v0.gcd(d0)==nmod_poly([1],prime)
        print('Exception',i+1,'degree',d0.degree(),'r-degrees 52,52, reduced resultant degree',v0.degree(),'gcd 1.')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--modular',action='store_true')
    full=not parser.parse_args().modular
    aa,bb,cc=symmetric_equations()
    exceptional(aa,cc)
    projections(aa,bb,cc,full)
    if full:
        print('No common quadratic divisor in R. At most one pair for fixed t,w.')
    else:
        print('Finite-field checks only. Integer lifting was not requested.')
