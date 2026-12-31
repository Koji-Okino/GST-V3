"""Exclude x=y in a complex scale fiber of length three. Run with -B, without -O.
Requires the unchanged v3.126 direction126.py and eliminate126.py and their imports.
Here z=(u+v)/2. The polynomial slot s holds (u-v)/2, then its square, then uv.
"""
import limit
from fractions import Fraction
from math import prod
from flint import fmpz_poly, nmod_poly, fmpz
import direction126 as base
from direction126 import z, s, w, r, coeff, primitive, strip
from eliminate126 import det

def tests():
    direction=(z+s,z-s,1,z+(1-2*(z-s))*w,1,z+(1-2*(z+s))*w)
    old=base.directions
    try:
        base.directions=lambda key:direction
        raw=base.construct('equal_x')
    finally:
        base.directions=old
    K=1+z-s+(4*s-4*z+1)*w
    result=[]
    for i,F in enumerate(raw):
        assert {int(m[1])%2 for m in F.monoms()}=={int(i>=6)}
        V=base.compress(F).compose(z,z*z-s,w,r)
        if i>=9:
            V,rem=divmod(V,K)
            assert not rem
        result.append(primitive(V))
    assert [f.degrees()[1] for f in result]==[6,8,8,9,10,10,8,9,10,7,8,8]
    return result

def minors(T):
    lead=lambda f:coeff(f,int(f.degrees()[1]),1)
    assert lead(T[1]) in (512*w**8,-512*w**8)
    def lower(f):
        V=primitive(lead(T[1])*f-lead(f)*s*T[1])
        V,rem=divmod(V,w**8)
        assert not rem and V.degrees()[1]==8
        return V
    V=[T[0],s*T[0],s*s*T[0],T[1],T[2],T[9],s*T[9]]
    D=[]
    for a,b in [(T[6],T[10]),(T[6],T[11]),(lower(T[3]),lower(T[7]))]:
        raw=det([[coeff(t,i,1) for i in range(9)] for t in V+[a,b]])
        assert raw and raw.degrees()[1]==raw.degrees()[3]==0
        print('Monomial removed, exponent of w:',min(int(m[2]) for m in raw.monoms()))
        D.append(strip(raw,w))
    assert [tuple(map(int,d.degrees())) for d in D]==[(60,0,53,0),(62,0,54,0),(64,0,57,0)]
    return D

def arrays(F):
    """Return the coefficients in w as polynomials in z."""
    a,b,c,d=map(int,F.degrees())
    assert b==d==0
    q=[fmpz_poly() for _ in range(c+1)]
    for (i,_,j,_),v in F.to_dict().items():q[int(j)][int(i)]=v
    return q

def modres(A,B,p):
    """Interpolate over F_p through the Sylvester bound, checking degrees."""
    def transform(X):
        L=[nmod_poly([int(v) for v in f.coeffs()],p) for f in X]
        return lambda i:nmod_poly([f(i) for f in L],p)
    u,v=transform(A),transform(B)
    m,n=len(A)-1,len(B)-1
    N=m*max(f.degree() for f in B)+n*max(f.degree() for f in A)
    assert p>N+9
    def value(j):
        a,b=u(j),v(j)
        assert a.degree()==m and b.degree()==n
        return int(a.resultant(b))
    ys=[]
    f=c=1
    for j in range(N+1):
        ys.append((-1)**(N-j)*c*value(j+7)%p)
        c=c*(N-j)*pow(j+1,-1,p)%p
        f=f*max(j,1)%p
    def tree(lo,hi):
        if lo==hi:return nmod_poly([-lo-7,1],p),nmod_poly([ys[lo]],p)
        mid=(lo+hi)//2
        L,S=tree(lo,mid)
        Q,T=tree(mid+1,hi)
        return L*Q,S*Q+L*T
    out=tree(0,N)[1]*pow(f,-1,p)
    assert int(out(N+8))==value(N+8)
    return N,out

def swap(a):return {(j,i):v for (i,j),v in a.items()}
def invert(a):
    n=max(j for i,j in a)
    return {(i,n-j):v for (i,j),v in a.items()}

def shift(a,c):
    """Translate the second variable to c, using c+Y/denominator(c)."""
    if c is None:return invert(a)
    if not c:return a
    n=max(j for i,j in a)
    row={}
    sub=fmpz_poly([c.numerator,1])
    for (i,j),v in a.items():
        row.setdefault(i,fmpz_poly())[j]=v*c.denominator**(n-j)
    return {(i,j):v for i,q in row.items() for j,v in enumerate(q(sub).coeffs()) if v}

def truncate(a,k):return {(i,j):v for (i,j),v in a.items() if i+j<=k}
def order(a):return min(i+j for i,j in a)
def blow(a,m,other=False):
    return {(i+j-m,i if other else j):v for (i,j),v in a.items()}

def vertical(a):
    p=fmpz_poly()
    for (i,j),v in a.items():
        if i==0:p[j]=v
    return p

def finite(a,b,k):
    """Count common finite centers above the first variable zero."""
    assert vertical(a) and vertical(b)
    g=vertical(a).gcd(vertical(b))
    assert g
    count=0
    for f,_ in g.factor()[1]:
        if f.degree()==1:
            t=Fraction(-int(f[0]),int(f[1]))
            count+=local(truncate(shift(a,t),k),truncate(shift(b,t),k),k)
        else:
            count+=f.degree()   # One per root. No recursion on irrational centers.
    return count

def local(a,b,k):
    """The input contains all Taylor terms through total degree k."""
    m,n=order(a),order(b)
    assert max(m,n)<=k
    if not m or not n:return 0
    j=k-max(m,n)
    return (m*n+finite(blow(a,m),blow(b,n),j)
            +local(truncate(blow(a,m,True),j),truncate(blow(b,n,True),j),j))

def bound(F,G,t):
    def chart(W):
        a={(int(i),int(k)):v for (i,_,k,_),v in W.to_dict().items()}
        return swap(shift(swap(a),t))
    a,b=map(chart,[F,G])
    return finite(a,b,125)+local(invert(a),invert(b),125)

X=fmpz_poly([0,1])
F1=X*X-X-1
F2=X*X-3*X+1
F3=X*X-2*X-2
F7=16*X**7-144*X**6+456*X**5-616*X**4+388*X**3-132*X**2-74*X+31

def reduce_p(L,p):return nmod_poly([int(v) for v in L.coeffs()],p)

def projection(D):
    A,B,C=map(arrays,D)
    p=1000000007
    assert fmpz(p).is_prime()
    N,R=modres(A,B,p)
    M,S=modres(A,C,p)
    target=X**37*(X-1)**139*(2*X-1)**273*(4*X-1)**3*(4*X-3)*(X+2)**2*F1**6*F2*F3*F7
    assert (N,M,R.degree(),S.degree())==(6526,6812,5381,5679)
    assert R.gcd(S).degree()==target.degree()==478
    assert not R%reduce_p(target,p) and not S%reduce_p(target,p)
    print('Modular degrees 5381, 5679. GCD degree 478 checked.')
    centers=(0,1,Fraction(1,2),Fraction(1,4),Fraction(3,4),-2,None)
    for j,expected in [(1,[47,139,273,3,1,2,1145]),(2,[37,149,289,3,1,2,1133])]:
        data=[bound(D[0],D[j],t) for t in centers]
        assert data==expected
        print('Local lower bounds:',*data)
    for j,L in enumerate([A,B,C]):
        # Inspect the fibers at the four nonrational sets of centers.
        for f in (F1,F2,F3,F7):
            assert any(t%f for t in L)
        data={(int(i),int(k)):v for (i,_,k,_),v in D[j].to_dict().items()}
        assert order(invert(swap(shift(swap(data),Fraction(1,2)))))==(16,16,17)[j]
        at=shift(swap(shift(swap(data),-2)),Fraction(3,5))
        assert order(at)==1 and vertical(blow(at,1))(-1)==0
        assert not L[0]%(F1**3) and not L[1]%F1
        if j<2:
            assert not (L[2]+5*(L[1]//F1))%F1 and L[2]%F1
        else:
            assert not L[1]%(F1**2) and not L[2]%F1
        assert not L[0]%F2
        for f,k in [(F3,1),(F7,2)]:
            assert not sum(v*(X-k)**i*(2*X-1)**(len(L)-1-i) for i,v in enumerate(L))%f
    print('Common factors at the three quadratics and the septic verified.')

def rational(T):
    for a,b in [(1,1),(1,2),(1,4),(3,4),(-2,1)]:
        def spec(F):
            n=int(F.degrees()[0])
            return sum(coeff(F,i,0)*a**i*b**(n-i) for i in range(n+1))
        U=list(map(spec,T))
        d=0
        for i in [0,9,2,3,6,7,4,5,8,10,11]:
            q=U[1].resultant(U[i],'s')
            if not q:continue
            d=strip(d.gcd(q) if d else q,w)
            if d.is_constant():break
        assert d and (d.is_constant() if a!=-2 else d in (5*w-3,3-5*w))
        if a==-2:
            h=0
            for F in U:
                n=int(F.degrees()[2])
                t=sum(coeff(F,i,2)*3**i*5**(n-i) for i in range(n+1))
                h=h.gcd(t) if h else t
            assert primitive(h) in (s-4,4-s)
        print('Rational terminal',a,b,'checked.')

def algebraic(T,D):
    p=109
    assert fmpz(p).is_prime()
    for f,a,k in [(F1,99,0),(F2,100,0),(F3,61,1),(F7,60,2)]:
        assert f.factor()[1]==[(f,1)] and f(a)%p==0
        d=0
        for L in map(arrays,D):
            q=nmod_poly([int(g(a)%p) for g in L],p)
            assert q.degree()==len(L)-1
            d=d.gcd(q) if d else q
        if k==0:
            assert d==nmod_poly([0,1],p)**(2 if f==F1 else 1)
        else:
            W,Y=X-k,2*X-1
            b=int(W(a))*pow(int(Y(a)),-1,p)%p
            assert d==nmod_poly([-b,1],p)
            L,H=(X**2,fmpz_poly([1])) if k==1 else (X*(4*W-Y)-W-Y,4*W-Y)
            c=int(L(a))*pow(int(H(a)),-1,p)%p
            assert (b,c)==((5,15) if k==1 else (93,43))
            g=0
            for j,t in enumerate(T):
                _,m,n,_=map(int,t.degrees())
                vals=[0]*(m+1)
                rem=0
                for (i,h,l,_),v in t.to_dict().items():
                    i,h,l=map(int,(i,h,l))
                    rem+=v*X**i*L**h*H**(m-h)*W**l*Y**(n-l)
                    vals[h]=(vals[h]+int(v)*pow(a,i,p)*pow(b,l,p))%p
                assert not rem%f
                poly=nmod_poly(vals,p)
                if j==1:assert poly.degree()==8
                g=g.gcd(poly) if g else poly
            assert g==nmod_poly([-c,1],p)
        print('Algebraic terminal at z mod 109 =',a,'checked.')

if __name__=='__main__':
    T=tests()
    D=minors(T)
    projection(D)
    rational(T)
    algebraic(T,D)
    print('Equal x and y excluded at length three.')
