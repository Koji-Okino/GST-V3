"""Exact verification of the first defect in the centered image at p=3.
No stable-count or flatness assumption is used. Requires python-flint and sympy.
"""
from functools import cache
from math import comb, factorial, gcd, isqrt
from flint import fmpz_poly as Poly, fmpz_mpoly_ctx, fmpz_mat
import sympy as sp
if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
try:
    import resource
except ImportError:
    resource = None
if resource is not None and hasattr(resource, "RLIMIT_AS"):
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    resource.setrlimit(resource.RLIMIT_AS, (min(x for x in (soft,hard,2300000000) if x >= 0), hard))

def parts(k, m, i=2):
    if not k:
        yield ()
    for j in range(i, min(m,k)+1):
        for u in parts(k-j,m,j):
            yield (j,)+u

def legal(M,H):
    return gcd(M,H)==1 and (M-4)*H-2*M>max(M,H)

def bound(M):
    return {6:24,7:20}.get(M,16)

def kernel_check(rows, zero):
    """Primitive fraction-free elimination over an integral polynomial ring.
    Every nonconstant pivot and normalizing divisor is retained.
    """
    n=0
    avoid=set()
    def record(a):
        if isinstance(a,Poly):
            if a.degree()>0:
                avoid.add(tuple(map(int,a)))
        elif a.total_degree()>0:
            avoid.add(str(a))
    while rows:
        key=min(k for r in rows for k in r)
        def cost(j):
            a=rows[j][key]
            return (a.degree() if isinstance(a,Poly) else a.total_degree(),len(rows[j]),j)
        idx=min((j for j,r in enumerate(rows) if key in r),key=cost)
        r=rows.pop(idx)
        a=r[key]
        n+=1
        record(a)
        for j,h in enumerate(rows):
            if key not in h:
                continue
            b=h[key]
            g=a.gcd(b)
            left,right=a//g,b//g
            assert g*left==a and g*right==b
            line={k:h.get(k,zero)*left-r.get(k,zero)*right for k in h.keys()|r.keys()}
            line={k:p for k,p in line.items() if p}
            if line:
                u=zero
                for p in line.values():
                    u=u.gcd(p)
                    if u==1:
                        break
                if u!=1:
                    record(u)
                    short={k:p//u for k,p in line.items()}
                    assert all(short[k]*u==p for k,p in line.items())
                    line=short
            rows[j]=line
        rows=[r for r in rows if r]
    return n,avoid

def univariate(rows, M, H):
    n,avoid=kernel_check(rows,Poly())
    s=M or H
    K=bound(M)
    for coeffs in avoid:
        a=Poly(list(coeffs))
        scalar,fac=a.factor()
        p=Poly([int(scalar)])
        for f,e in fac:
            p*=f**e
            if f.degree()==1 and f[0] and (s*f[1])%f[0]==0:
                N=int(-s*f[1]//f[0])
                assert N<K or not legal(M or N,H or N),(M,H,N)
        assert p==a
    return n

def mstrip(M):
    K=bound(M)
    m=M-3
    C=fmpz_mpoly_ctx.get(('z','y','w','v','c'))
    z,y,w,v,t=C.gens()
    U=[C.constant(1),z,y,w]
    A=[C.constant(1)]
    for j in range(m):
        A.append(A[-1]*v*(j-t))
    N=[sum(factorial(m)//factorial(j-i)*A[j-i]*U[i] for i in range(max(0,j-m),min(j,3)+1)) for j in range(M+1)]
    B=-z+t*v
    Z={j:sum(comb(M-i,j-i)*B**(j-i)*M**i*N[i] for i in range(j+1)) for j in range(2,M+1)}
    @cache
    def val(tp):
        if not tp:
            return U[0]
        p=Z[tp[0]]*val(tp[1:])
        return C.from_dict({u:int(d) for u,d in p.to_dict().items() if u[3]<=m})
    def row(tp):
        out={}
        for (r,i,j,h,d),b in val(tp).to_dict().items():
            key=(h,-j,-i)
            out.setdefault(key,Poly())[d]=b
        return out
    ranks=[]
    for k in range(K-2,K+1):
        rows=[row(tp) for tp in parts(k,M)]
        size=len(rows)
        n=univariate(rows,M,0)
        assert n==size-(k==K)
        ranks.append(n)
    val.cache_clear()
    return ranks

@cache
def gaussian(h,k):
    return sum(1 for u in parts(k,h,1) if len(u)<=3)

def tail_loss(M,H,k):
    # The first tail leaves a free basis 1,b4,...,bM over K[b1,b2,b3].
    def d(j):
        return gaussian(k,k-j)
    A=d(0)+sum(d(j) for j in range(4,min(M,k)+1))
    B=gaussian(H,k)+gaussian(H,k-M)+sum(gaussian(H-1,k-j) for j in range(4,min(M,k+1)))
    return A-B

def Aseries(M,H,K):
    a=[1]+[0]*K
    for j in range(1,M):
        for k in range(j+1,K+1):
            a[k]+=a[k-j-1]
        for k in range(K,H+j-1,-1):
            a[k]-=a[k-H-j]
    return a

def hstrip(H,M=0):
    K=bound(M)
    C=fmpz_mpoly_ctx.get(('z','y','w','v','t'))
    z,y,w,v,t=C.gens()
    U=[C.constant(1),z,y,w]
    rho=M or 1
    t=H if M else t
    T=[C.constant(H*rho),-z,z*z-2*y,-z**3+3*z*y-3*w]
    for i in range(4,K+1):
        T.append(-z*T[-1]-y*T[-2]-w*T[-3])
    for i in range(1,K+1):
        T[i]=T[i]*t+rho*v**i
    Z=[sum(comb(j,i)*(-T[1])**(j-i)*(H*rho)**i*T[i] for i in range(j+1)) for j in range(1+min(H,M or K))]
    R=[C.constant(1)]
    for j in range(1,K+1):
        R.append(-sum(factorial(j-1)//factorial(j-i)*rho**(i-1)*T[i]*R[j-i] for i in range(1,j+1)))
    # b_n scaled by n! t^n.  Products with at most one index >=4
    # span by the free basis of the raw ring.
    V=[C.constant(1)]
    for j in range(K-H):
        V.append(V[-1]*v*(j*t-rho))
    raw=[sum(factorial(j)//factorial(j-i)*t**i*V[j-i]*U[i] for i in range(min(j,3)+1)) for j in range(K-H+1)]
    @cache
    def val(tp,center):
        if not tp:
            return C.constant(1)
        return (Z if center else raw)[tp[0]]*val(tp[1:],center)
    def row(F):
        out={}
        for (r,i,j,h,d),b in F.to_dict().items():
            if M and h>M-3:
                continue
            key=(-h,-j,-i)
            if M:
                assert d==0
                out[key]=int(b)
            else:
                out.setdefault(key,Poly())[d]=b
        return out
    a=Aseries(M or 41,H,K)
    ranks=[]
    for k in range(0 if M else K-2,K+1):
        rows=[row(val(tp,True)) for tp in parts(k,min(H,M or K))]
        for j in range(H+1,k+1):
            for tp in parts(k-j,min(k,M or K),1):
                if sum(1 for i in tp if i>=4)<=1:
                    rows.append(row(R[j]*val(tp,False)))
        if M:
            for r in rows:
                if r:
                    u=gcd(*r.values())
                    if u>1:
                        for key in r: r[key]//=u
            cols=sorted({key for r in rows for key in r})
            rank=fmpz_mat([[r.get(key,0) for key in cols] for r in rows]).rank() if cols else 0
        else:
            rank=univariate(rows,0,H)
        n=rank-tail_loss(M or 41,H,k)
        assert n==a[k]-(k==K),(M,H,k,n,a[k])
        ranks.append(n)
    val.cache_clear()
    return ranks

def exclude_factors(factors):
    c,d,S,P,X=sp.symbols('c d S P X')
    asym=[]
    linear=quadratic=0
    for f in sorted(factors):
        a=sp.sympify(f.replace('^','**'))
        if sp.total_degree(a)==1:
            # c,d individually and their doubles are nonintegral,
            # c-d is nonintegral, and c+d=M-3>=13.
            v,w,b=int(a.coeff(c)),int(a.coeff(d)),int(a.subs({c:0,d:0}))
            assert ((not v or not w) and abs(v+w) in (1,2) or
                    v==-w and abs(v)==1 or v==w and abs(v)==1 and abs(b)<13),a
            continue
        if sp.expand(a-a.subs({c:d,d:c}, simultaneous=True)):
            asym.append(a)
            continue
        sym,rem,pairs=sp.symmetrize(a,[c,d],formal=True)
        assert not rem
        g=sp.Poly(sym.subs({pairs[0][0]:S,pairs[1][0]:P}),P)
        if g.degree()==1:
            linear+=1
            const=abs(int(a.subs({c:0,d:-3})))
            assert const==100
            for m in sp.divisors(const):
                if m<16:
                    continue
                y=sp.cancel(X**2*a.subs({c:m/X,d:m-3-m/X},simultaneous=True))
                assert sp.Poly(y,X).degree()>=0
                for h in sp.ground_roots(y,X):
                    assert h.q!=1 or h<16 or gcd(int(h),int(m))!=1
            continue
        assert g.degree()==2
        quadratic+=1
        det=g.discriminant()
        assert max(sp.Poly(det.subs(S,21+X),X).all_coeffs())<0
        for m in range(16,24):
            n=int(det.subs(S,m-3))
            assert n<0 or isqrt(n)**2!=n
    assert (linear,quadratic,len(asym))==(1,3,3)
    count=0
    for a in asym:
        for b in asym:
            y=sp.resultant(a,b.subs({c:d,d:c},simultaneous=True),d)
            assert y and all(r.q<=2 for r in sp.ground_roots(y,c))
            count+=1
    return linear,quadratic,len(asym),count

def both_large():
    C=fmpz_mpoly_ctx.get(('z','y','v','w','c','d'))
    z,y,v,w,c,d=C.gens()
    D=fmpz_mpoly_ctx.get(('c','d'))
    s=-c*v-d*w
    A=[C.constant(3),s,s*s-2*z]
    for j in range(3,17):
        A.append(s*A[-1]-z*A[-2]+y*A[-3])
    P=[a+c*v**j+d*w**j for j,a in enumerate(A)]
    @cache
    def val(tp):
        if not tp:
            return C.constant(1)
        return P[tp[0]]*val(tp[1:])
    def row(tp):
        out={}
        for (i,j,r,h,a,b),value in val(tp).to_dict().items():
            key=(r+h,h,-j,-i)
            out.setdefault(key,{})[a,b]=value
        return {k:D.from_dict(u) for k,u in out.items()}
    factors=set()
    ranks=[]
    for k in (14,15,16):
        rows=[row(tp) for tp in parts(k,16)]
        size=len(rows)
        n,avoid=kernel_check(rows,D.constant(0))
        assert size-n==int(k==16)
        ranks.append(n)
        for text in avoid:
            f=D.from_dict({e:int(v) for e,v in sp.Poly(sp.sympify(text.replace('^','**')), *sp.symbols('c d')).terms()})
            a,fac=f.factor()
            p=D.constant(int(a))
            for h,e in fac:
                factors.add(str(h))
                p*=h**e
            assert p==f
    val.cache_clear()
    print("Large quadrant at 14, 15, 16:",*ranks,flush=True)
    print("Symmetric linear, quadratic in cd, asymmetric, resultants:",*exclude_factors(factors),flush=True)

def main():
    both_large()
    f=w=0
    for m in range(6,16):
        print("Fixed M",m,"centered ranks",*mstrip(m),flush=True)
        for h in range(4,bound(m)):
            if legal(m,h):
                f+=1
                w+=len(hstrip(h,m))
    assert (f,w)==(64,1164)
    print("Finite pairs, weights:",f,w,flush=True)
    for h in range(4,16):
        print("Fixed H",h,"centered ranks",*hstrip(h),flush=True)
    print("PASS p=3 first centered defect, all admissible generator pairs")
if __name__=='__main__':
    main()
