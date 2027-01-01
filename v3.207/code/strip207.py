"""One-parameter certificates for centered ranks on a rectangular quotient."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from base import x,gaussian,multiplier
from functools import cache
from math import comb, factorial, gcd
from flint import fmpz_poly as Poly, fmpz_mpoly_ctx

def parts(k, m, i=2):
    if not k:
        yield ()
    for j in range(i, min(m,k)+1):
        for u in parts(k-j,m,j):
            yield (j,)+u

def legal(M,H):
    return gcd(M,H)==1 and (M-4)*H-2*M>max(M,H)


def kernel_check(rows, zero):
    """Primitive fraction-free elimination over an integral polynomial ring.
    Every nonconstant pivot and normalizing divisor is retained.
    """
    n=0
    avoid=set()
    def record(a):
        if a.degree()>0:
            avoid.add(tuple(map(int,a)))
    while rows:
        key=min(k for r in rows for k in r)
        def cost(j):
            a=rows[j][key]
            return (a.degree(),len(rows[j]),j)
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

def proposal(H):
    return (x**8+x**10)*(gaussian(H,2)+x**4*gaussian(H-1,1)+x**8)

def target(H,k):
    M=10*H+1
    E=multiplier(M,H,2)+x**6*gaussian(H+1,3)
    W=multiplier(M,H,3)-x*E
    return int((W-x*proposal(H))[k])

def check(H):
    L=3*(H-1)
    C=fmpz_mpoly_ctx.get(('e1','e2','e3','t'))
    z,y,w,t=C.gens()
    one=C.constant(1)
    U=[one,z,y,w]
    F=[one]
    for n in range(1,H+3):
        F.append(sum(factorial(n-1)//factorial(n-j)*((1+t)*j-n)*U[j]*F[n-j] for j in range(1,min(3,n)+1)))
    T=[H*one,-z,z*z-2*y,-z**3+3*z*y-3*w]
    for i in range(4,H+1):
        T.append(-z*T[-1]-y*T[-2]-w*T[-3])
    for i in range(1,H+1):T[i]=t*T[i]+1
    Z=[sum(comb(j,i)*(-T[1])**(j-i)*H**i*T[i] for i in range(j+1)) for j in range(H+1)]
    @cache
    def val(tp):
        if not tp:return one
        p=Z[tp[0]]*val(tp[1:])
        return C.from_dict({u:b for u,b in p.to_dict().items() if u[0]+2*u[1]+3*u[2]<=L})
    def row(F):
        out={}
        for (r,i,j,d),b in F.to_dict().items():
            key=(r+2*i+3*j,-j,-i)
            out.setdefault(key,Poly())[d]=b
        return out
    rel=[row(F[n]*z**r*y**i*w**j) for n in range(H,H+3)
         for j in range((L-n)//3+1) for i in range((L-n-3*j)//2+1)
         for r in range(L-n-3*j-2*i+1)]
    ideal=sum(1 for k in range(L+1) for u in parts(k,3,1))-comb(H+2,3)
    K=max(3*H+4,int(proposal(H).degree())+3)
    first=next(M for M in range(4*H+4,6*H+4) if legal(M,H))
    assert K<=first and proposal(H)(1)==H*(H+1)
    assert min(proposal(H).coeffs())>=0 and proposal(H).degree()==18
    for k in range(0,K+1):
        rows=[row(val(tp)) for tp in parts(k,H)]
        n,avoid=kernel_check(rel+rows,Poly())
        # Reverse f after scaling: M^deg(f) f(H/M). All integer roots
        # are computed by FLINT, with the legal domain tested exactly.
        bad=set()
        for coeffs in sorted(avoid):
            f=Poly([v*H**j for j,v in enumerate(coeffs)][::-1])
            assert f
            for r,_ in f.roots():
                if r>=4*H+4 and legal(int(r),H):bad.add(int(r))
        print('H k rows rank goal divisors exclusions',H,k,len(rows),n-ideal,target(H,k),len(avoid),sorted(bad),flush=True)
        assert n-ideal==target(H,k) and not bad
    val.cache_clear()

if __name__=='__main__':
    for H in (4,5,6):check(H)
