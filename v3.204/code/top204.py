"""Low weights of the centered image for the index pair (1,2).

The univariate checks cover infinitely many generator pairs. Modular
pivots only select a minor. All rank proofs are over the integers or
over a polynomial ring over the integers.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))

from functools import cache
from math import comb, factorial, gcd
from fractions import Fraction
from flint import fmpz_mpoly_ctx, fmpz_poly, fmpz_mat, nmod_mat

cross = run_path(str(Path(__file__).resolve().with_name('cross_strip.py')))['verify']
T=fmpz_poly([0,1])
PRIME=1000003


def parts(k, i=2):
    if not k:
        yield ()
    for l in range(i,k+1):
        for p in parts(k-l,l):
            yield (l,)+p


def mul(a,b):
    out={}
    for (l,h),v in a.items():
        for (m,i),u in b.items():
            out[l+m,h+i]=out.get((l+m,h+i),0)+v*u
    return out


def combine(terms):
    out={}
    for f,poly in terms:
        for ep,t in poly.items():
            out[ep]=out.get(ep,0)+t*f
    return out


def matrices(M,H,K,side):
    # Raw nodes x+w, x-w, v, 0. Keys (l,h) record w^(2l) v^h,
    # with the exponent of x implicit from the weight.
    # A zero generator is a placeholder for the varying large degree.
    if side=='M':
        a,b,s=1,T,M
        rho=1  # H-tail absent
    elif side=='H':
        a,b,s=T,1,H
        rho=1
    else:
        assert side=='finite'
        a,b,s=H,M,M*H
        rho=M

    @cache
    def raw(j):
        if j==0:
            return {(0,0):s}
        out={(l,0):2*a*comb(j,2*l) for l in range(j//2+1)}
        out[0,j]=b
        return out

    @cache
    def xpow(j):
        if j==0:
            return {(0,0):1}
        return mul(xpow(j-1),raw(1))

    @cache
    def centered(j):
        # s^(j+1) times the normalized centered moment.
        return combine(((-1)**(j-i)*s**i*comb(j,i),mul(raw(i),xpow(j-i)))
                       for i in range(j+1))

    @cache
    def vals(tp,ctr):
        if tp==():
            return {(0,0):1}
        return mul((centered if ctr else raw)(tp[0]),vals(tp[1:],ctr))

    @cache
    def corr(n):
        # rho^n n! [z^n] exp(-sum raw_j z^j/(j rho))
        if n==0:
            return {(0,0):1}
        return combine((-rho**(i-1)*factorial(n-1)//factorial(n-i),
                        mul(raw(i),corr(n-i))) for i in range(1,n+1))

    for d in range(K+1):
        bound=min(M or K,H or K)
        rows=[vals(u,True) for u in parts(d) if max(u,default=0)<=bound]
        if H:
            rows.extend(mul(corr(i),vals(u,False)) for i in range(H+1,d+1)
                        for u in parts(d-i,1))
        cc=[(l,h) for l in reversed(range(d//2+1)) for h in range(d-2*l+1)
            if not M or h<=M-2]
        yield d,[[row.get(c,0) for c in cc] for row in rows]
    for f in raw,xpow,centered,vals,corr:
        f.cache_clear()


def pivots(rows):
    mat,n=nmod_mat(rows,PRIME).rref()
    return [next(j for j in range(mat.ncols()) if mat[i,j]) for i in range(n)]


def divide(a,b):
    z=a//b
    assert z*b==a
    return z


def exact(rows,ri,ci):
    # Prove the rank upper bound using all rows and columns.
    # At the same time recover the determinant of the selected minor
    # before any row rescaling. This is the specialization certificate.
    n=len(ri)
    rr=ri+[i for i in range(len(rows)) if i not in ri]
    cc=ci+[j for j in range(len(rows[0])) if j not in ci]
    mat=[[rows[i][j] for j in cc] for i in rr]
    one=mat[0][0]**0
    num=den=one
    for j in range(n):
        h=next(i for i in range(j,n) if mat[i][j])
        if h!=j:
            mat[j],mat[h]=mat[h],mat[j]
            num=-num
        a=mat[j][j]
        num=num*a
        for i in range(j+1,len(rr)):
            if not mat[i][j]:
                continue
            line=[u*a-v*mat[i][j] for u,v in zip(mat[i][j+1:],mat[j][j+1:])]
            g=one*0
            for v in line:
                if v:
                    g=g.gcd(v)
            if g:
                line=[divide(v,g) for v in line]
            if i<n:
                assert g
                den=den*a
                num=num*g
            mat[i][j+1:]=line
        g=num.gcd(den)
        num,den=divide(num,g),divide(den,g)
    assert not any(x for row in mat[n:] for x in row[n:])
    return divide(num,den)


def bdim(M,H,k):
    # The two-row Gaussian coefficients in v3.189.
    def G(h,t):
        return sum(1 for i in range(h+1) if 0<=t-i<=i)
    return G(H,k)+G(H,k-M)+sum(G(H-1,k-j) for j in range(3,min(M,k+1)))


def edim(M,H,k):
    def z(t):
        return max(t+1,0)
    mixed=(sum(z(k-u)-z(k-u-1)+z(k-u-2) for u in [0,M+H])
           -z(k-M-1)-z(k-H-1))
    pure=sum(1 for i in range(H+1) if 0<=k-i<=i)
    return mixed+pure-int(0<=k<=H)-int(2<=k<=H+1)


def check(M,H,k,rank):
    # M=0 or H=0 stands for a degree >= all tested weights.
    # The large dummy indices create no truncation in these weights.
    m,h=M or 41,H or 43
    B=bdim(m,h,k)
    # Raw algebra before the H-tail, free basis 1,b_3,...,b_M.
    source=k//2+1+sum((k-i)//2+1 for i in range(3,min(m,k)+1))
    G=rank-(source-B)
    xQ=sum(int(0<=k-a<h-1)+int(k-a==4) for a in (7,9))
    assert G==B-edim(m,h,k-1)-xQ,(M,H,k,G,B,edim(m,h,k-1),xQ)


def legal(M,H):
    return gcd(M,H)==1 and (M-3)*H-2*M>max(M,H)


def strip(side,s):
    M,H=(s,0) if side=='M' else (0,s)
    K=16 if M==5 else 13
    minors=[]
    degrees=[]
    for k,raw in matrices(M,H,K,side):
        if not raw:
            check(M,H,k,0)
            continue
        rows=[[T*0+c for c in row] for row in raw]
        ev=[[int(c(23))%PRIME for c in row] for row in rows]
        ri=pivots([list(u) for u in zip(*ev)])
        ci=pivots(ev)
        assert len(ri)==len(ci)
        check(M,H,k,len(ri))
        poly=exact(rows,ri,ci)
        minors.append((k,len(ri),poly))
        assert poly
        # Check numerical determinants again at three distinct integers.
        for z in (2,23,-3):
            assert poly(z)==fmpz_mat([[rows[i][j](z) for j in ci] for i in ri]).det()
        c0,fac=poly.factor()
        rebuilt=T*0+c0
        for f,e in fac:
            rebuilt=rebuilt*f**e
            if f.degree()==1 and f[0] and (s*f[1])%f[0]==0:
                N=int(-s*f[1]//f[0])
                assert N<K or not legal(M or N,H or N),(M,H,k,N)
        assert rebuilt==poly
        degrees.append(poly.degree())
    print('Strip',side,s,'weights',K+1,'minors',len(degrees),'max degree',max(degrees),flush=True)
    cross(side,s,minors)
    return K+1,len(degrees)


def both_large():
    # In centered coordinates take nodes x+w, x-w, v, -p*x-r*v.
    # Divide all masses by the fourth. The masses become p/2,p/2,r,1.
    p,r=fmpz_mpoly_ctx.get(('p','r')).gens()
    one=p**0

    @cache
    def moment(j):
        d={(l,0):p*comb(j,2*l) for l in range(j//2+1)}
        d[0,j]=r
        for h in range(j+1):
            d[0,h]=d.get((0,h),0)+(-1)**j*comb(j,h)*p**(j-h)*r**h
        return d

    @cache
    def vals(tp):
        if not tp:
            return {(0,0):one}
        return mul(moment(tp[0]),vals(tp[1:]))

    ranks=[]
    for k in range(14):
        cc=[(l,h) for l in reversed(range(k//2+1)) for h in range(k-2*l+1)]
        rows=[[vals(tp).get(c,one*0) for c in cc] for tp in parts(k)]
        if not rows:
            ranks.append(0)
            check(0,0,k,0)
            continue
        ev=[[int(c(3,7))%PRIME for c in row] for row in rows]
        ri=pivots([list(u) for u in zip(*ev)])
        ci=pivots(ev)
        assert len(ri)==len(ci)
        check(0,0,k,len(ri))
        ranks.append(len(ri))
        poly=exact(rows,ri,ci)
        assert poly
        for z,w in [(3,7),(4,9),(-5,6)]:
            assert poly(z,w)==fmpz_mat([[rows[i][j](z,w) for j in ci] for i in ri]).det()
        c0,fac=poly.factor()
        rebuilt=one*c0
        for f,e in fac:
            rebuilt=rebuilt*f**e
            # 0<p<1/5 and 0<r<1/10. The only possible cancellations
            # with zero constant are excluded by coprimality.
            ds=f.to_dict()
            c=abs(int(ds.get((0,0),0)))
            if c:
                assert c>=sum(Fraction(abs(int(v)),int(5**i*10**j))
                              for (i,j),v in ds.items() if i+j)
            else:
                assert f in (p,r,p+r,p+2*r,p-r,p-2*r)
        assert rebuilt==poly
    print('Large pair ranks',*ranks,flush=True)


def leading():
    n=w=0
    for M in range(5,13):
        d=16 if M==5 else 12
        for H in range(4,d+1):
            if M<d and H<d and not legal(M,H):
                continue
            # Multiply the truncated factors in the ambient Hilbert series.
            A=[1]+[0]*d
            for j in range(1,M):
                for k in range(j+1,d+1):
                    A[k]+=A[k-j-1]
                for k in reversed(range(H+j,d+1)):
                    A[k]-=A[k-H-j]
            for k in range(d+1):
                xQ=sum(int(0<=k-a<H-1)+int(k-a==4) for a in (7,9))
                assert A[k]-bdim(M,H,k)+edim(M,H,k-1)+xQ==int(k==d)
                w+=1
            n+=1
    assert (n,w)==(45,605)
    print('Capped leading-term identities and weights',n,w)


def main():
    both_large()
    leading()
    cases=weights=0
    for M in range(5,13):
        K=16 if M==5 else 13
        for H in range(4,K):
            if legal(M,H):
                cases+=1
                for k,rows in matrices(M,H,K,'finite'):
                    r=fmpz_mat(rows).rank() if rows else 0
                    check(M,H,k,r)
                    weights+=1
    assert (cases,weights)==(34,488)
    print('Finite cases and weights',cases,weights,flush=True)
    count=nw=nm=0
    for side,start in [('M',5),('H',4)]:
        for s in range(start,13):
            a,b=strip(side,s)
            count+=1
            nw+=a
            nm+=b
    assert (count,nw,nm)==(17,241,224)
    print('Strips, weights and minors',count,nw,nm)


if __name__=='__main__':
    main()
