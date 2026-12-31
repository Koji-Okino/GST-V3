"""Exact finite checks of the tensor vanishing using complementary moments."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import cache
from math import gcd
from flint import fmpq, fmpq_mat

@cache
def parts(n,lo=1):
    if n == 0:
        return [()]
    return [(i,)+p for i in range(lo,n+1) for p in parts(n-i,i)]

def plus(P,Q,a):
    out=P.copy()
    for k,v in Q.items():
        out[k]=out.get(k,0)+a*v
    return {k:v for k,v in out.items() if v}

def times(P,Q):
    out={}
    for x,v in P.items():
        for y,u in Q.items():
            k=tuple(sorted(x+y))
            out[k]=out.get(k,0)+v*u
    return {k:v for k,v in out.items() if v}

# Signed elementary coefficients of U and V use positive and negative
# indices respectively. Compute their power sums by Newton's identities
# and their fractional powers by logarithmic differentiation.
def alphabet(p,theta,sign,limit):
    H=[{():1}]
    S=[{}]
    for n in range(1,limit+1):
        h,s={},{}
        for k in range(1,min(p,n)+1):
            d={(sign*k,):1}
            h=plus(h,times(d,H[n-k]),((theta+1)*k-n)/n)
            s=plus(s,d,-n) if n==k else plus(s,times(d,S[n-k]),-1)
        H.append(h)
        S.append(s)
    return H,S

@cache
def first_power_cutoff(width,size,num,den):
    """Compute the first zero power of P_1 using exact rectangular relations."""
    if not size:
        return 1
    top=width*size
    H,S=alphabet(size,fmpq(num,den),1,top+1)
    assert S[1]=={(1,):-1}
    def monomials(w):
        return [u for u in parts(w) if not u or u[-1]<=size]
    for w in (top,top+1):
        basis=monomials(w)
        rel=[]
        for n in range(width+1,min(width+size,w)+1):
            for t in monomials(w-n):
                poly=times(H[n],{t:1})
                rel.append([poly.get(k,0) for k in basis])
        rank=fmpq_mat(rel).rank() if rel else 0
        power=[int(k==(1,)*w) for k in basis]
        assert fmpq_mat(rel+[power]).rank()-rank==int(w==top)
    return top+1

def check(e,m,i,j,limit):
    r=i*e+j*m
    # F(B) = L(exp(M_1) B) / L(exp(M_1)), B a product of lambda_a=m M_a.
    @cache
    def F(t):
        if not t:
            return 1
        n,B=t[0]-1,t[1:]
        if n==0:
            return m*(r-sum(B))*F(B)
        def f(x):
            return F(tuple(sorted(x)))
        return ((e*m+r-n*(e+m))*f(B+(n,))
                + e*sum(f(B+(k,n-k)) for k in range(1,n))
                - m*sum(k*f(B[:l]+B[l+1:]+(k+n,)) for l,k in enumerate(B)))

    H,U=alphabet(i,fmpq(e,m),1,limit)
    J,V=alphabet(j,fmpq(m,e),-1,limit)
    images=[plus(u,v,fmpq(m,e)) for u,v in zip(U,V)]
    @cache
    def image(p):
        return times(images[p[0]],image(p[1:])) if p else {():1}
    @cache
    def basis(w):
        return [tuple(-x for x in reversed(b))+a
                for t in range(w+1) for a in parts(t) if not a or a[-1]<=i
                for b in parts(w-t) if not b or b[-1]<=j]

    totals=[0]*6
    for w in range(limit+1):
        src=parts(w)
        target=basis(w)
        def row(P):
            return [P.get(k,0) for k in target]
        rel=[row(times(poly[n],{t:1}))
             for poly,width,size in ((H,e-j,i),(J,m-i,j))
             for n in range(width+1,min(width+size,w)+1)
             for t in basis(w-n)]
        rank_rel=fmpq_mat(rel).rank() if rel else 0
        # Rows of the source go to the complementary pairing and the
        # unreduced tensor. Append ideal relations in the latter block.
        comp=parts(r-w)
        gram=[[F(tuple(sorted(p+t))) for t in comp] for p in src]
        rank=fmpq_mat(gram).rank() if comp else 0
        both=[a+row(image(p)) for p,a in zip(src,gram)]
        both.extend([[0]*len(comp)+a for a in rel])
        assert fmpq_mat(both).rank()==rank+rank_rel,(e,m,i,j,w)
        totals[0]+=1
        totals[1]+=len(src)-rank
        totals[2]+=int(w>m)
        totals[3]+=int(w>m and len(src)>rank and len(target)>rank_rel)
        totals[4]+=int(w>m and len(src)>rank and len(target)>rank_rel and rank_rel>0)
        totals[5]+=int(rank<len(src) and rank_rel>0)
    # The tensor cutoff follows from the two top powers by the
    # binomial expansion in distinct bidegrees in characteristic zero.
    from math import factorial
    assert F((1,)*r)==m**r*factorial(r)
    cutoffs=[]
    for I in range(i+1):
        for J in range(j+1):
            x=first_power_cutoff(e-J,I,e,m)
            y=first_power_cutoff(m-I,J,m,e)
            cutoffs.append(x+y-1)
    assert max(cutoffs)==1+max(i*e,j*m,r-2*i*j)<=r
    totals.append(len(cutoffs))
    F.cache_clear()
    image.cache_clear()
    basis.cache_clear()
    return totals

def main():
    num=0
    sums=[0]*7
    types=set()
    for m in range(4,13):
        for e in range(3,m):
            if gcd(e,m)>1:continue
            for i in range(1,m):
                for j in range(1,e):
                    r=i*e+j*m
                    q=e*m-e-m-r
                    if q<=m or r>24:continue
                    counts=check(e,m,i,j,10)
                    num+=1
                    types.add((i,j))
                    sums=[a+b for a,b in zip(sums,counts)]
    print('Mixed inputs',num,'index pairs',sorted(types))
    print('Weight tests, total kernel dimensions, weights above m:',*sums[:3])
    print('Above m with nonzero kernel and target, also using relations:',*sums[3:5])
    print('All weights with both a nonzero kernel and tensor relations:',sums[5])
    assert num==32 and sums[:3]==[352,2522,32]
    print('Partial node choices for the first power sum:',sums[6])
    print('Common cutoffs and nonzero top moments verified:',num)
if __name__=='__main__':main()
