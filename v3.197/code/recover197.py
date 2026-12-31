"""Top recovery and single-level tests by exact arithmetic, i=j=1."""
from pathlib import Path
from runpy import run_path
from functools import cache
from math import comb,factorial
from collections import Counter
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from flint import fmpq as Q, fmpq_mat

@cache
def parts(w,cap):
    if w==0:return [()]
    return [(v,)+t for v in range(1,min(w,cap)+1) for t in parts(w-v,v)]

def verify(e,m):
    N=e*m
    r=e+m
    assert N-e-m-r>m
    def order(t):return tuple(sorted(t,reverse=True))
    @cache
    def lower(t):
        terms=Counter()
        for b,k in enumerate(t):
            tail=t[:b]+t[b+1:]
            j=k-1
            if j==0:terms[tail]+=r
            else:
                terms[order(tail+(j,))]+=k*(N+r-j*(e+m))
                for l in range(1,j):
                    terms[order(tail+(l,j-l))]+=k*N
            for c,h in enumerate(tail):
                terms[order(tail[:c]+tail[c+1:]+(h+j,))]-=k*h
        return tuple((v,n) for v,n in terms.items() if n)
    @cache
    def moment(t):
        # Complementary moments in m times the shifted means, [2, (9)].
        if not t:return 1
        j=t[0]-1
        B=t[1:]
        if not j:return m*(r-sum(B))*moment(B)
        v=(N+r-j*(e+m))*moment(order(B+(j,)))
        for a in range(1,j):
            v+=e*moment(order(B+(a,j-a)))
        for b,k in enumerate(B):
            v-=m*k*moment(order(B[:b]+B[b+1:]+(k+j,)))
        return v
    @cache
    def L(t):
        assert sum(t)==r
        return Q(moment(t),m**len(t)*factorial(r))
    assert L((1,)*r)==1
    # Empty, pure and full targets. One-node relations are monomials.
    checks=tests=products=0
    for I,J in ((0,0),(1,0),(0,1),(1,1)):
        A=I*(e-J)
        B=J*(m-I)
        s=A+B
        d=r-s
        @cache
        def img(t):
            if not t:return {(0,0):Q(1)}
            u=t[0]
            v=Counter()
            for (a,b),z in img(t[1:]).items():
                if a+u<=A:v[a+u,b]+=z/m
                if b+u<=B:v[a,b+u]+=z/e
            return dict(v)
        @cache
        def down(t,n):
            if n==0:return img(t)
            v=Counter()
            for h,c in lower(t):
                for u,z in down(h,n-1).items():v[u]+=c*z
            return {u:z for u,z in v.items() if z}
        scale=Q(factorial(d)*factorial(r)*comb(s,A),factorial(s)*m**A*e**B)
        for t in parts(r,r):
            g=down(t,d)
            assert g.get((A,B),0)==scale*L(t) and len(g)<=1
            checks+=1
        @cache
        def comm(p,b,n):
            if n==0:return img(order(p+b))
            v=Counter()
            for u,z in down(order(p+b),n).items():v[u]+=z
            # binomial expansion, differentiating B on the right first
            for k in range(1,n+1):
                for h,c in iterate(b,k):
                    for u,z in down(order(p+h),n-k).items():
                        v[u]+=(-1)**k*comb(n,k)*c*z
            return {u:z for u,z in v.items() if z}
        @cache
        def iterate(t,n):
            if not n:return ((t,1),)
            v=Counter()
            for h,c in lower(t):
                for q,k in iterate(h,n-1):v[q]+=c*k
            return tuple((q,k) for q,k in v.items() if k)
        for w in sorted({0,1,2,3,4,5,r-1,r}):
            if w>5 and d>2:continue
            a=min(d,2*w)
            cols=parts(w,e)
            rows=[[L(order(p+u)) for p in cols] for u in parts(r-w,e)]
            tests+=1
            observed=[]
            for t in range(max(0,a-w),min(r,s+a-w)+1):
                for u in parts(t,e):
                    if len(u)>a:continue
                    block=[comm(p,u,a) for p in cols]
                    products+=len(cols)
                    for ij in set().union(*block):
                        observed.append([v.get(ij,0) for v in block])
            dim=fmpq_mat(rows).rank()
            assert dim==fmpq_mat(rows+observed).rank()==fmpq_mat(observed).rank()
        for f in (img,down,comm,iterate):f.cache_clear()
    return checks,tests,products

cases=[(5,7),(5,8),(6,7),(5,9)]
for e,m in cases:
    print('e,m, top tests, paired kernels, commutator inputs',e,m,*verify(e,m))
