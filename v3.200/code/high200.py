"""Verify high cokernel weights using the centered recurrence of GST v3.199.
The prime-field lower ranks meet characteristic-zero upper bounds. Check
the extra relation separately in Taylor coordinates by a second rank test.
"""
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/"limit.py"))
from math import gcd,prod,factorial,isqrt
from functools import cache
from collections import Counter
from flint import nmod_mat
P=1000003
assert all(P%x for x in range(2,isqrt(P)+1))
@cache
def part(w,a,b):
    if w==0:return ((),)
    return tuple((i,)+t for i in range(a,min(b,w)+1) for t in part(w-i,i,b))
@cache
def rect(w,p,H):
    if w<0:return 0
    if w==0:return 1
    if H<1 or p<1:return 0
    return rect(w,p-1,H)+rect(w-p,p,H-1)
def coeff(j,p,t):
    a=len(t)
    return prod((j-p*v) for v in range(a))*pow(p**a*prod(factorial(x) for x in Counter(t).values()),-1,P)%P
def top(H,M,p,q):
    # Coordinates d_i; normalized reciprocal polynomial D, B_p=K[d_1,...,d_p]/b_{H+1},...,b_{H+p}
    # v3.187(27); b_l=[z^l]D^(H/M). Check Koszul witness outside I+Phi by rank.
    # [z^(q+2)]D^(q/M)=C2(q)-T C1(q) by translation.
    n=q+2
    mset=part(n,1,p)
    index={m:i for i,m in enumerate(mset)}
    def addrow(tar,u,bs,mult):
        for v,z in bs:
            i=index[tuple(sorted(u+v))]
            tar[i]=(tar[i]+mult*z)%P
    rows=[]
    b={l:[(s,coeff(H,M,s)) for s in part(l,1,p)] for l in range(H-1,min(n,H+p)+1)}
    for l in range(H+1,min(n,H+p)+1):
        for t in part(n-l,1,p):
            row=[0]*len(index);addrow(row,t,b[l],1);rows.append(row)
    def rank():return nmod_mat(rows,P).rank() if rows else 0
    rr=len(index)-rect(n,p,H)
    assert rank()==rr
    for t in part(n-H+1,1,p-1):
        row=[0]*len(index)
        addrow(row,t,b[H-1],q+H)
        for i,a in enumerate(t):
            u=t[:i]+t[i+1:]+((a-1,) if a>1 else ())
            addrow(row,u,b[H],H*(M+1-a))
        rows.append(row)
    rr+=rect(n-H+1,p-1,H)
    assert rank()==rr
    rows.append([coeff(q,M,t) for t in mset])
    assert rank()==rr+1
    return rr,len(index)
def test(H,M,p,q):
    R=p*H;e=min(H,M)
    D,S=H*M,H+M
    inv=[0]+[pow(a*(R-a+1),-1,P) for a in range(1,R+1)]
    @cache
    def mom(t):
        if t==():return 1
        v=sum(t)
        c=Counter(t)
        ans=0
        for a,ca in c.items():
            u=list(t);u.remove(a)
            def f(*extra):
                return 0 if 1 in extra else mom(tuple(sorted(u+[x for x in extra if x])))
            ans+=ca*a*(D*sum(f(j,n-j) for n in (a-1,a-2) for j in range(n+1))
                    -(D+(a-1)*(S-2))*f(a-1)-(a-1)*(S-1)*f(a-2))
            for b,cb in c.items():
                if b>a or b==a and cb==1:continue
                u.remove(b)
                mult=ca*(ca-1) if a==b else 2*ca*cb
                ans-=mult*a*b*(f(a+b-1)-f(a,b-1)-f(b,a-1)+f(a+b-2)-f(a-1,b-1))
                u.append(b)
        return ans*inv[v]%P
    records=[]
    for n in range(q+3):
        # B_p[n] has dimension rect(n,p,H). The adjoint Phi has rank rect(n-H+1,p-1,H).
        # Its image and the additional witness above are killed by every centered test.
        target=rect(n,p,H)-rect(n-H+1,p-1,H)-int(n==q+2)
        ys=[t for i in range(n+1) for t in part(i,2,e)]
        tests=part(R-n,2,e)
        mat=[]
        for j,t in enumerate(tests):
            mat.append([mom(tuple(sorted(u+t))) for u in ys])
            if len(mat)==target+6 and nmod_mat(mat,P).rank()==target:break
        rk=nmod_mat(mat,P).rank()
        records.append((H,M,p,q,n,R-1-n,len(ys),len(mat),rk,int(n==q+2)))
        assert rk==target, (H,M,p,q,n,rk,target)
    count=mom.cache_info().currsize
    mom.cache_clear()
    return count,records
cases=[(H,M,p,q) for p in range(2,17) for M in range(p+2,2*p) for H in range(3,48//p+1) if gcd(H,M)==1 and (q:=H*M-H-M-p*H)>max(H,M)]
assert len(cases)==14 and sum(q+3 for *_,q in cases)==241
print("Prime",P)
results=[]
for H,M,p,q in cases:
    witness=top(H,M,p,q)
    count,records=test(H,M,p,q)
    print("H M p q",H,M,p,q,"witness before rank, columns",*witness,"moments",count,"weights",len(records),flush=True)
    results+=records
assert len(results)==241 and sum(row[-1] for row in results)==14
table=here.parent/"data/high.tsv"
assert [tuple(map(int,line.split())) for line in table.read_text().splitlines()[1:]]==results
print("High weights",len(results),"one-dimensional",sum(row[-1] for row in results),"largest matrix rank",max(row[-2] for row in results))
