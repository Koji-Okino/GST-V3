"""New partitions and balanced binary splits, with exact integer ranks."""
from pathlib import Path
from runpy import run_path
from math import comb,prod,gcd,factorial,lcm
from flint import fmpz_mat
from functools import cache
from itertools import product
from collections import Counter
from fractions import Fraction
run_path(str(Path(__file__).with_name("limit.py").resolve()))

def parts(w,h,s):
    if w==0:yield ();return
    if s>0:
        for i in range(2,min(w,h)+1):
            for a in parts(w-i,i,s-1):yield (i,)+a

def base(p,H,M,k):
    poly=[1]+[0]*k
    for i in range(2,H+1):
        for j in range(i,k+1):poly[j]+=poly[j-i]
    full=poly[k]
    for i in range(1,H):
        for j in range(k,M+i-1,-1):poly[j]-=poly[j-M-i]
    def length(w,s):return sum(1 for _ in parts(w,H,s))
    cut=sum(length(w,p) for w in range(k-M))-sum(length(w,p-1) for w in range(k-M-H+1))
    missing=sum(1 for a in parts(k,H,k//2) if len(a)-a.count(2)-(a.count(3)+1)//2>p)
    return full-poly[k]-cut-missing

def clipping():
    for p in range(2,5):
        for h in (7,8,9):
            v=[-base(p,h,2*p+1,4*p+4+u) for u in range(5)]
            assert v==[0,0,0,0,1],(p,h,v)
    print("One above boundary, 45 identities")
    counts=0
    for p in range(3,9):
        for H in (7,9,11,13):
            I=[0]+list(range(2,p+1))
            val=base(p,H,2*p,4*p+12)+1
            predicted=sum(i+j+2*l==7 for i in I for j in I if j>=i for l in range((H-5)//2))
            predicted+=sum(i+j+2*l==8 for i in I for j in I if j>i for l in range((H-3)//2))
            assert val==predicted,(p,H,val,predicted)
            counts+=1
    print("Eighth boundary term",counts)

def check(p,H,M,k,n,expected):
    def powervec(a):
        return tuple(a.count(i) for i in range(2,H+1))
    mul=[powervec(a) for i in range(2*n,k-M) for a in parts(i,H,i//2) if len(a)>=n]
    T=[]
    for a in parts(k,H,k//2):
        blocks=[(i,) for i in a if i>3]+[(3,3)]*(a.count(3)//2)
        if len(blocks)<n: continue
        chosen=sorted(blocks,key=sum)[:n]
        fixed=list(a)
        for g in chosen:
            for i in g:fixed.remove(i)
        pairs=[(g,(2,2,2) if len(g)==2 else (g[0]//2,(g[0]+1)//2)) for g in chosen]
        D=Counter()
        for z in product((0,1),repeat=n):
            a0=tuple(fixed)+sum((pair[bit] for pair,bit in zip(pairs,z)),())
            assert sum(a0)==k and len(a0)==len(a)+sum(z)
            D[powervec(a0)]+=(-1)**sum(z)
        T.append(D)
    @cache
    def original(d):
        r=sum(d)-n
        t=[M-H*i for i in range(r+1)]
        vals=[]
        for a in mul:
            j=sum(a)-n
            z=prod(comb(b,l)*factorial(l) for b,l in zip(d,a))
            if not z:vals.append(0);continue
            assert r>=j
            vals.append(Fraction(z*H**(j+1),prod(t[r-j:])))
        return vals
    C=[]
    for D in T:
        v=[0]*len(mul)
        for d,sgn in D.items():
            for j,q in enumerate(original(d)):
                if q:v[j]+=sgn*q
        b=lcm(*(q.denominator for q in v))
        C.append([int(q*b) for q in v])
    rank=fmpz_mat(C).rank()
    dim=len(C)-rank
    val=base(p,H,M,k)+dim
    assert (dim,val)==expected,(p,H,M,k,dim,val)
    print("Signed sums p H M k N tests columns rank h Delta",p,H,M,k,n,len(C),len(mul),rank,dim,val)

clipping()
for p,H in ((3,13),(4,9),(5,11),(8,7)):
    m=2*p
    assert gcd(m,H)==1 and (p-1)*H-2*m>max(m,H)
    k=4*p+12
    check(p,H,m,k,p+1,(1,base(p,H,m,k)+1))
for p,H in ((2,11),(4,7),(5,8)):
    m=2*p+1
    check(p,H,m,4*p+8,p+1,(1,0))
for p,H,t in ((6,19,11),(7,12,3),(8,10,11),(9,16,10),(10,19,10)):
    m=2*p-3
    assert gcd(m,H)==1 and (p-4)*H-2*m>max(m,H)
    k=4*p+1+{6:11,7:9,8:9,9:10,10:10}[p]
    check(p,H,m,k,p+1,(0,t))

# Formal cutoff n-1, including the nonadmissible p=3 at (8,5).
for M,H,r in [(6,7,5),(8,5,1),(7,13,11),(8,13,33),(18,13,55),(15,13,14)]:
    n=(M+1)//2
    check(n-1,H,M,2*M+9+M%2,n,(r,0))

# Supplement to the 18 signed tests: form S+Y_p directly, including H=4.
# Each row uses the SAME clearing factor floor(k/2)! H^floor(k/2).
# Check the multinomial formula independently via a coefficient recurrence.
def original_grid(p,H,M,k):
    assert (M-p-1)*H-2*M>max(M,H) and gcd(H,M)==1
    @cache
    def tuples(x,h):
        if h<2:return [()] if x==0 else []
        return [u+(i,) for i in range(0,x//h+1) for u in tuples(x-i*h,h-1)]
    @cache
    def recurrence(u):
        if not any(u):return Fraction(1)
        i=next(i for i,m in enumerate(u) if m)
        v=u[:i]+(u[i]-1,)+u[i+1:]
        return recurrence(v)*(Fraction(M,H)-sum(v))/u[i]
    @cache
    def cf(u):
        v=sum(u)
        val=prod(M-H*i for i in range(v))*factorial(k//2)//prod(factorial(i) for i in u)*H**(k//2-v)
        assert val==recurrence(u)*factorial(k//2)*H**(k//2)
        return val
    P=tuples(k,H)
    index={v:i for i,v in enumerate(P)}
    V=[]
    for w in range(k+1):
        for z in tuples(w,H):
            if sum(z)>p and w>k-M-1:continue
            row=[0]*len(P)
            for u in tuples(k-w,H):
                row[index[tuple(i+j for i,j in zip(u,z))]]=cf(u)
            if any(row):V.append(row)
    rank=fmpz_mat(V).rank()
    expected=int(k==4*p+4+4*max(0,2*p+2-M))
    print("Original rows p H M k rows cols rank h",p,H,M,k,len(V),len(P),rank,len(P)-rank)
    assert len(P)-rank==expected

for p,H,M in [(2,4,13),(2,11,5),(3,8,7),(3,13,6),(4,9,8)]:
    k=4*p+4+4*max(0,2*p+2-M)
    for j in (k-1,k):original_grid(p,H,M,j)
