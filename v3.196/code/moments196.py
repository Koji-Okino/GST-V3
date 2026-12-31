"""Exact rational eighth-coefficient minors from v3.184 (9), without a quadratic recurrence."""
from functools import cache
from math import comb,factorial
from pathlib import Path
from runpy import run_path
from flint import fmpq, fmpq_mat
base=Path(__file__).resolve().parent
run_path(str(base/'limit.py'))

# In a homogeneous expression of weight r the total number of M1's
# follows from the remaining factors. In expansions set M1=1.
def parts(w,low,cap):
    if w==0:yield ()
    for i in range(low,min(w,cap)+1):
        for t in parts(w-i,low,i):
            yield (i,)+t
def lists(low,limit):
    return [x for w in range(limit+1) for x in parts(w,low,w)]
def centered(parts):
    a={():1}
    for n in parts:
        b={}
        for t,v in a.items():
            b[t]=b.get(t,0)+v*(1-n)*(-1)**n
            for k in range(2,n+1):
                key=tuple(sorted(t+(k,)))
                b[key]=b.get(key,0)+v*comb(n,k)*(-1)**(n-k)
        a=b
    return a

def minor(e,m,r,mask):
    # Lambda_l = t X^l p_l corresponds to m M_l in [6, (8)].
    @cache
    def moment(t):
        if not t:return 1
        if t[0]==1:return m*(r-sum(t)+1)*moment(t[1:])
        j=t[-1]-1
        tail=t[:-1]
        def M(t):return moment(tuple(sorted(t)))
        v=(e*m+r-j*(e+m))*M(tail+(j,))
        for a in range(1,j):
            v+=e*M(tail+(a,j-a))
        for b,k in enumerate(tail):
            v-=m*k*M(tail[:b]+tail[b+1:]+(j+k,))
        return v
    # Delete ones by h_0=XY and restore the unshifted normalization.
    # For k positive parts s>=2 of total weight z, the normalized
    # top value is moment(s)*(r-z)!/(m^k*r!).
    @cache
    def entry(t):
        v=0
        for factors,c in centered(t).items():
            v+=c*moment(factors)*factorial(r-sum(factors))*m**(r//2-len(factors))
        return fmpq(v,m**(r//2)*factorial(r))
    rows=[t for t in lists(3,13) if (r-7-sum(t))%2==0][:17]
    mat=[]
    for bit,t in enumerate(rows):
        if mask>>bit &1:
            row=t+(2,)*((r-7-sum(t))//2)
            mat.append([entry(tuple(sorted(row+v))) for v in lists(2,7)])
    assert len(mat)==15 and all(len(a)==15 for a in mat)
    D=fmpq_mat(mat).det()
    moment.cache_clear()
    entry.cache_clear()
    return D
count=0
with (base.parent/'data'/'cert8.tsv').open(encoding='ascii') as f:
    next(f)
    for line in f:
        fields=line.split()
        if int(fields[5])>48:continue
        e,m,q,i,j,r,k,mask,d1,d2=map(int,fields)
        D=minor(e,m,r,mask)
        assert D
        for p,d in ((1000000007,d1),(998244353,d2)):
            assert int(D.numerator)*pow(int(D.denominator),-1,p)%p==d,(e,m,r,p)
        count+=1
assert count==32
print("Rational determinants through r=48, both residues matched:",count)

# Additional check using v3.190 (5) directly. Center only the row
# factors. Replace columns by the corresponding shifted means, a
# unitriangular change. Work modulo the product until elimination.
import itertools,math,functools,collections
from flint import nmod_mat
p1,p2=1000000007,998244353
Z=p1*p2
inv=[0]+[pow(i,-1,Z) for i in range(1,61)]
def choices(floor,cap,par):
    a=[]
    for count in range(1+cap//floor):
        for parts in itertools.combinations_with_replacement(range(floor,cap+1),count):
            if sum(parts)<=cap and (par==2 or sum(parts)%2==par):
                a.append(parts[::-1])
    return sorted(a,key=lambda u:(sum(u),u))
C=choices(2,7,2)
assert len(C)==15
R=[choices(3,13,t)[:17] for t in range(2)]
@functools.cache
def insert(x,t):
    return tuple(sorted(t+(x,),reverse=True)) if x>=2 else t
@functools.cache
def row_terms(t):
    if not t:return {():1}
    s=t[0]
    a=collections.Counter()
    for tail,v in row_terms(t[1:]).items():
        for i in range(s+1):
            a[insert(i,tail)]+=v*math.comb(s,i)*(-1)**(s-i)
    return {k:v for k,v in a.items() if v}
@functools.cache
def coeff(mask,r):
    out=[]
    for bit,T in enumerate(R[1-r%2]):
        if (mask >> bit)&1:
            k=(r-7-sum(T))//2
            values=collections.Counter()
            for S,v in row_terms(T).items():
                for i in range(k+1):
                    values[S+(2,)*i]+=v*math.comb(k,i)*(-1)**(k-i)
            out.append([(s,x) for s,x in values.items() if x])
    return out
def check(e,m,q,i,j,r,k,mask,d1,d2):
    N=e*m
    s=e+m
    @functools.cache
    def G(t):
        if not t:return 1
        h=t[0]-1
        b=t[1:]
        # Equation (5), including every occurrence in the last sum.
        v=(N+r-h*s)*G(insert(h,b))
        for a in range(1,h):
            v+=N*G(insert(a,insert(h-a,b)))
        for l,c in collections.Counter(b).items():
            ix=b.index(l)
            v-=l*c*G(insert(l+h,b[:ix]+b[ix+1:]))
        assert 1<=r+1-sum(t)<=60
        return v*inv[r+1-sum(t)]%Z
    # Use shifted columns, a triangular change of basis of determinant +1.
    U=[]
    for a in coeff(mask,r):
        for c in C:
            U.append(sum(x*G(tuple(sorted(t+c,reverse=True))) for t,x in a)%Z)
    for p,d in [(p1,d1),(p2,d2)]:
        assert int(nmod_mat(15,15,[u%p for u in U],p).det())==d
    G.cache_clear()

count=0
with (base.parent/'data'/'cert8.tsv').open(encoding='ascii') as f:
    next(f)
    for line in f:
        fields=line.split()
        if int(fields[5])<=60:
            check(*map(int,fields))
            count+=1
assert count==139
print("Shifted-column determinants through r=60, both residues matched:",count)
