"""Direct signed minors from v3.190 (5), without a quadratic recurrence."""
from pathlib import Path
from runpy import run_path
from math import comb
from functools import cache
from itertools import combinations_with_replacement
from collections import Counter
from flint import nmod_mat

here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
source=run_path(str(here/'screen9.py'))
p1,p2=1000000007,998244353
Z=p1*p2
bound=60
inv=[0]+[pow(i,-1,Z) for i in range(1,bound+1)]

def choices(floor,cap,par):
    a=[]
    for count in range(1+cap//floor):
        for parts in combinations_with_replacement(range(floor,cap+1),count):
            if sum(parts)<=cap and (par==2 or sum(parts)%2==par):
                a.append(parts[::-1])
    return sorted(a,key=lambda u:(sum(u),u))
C=choices(2,8,2)
assert len(C)==22
R=[choices(3,15,t)[:26] for t in range(2)]
@cache
def insert(x,t):
    return tuple(sorted(t+(x,),reverse=True)) if x>=2 else t

# Work in padded expressions. A factor M_1 in the row expansion joins the padding.
@cache
def row_terms(t):
    if not t:return {():1}
    s=t[0]
    a=Counter()
    for tail,v in row_terms(t[1:]).items():
        for i in range(s+1):
            a[insert(i,tail)]+=v*comb(s,i)*(-1)**(s-i)
    return {k:v for k,v in a.items() if v}

@cache
def coeff(mask,r):
    out=[]
    for bit,T in enumerate(R[r%2]):
        if (mask >> bit)&1:
            k=(r-8-sum(T))//2
            values=Counter()
            for S,v in row_terms(T).items():
                for i in range(k+1):
                    values[S+(2,)*i]+=v*comb(k,i)*(-1)**(k-i)
            out.append([(s,x) for s,x in values.items() if x])
    return out

def check(e,m,q,i,j,r,k,mask,d1,d2):
    N=e*m
    s=e+m
    @cache
    def G(t):
        if not t:return 1
        h=t[0]-1
        b=t[1:]
        v=(N+r-h*s)*G(insert(h,b))
        for a in range(1,h):
            v+=N*G(insert(a,insert(h-a,b)))
        for l,c in Counter(b).items():
            ix=b.index(l)
            v-=l*c*G(insert(l+h,b[:ix]+b[ix+1:]))
        return v*inv[r+1-sum(t)]%Z
    # Only the columns change basis. The matrix of this change is unitriangular.
    U=[]
    for a in coeff(mask,r):
        for c in C:
            U.append(sum(x*G(tuple(sorted(t+c,reverse=True))) for t,x in a)%Z)
    assert len(U)==22*22
    for p,d in [(p1,d1),(p2,d2)]:
        assert int(nmod_mat(22,22,[u%p for u in U],p).det())==d!=0
    G.cache_clear()

count=0
masks=set()
for t in source['rows']():
    if t[5]<=bound:
        check(*t)
        masks.add(t[7])
        count+=1
assert count==37
print("Direct shifted moments through r=60 at both primes:",count)
print("Masks tested:",sorted(masks))

# In a reproducible sample, replay both full matrices over the same field.
from tempfile import TemporaryDirectory
import os,subprocess
def sample(n,t):
    return n%173==0 or t[7]!=4194303 or t[6]==9 or t[5] in (42,6630)
subset=[t for n,t in enumerate(source['rows'](),1) if sample(n,t)]
with TemporaryDirectory() as d:
    exe=Path(d)/('sample.exe' if os.name=='nt' else 'sample')
    subprocess.run([os.environ.get('CXX','g++'),'-O3','-std=c++17','-DGST_COMPARE_9',
                    str(here/'other9.cpp'),'-o',str(exe)],check=True)
    inp=''.join(' '.join(map(str,t[:8]))+'\n' for t in subset)
    out=subprocess.check_output([str(exe)],input=inp.encode())
    assert list(map(int,out.split()))==[t[8] for t in subset]
print("Same-prime comparisons of full matrices, masks, signed minors:",len(subset))
print("Entries compared at",p1,len(subset)*26*22)

# Separate rational check from the defining coefficient ideal, adapted from [1].
from math import gcd, factorial, prod
from flint import fmpz_mat

@cache
def basis(e,w):
    if w==0:return [()]
    if w<2 or e<2:return []
    return basis(e-1,w)+[t+(e,) for t in basis(e,w-e)]

@cache
def series(e,u,j):
    # Multiply the entire coefficient by the nonzero integer e^w w!.
    w=u+j
    def value(t):
        d=prod(factorial(b) for b in Counter(t).values())
        return factorial(w)//d*e**(w-len(t))*prod(u-e*i for i in range(len(t)))
    return [(t,value(t)) for t in basis(e,w)]

def dependent(e,m,q,h):
    w=q+h
    pos={t:i for i,t in enumerate(basis(e,w))}
    rows=[]
    for u,stop in ((m,e-1),(q,h)):
        for j in range(1,stop+1):
            for b in basis(e,w-u-j):
                row=[0]*len(pos)
                for t,z in series(e,u,j):
                    row[pos[tuple(sorted(t+b))]]=z
                rows.append(row)
    return fmpz_mat(rows).rank()==fmpz_mat(rows[:-1]).rank()

for h in [9]:
    count=hits=0
    for e in range(h+1,h+5):
        for m in range(e+1,17):
            if gcd(e,m)!=1:continue
            for q in range(m+1,26-h):
                if any((q-v)%e==0 for v in range(0,q+1,m)):continue
                r=e*m-e-m-q
                i,j=next(((r-t)//e,t//m) for t in range(0,r+1,m) if (r-t)%e==0)
                result=dependent(e,m,q,h)
                assert result==((i+1)*(j+1)<h)
                count+=1
                hits+=result
    assert (count,hits)==(24,2)
    print('Index',h,'direct ideal tests',count,'dependent',hits,'independent',count-hits)
