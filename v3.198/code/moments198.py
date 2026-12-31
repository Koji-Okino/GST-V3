"""Direct signed minors from v3.190 (5), without a quadratic recurrence."""
from pathlib import Path
from runpy import run_path
from math import comb
from functools import cache,lru_cache
from itertools import combinations_with_replacement
from collections import Counter
from flint import nmod_mat

here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))

p1,p2=2147483647,2147483629
Z=p1*p2
bound=64
inv=[0]+[pow(i,-1,Z) for i in range(1,bound+1)]

def choices(floor,cap,par):
    a=[]
    for count in range(1+cap//floor):
        for parts in combinations_with_replacement(range(floor,cap+1),count):
            if sum(parts)<=cap and (par==2 or sum(parts)%2==par):
                a.append(parts[::-1])
    return sorted(a,key=lambda u:(sum(u),u))
C=choices(2,9,2)
assert len(C)==30
R=[choices(3,18,(t+9)%2)[:36] for t in range(2)]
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
            k=(r-9-sum(T))//2
            values=Counter()
            assert k>=0 and (r-9-sum(T))%2==0
            for S,v in row_terms(T).items():
                for i in range(k+1):
                    values[S+(2,)*i]+=v*comb(k,i)*(-1)**(k-i)
            out.append([(s,x) for s,x in values.items() if x])
    return out

# Keep one reduction graph across input triples. Node zero represents a pure power
# of M_1. Split the largest part and collect repeated contractions in M coordinates.
graph=[None]
@cache
def node(t):
    if not t:
        return 0
    h=t[0]-1
    b=t[1:]
    base=node(insert(h,b))
    split=tuple(node(insert(a,insert(h-a,b))) for a in range(1,h))
    join=[]
    for l,c in Counter(b).items():
        ix=b.index(l)
        join.append((l*c,node(insert(l+h,b[:ix]+b[ix+1:]))))
    graph.append((h,sum(t),base,split,join))
    return len(graph)-1

@lru_cache(maxsize=1)
def build(mask,r):
    assert mask.bit_count()==30 and mask>>36==0
    return [[(x,node(tuple(sorted(t+c,reverse=True)))) for t,x in a]
            for a in coeff(mask,r) for c in C]

def check(e,m,q,i,j,r,k,mask,d1,d2):
    assert r==e*m-e-m-q==i*e+j*m and k==(i+1)*(j+1)
    N=e*m
    s=e+m
    table=build(mask,r)
    G=[1]
    for h,w,base,split,join in graph[1:]:
        v=(N+r-h*s)*G[base]+N*sum(G[b] for b in split)
        for c,b in join:
            v-=c*G[b]
        G.append(v*inv[1+r-w]%Z)
    U=[sum(x*G[b] for x,b in a)%Z for a in table]
    assert len(U)==30*30
    for p,d in [(p1,d1),(p2,d2)]:
        assert int(nmod_mat(30,30,[u%p for u in U],p).det())==d!=0

cases=[]
cert=here.parent/'data'/'ten.tsv'
with cert.open('rb') as rows:
    for line in rows:
        fields=line.split()
        if int(fields[5])<=bound:cases.append(tuple(map(int,fields)))
assert len(cases)==9

# Integer lift of the padded moments. The weight of every predecessor in
# the graph is strictly smaller. The divisions along a path therefore use
# distinct factors of r!, and r! times every padded entry is integral.
from flint import fmpz_mat
from math import factorial
def integer_lift(e,m,q,i,j,r,k,mask,d1,d2):
    table=build(mask,r)
    scale=factorial(r)
    H=[scale]
    for h,w,base,split,join in graph[1:]:
        assert 1 <= w <= r
        acc=(e*m+r-h*(e+m))*H[base]+e*m*sum(H[b] for b in split)
        acc-=sum(c*H[b] for c,b in join)
        value,rem=divmod(acc,r+1-w)
        assert not rem
        H.append(value)
    entries=[sum(c*H[b] for c,b in row) for row in table]
    determinant=int(fmpz_mat(30,30,entries).det())
    assert determinant
    for p,d in ((p1,d1),(p2,d2)):
        assert determinant%p==d*pow(scale,30,p)%p
    return abs(determinant).bit_length()

# The graph grows with r. Run both tests together in increasing weight.
bits=[]
for case in sorted(cases,key=lambda t:t[5]):
    check(*case)
    bits.append(integer_lift(*case))
assert max(bits)==9330
print("Integer lifts of scaled minors, reductions checked, largest bit length:",len(bits),2*len(bits),max(bits))

print("Direct shifted moments through r=64 at both primes:",len(cases))
print("Masks tested:",sorted({case[7] for case in cases}))
node.cache_clear()
graph.clear()
build.cache_clear()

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
                hcf=gcd(*row) or 1
                rows.append([x//hcf for x in row])
    # Select pivot rows/columns over a prime field and certify every dependence
    # on those rows by solving over Q and checking all coordinates exactly.
    mod=nmod_mat([[x%p1 for x in a] for a in rows],p1)
    def pivots(A):
        B,r=A.rref()
        return [next(j for j in range(B.ncols()) if B[i,j]) for i in range(r)]
    I=pivots(mod.transpose())
    R=[i for i in range(len(rows)) if i not in I]
    if R:
        J=pivots(mod)
        def extract(ids):
            return fmpz_mat([[rows[i][j] for i in ids] for j in J])
        coef=extract(I).solve(extract(R))
        assert coef.transpose()*fmpz_mat([rows[i] for i in I])==fmpz_mat([rows[i] for i in R])
        for n,i in enumerate(R):
            if i<len(rows)-1 and I[-1]==len(rows)-1: assert not coef[len(I)-1,n]
    return len(rows)-1 in R


for h in [10]:
    count=hits=0
    for e in range(h+1,h+5):
        for m in range(e+1,18):
            if gcd(e,m)!=1:continue
            for q in range(m+1,29-h):
                if any((q-v)%e==0 for v in range(0,q+1,m)):continue
                r=e*m-e-m-q
                i,j=next(((r-t)//e,t//m) for t in range(0,r+1,m) if (r-t)%e==0)
                result=dependent(e,m,q,h)
                assert result==((i+1)*(j+1)<h)
                count+=1
                hits+=result
    assert (count,hits)==(41,3)
    print('Index',h,'direct ideal tests',count,'dependent',hits,'independent',count-hits)
