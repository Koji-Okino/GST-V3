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
bound=70
inv=[0]+[pow(i,-1,Z) for i in range(1,bound+1)]

def choices(floor,cap,par):
    a=[]
    for count in range(1+cap//floor):
        for parts in combinations_with_replacement(range(floor,cap+1),count):
            if sum(parts)<=cap and (par==2 or sum(parts)%2==par):
                a.append(parts[::-1])
    return sorted(a,key=lambda u:(sum(u),u))
C=choices(2,10,2)
assert len(C)==42
R=[choices(3,22,(t+10)%2)[:56] for t in range(2)]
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
            k=(r-10-sum(T))//2
            values=Counter()
            assert k>=0 and (r-10-sum(T))%2==0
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
    assert mask.bit_count()==42 and mask>>56==0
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
    assert len(U)==42*42
    for p,d in [(p1,d1),(p2,d2)]:
        assert int(nmod_mat(42,42,[u%p for u in U],p).det())==d!=0

cases=[]
for file in sorted((here.parent/'data').glob('eleven*.tsv')):
    with file.open('rb') as rows:
        for line in rows:
            fields=line.split()
            if int(fields[5])<=bound:cases.append(tuple(map(int,fields)))
assert len(cases)==6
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
    determinant=int(fmpz_mat(42,42,entries).det())
    assert determinant
    for p,d in ((p1,d1),(p2,d2)):
        assert determinant%p==d*pow(scale,42,p)%p
    return abs(determinant).bit_length()

# The graph grows with r. Run both tests together in increasing weight.
bits=[]
for case in sorted(cases,key=lambda t:t[5]):
    check(*case)
    bits.append(integer_lift(*case))
assert min(bits)>0
print("Integer lifts of scaled minors, reductions checked, largest bit length:",len(bits),2*len(bits),max(bits))

print("Direct shifted moments through r=70 at both primes:",len(cases))
print("Masks tested:",sorted({case[7] for case in cases}))
node.cache_clear()
graph.clear()
build.cache_clear()

