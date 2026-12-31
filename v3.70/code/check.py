"""Exact checks for GST v3.70. Run with python3, without -O."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(i for i in (soft,hard,27500000000) if i>=0),hard))
if not __debug__: raise RuntimeError("Assertions must be enabled")
from itertools import combinations as comb, permutations, product
from collections import Counter
import sympy as s
V=tuple(range(5))
E=list(comb(V,2))
S=[(i,) for i in V]+E
def edge(i,j): return tuple(sorted((i,j)))
def factors(i,j):
    return Counter(t for t in S if (i in t)==(j in t))
a=s.symbols("a:5")
m=sum(a)
degree={t:(a[t[0]] if len(t)==1 else m-sum(a[k] for k in t)) for t in S}
for i,j in E:
    assert s.expand(sum(degree[t] for t in factors(i,j))-3*m)==0
assert s.expand(sum(degree.values())-7*m)==0
print("10 saturated edge degrees and total split degree: PASS")
x=s.symbols("x:5")
for i,j,k,l in comb(V,4):
    d=lambda u,v:x[v]-x[u]
    assert s.expand(d(i,k)*d(j,l)-d(i,j)*d(k,l)-d(i,l)*d(j,k))==0
    t,=set(V)-{i,j,k,l}
    R=Counter({u: (1+int(t in u) if len(u)==1 else int(t in u)) for u in S})
    for b,c,e in [(j,k,l),(k,j,l),(l,j,k)]:
        assert factors(i,b)+factors(c,e)==R+Counter({edge(i,b):2,edge(c,e):2})
print("5 difference identities and 15 matching factorizations: PASS")
counts=Counter()
for order in permutations(V):
    cross=Counter()
    for i,j,k,l in comb(order,4):
        cross.update([edge(i,k),edge(j,l)])
    diagonals={edge(order[i],order[(i+2)%5]) for i in V}
    assert set(cross)==diagonals and set(cross.values())=={2}
    for bits in product(range(2),repeat=5):
        allowed=all((sum(bits)-bits[i]-bits[j])%2==0 for i,j in diagonals)
        assert allowed==(not any(bits))
        counts[allowed]+=1
print("120 orders, 3840 parity tests, admissible:",counts[True])
def partitions(q,k=5,lo=1):
    if k==1:
        if q>=lo: yield (q,)
        return
    for h in range(lo,q//k+1):
        for rest in partitions(q-h,k-1,h): yield (h,)+rest
tested=bounded=even=placements=0
for m in range(1,61):
    n=3*m
    old=[]; new=[]
    for v in partitions(m):
        tested+=1
        if all(2*(v[i]+v[j])<=m for i,j in E):
            old.append(v)
            bounded+=1
            valid=all(h%2==0 for h in v)
            for order in permutations(V):
                passes=all((m-v[order[i]]-v[order[(i+2)%5]])%2==0 for i in V)
                assert passes==valid
                placements+=1
            if valid:
                even+=1
                new.append(v)
    assert bool(new)==(n%6==0 and n>=30 and n!=42)
    if n==15: assert old==[(1,)*5] and not new
    if n==30: assert new==[(2,)*5]
    if n in (15,18,21,24,27,30,36,42,48,54,60):
        print(f"n={n}: sorted profiles before={len(old)}, after={len(new)}")
assert (tested,bounded,even,placements)==(68110,2001,160,240120)
print("Sorted positive profiles enumerated through n=180:",tested)
print("Pair bound:",bounded,"Also even:",even)
print("Label orders checked across bounded profiles:",placements)
print("Degree-level checks for m=1 through 60: PASS")
seeds={5:(1,1,1,1,1),6:(1,1,1,1,2),8:(1,1,2,2,2),9:(1,2,2,2,2),12:(2,2,2,3,3)}
assert {q%5 for q in seeds}==set(V)
for q,u in seeds.items():
    assert sum(u)==q and 2*sum(u[-2:])<=q
    assert q-5<5 or q-5==7
print("All five seeds and residue classes: PASS")
