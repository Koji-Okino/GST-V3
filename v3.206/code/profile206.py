"""Exhaustive small semigroups, a direct antichain count and two character formulas."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name('limit.py')))
from collections import Counter
from functools import cache
from math import prod
from flint import fmpz_poly as Poly

x = Poly([0,1])

def tree(limit,G=()):
    yield G
    if len(G)>=limit:return
    for f in range(max(G,default=0)+1,2*len(G)+2):
        if all(i in G or f-i in G for i in range(1,f//2+1)):
            yield from tree(limit,G+(f,))

def data(G):
    S=[j for j in range(max(G,default=-1)+2) if j not in G]
    jumps=tuple(b-a-1 for a,b in zip(S,S[1:]))
    rows=tuple(sorted((i for i in jumps if i),reverse=True))
    cols=tuple(sum(r>=j for r in rows) for j in range(1,max(rows,default=0)+1))
    arf=all(a+b-c not in G for i,a in enumerate(S) for b in S[:i+1]
            for c in S if c<=b)
    return S,jumps,rows,cols,arf

def anti(G):
    # Difference of two selected gaps must again be a gap.
    masks=[sum(1<<j for j in range(i) if a-G[j] in G) for i,a in enumerate(G)]
    @cache
    def dp(bits):
        if bits==0:return Poly([1])
        i=bits.bit_length()-1
        return dp(bits^(1<<i))+x*dp(bits&masks[i])
    return dp((1<<len(G))-1)

@cache
def gaussian(n,j):
    if j<0 or j>n:return Poly([])
    if j==0 or j==n:return Poly([1])
    return gaussian(n-1,j-1)+x**j*gaussian(n-1,j)

@cache
def character(r):
    h=[Poly([1])]
    for i,a in reversed(list(enumerate(r))):
        v=[Poly([]) for _ in range(a+1)]
        delta=a-(r[i+1] if i+1<len(r) else 0)
        for b,G in enumerate(h):
            for j in range(delta+b+1):
                v[j]+=x**(j*(a+2-delta-b))*gaussian(delta+b,j)*G
        h=v
    return sum(h,Poly([]))

@cache
def factors(l):
    # The recurrence of Feigin and Feigin, with zero capacities discarded.
    if not l:return (Poly([1]),)
    rest=l[1:]
    lower=tuple(sorted((l[0]-1,)+rest,reverse=True))
    A=factors(rest)
    B=factors(tuple(a for a in lower if a))
    v=[Poly([]) for _ in range(1+len(B))]
    for k,f in enumerate(A):v[k]+=x**k*f
    for k,f in enumerate(B):v[k+1]+=x**2*f
    return tuple(v)

def top(r):
    return (sum((a+2)**2//4 for a in r),
            prod(n+1 for a,n in Counter(r).items() if a%2 and a>1))

def main():
    total=Counter();arfs=Counter();monotone=Counter();reached=Counter()
    for G in tree(14):
        g=len(G)
        S,j,r,l,arf=data(G)
        H=character(r)
        assert H==sum(factors(l),Poly([])),(G,l,H,factors(l))
        t,c=top(r)
        assert (H.degree(),int(H[t]))==(t,c)
        assert not g or t<=(g+2)**2//4
        if g>=4:assert (t==(g+2)**2//4)==(r==(g,))
        F=anti(G)
        U=prod(a+1 for a in l)
        assert 0<F(1)<=U==H(1)<=2**g
        if arf:
            assert j==r
            assert F==prod((1+a*x for a in l), start=Poly([1]))
        if j!=r:assert F(1)<U
        assert (F(1)==U)==arf
        total[g]+=1; arfs[g]+=arf;monotone[g]+=(j==r);reached[g]+=(F(1)==U)
    print("genus  semigroups  nonincreasing  Arf  upper-equality")
    for i in sorted(total):print(i,total[i],monotone[i],arfs[i],reached[i])
    print("Totals",*(sum(a.values()) for a in (total,monotone,arfs,reached)))
    for G in [(1,2,3,5,7),(1,2,3,4,6,7,9,11),tuple(range(1,10))]:
        S,j,r,l,arf=data(G)
        print("Gaps",G,"Arf",arf,"rows",r,"columns",l)
        print("Antichains",anti(G),"upper",character(r))
if __name__=='__main__':main()
