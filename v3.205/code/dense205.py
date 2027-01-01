"""Upper certificates from the Laurent ideal and integer gap posets."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from functools import cache
from collections import Counter
from math import prod, factorial, gcd
from flint import nmod_mat
PRIME = 1000003
assert all(PRIME % k for k in range(2,1001))

def gaps(degrees):
    ok=[True]
    for n in range(1,min(degrees)*max(degrees)+1):
        ok.append(any(n>=d and ok[n-d] for d in degrees))
        if len(ok)>=min(degrees) and all(ok[-min(degrees):]): break
    else: raise ArithmeticError("conductor")
    gaps=[i for i,b in enumerate(ok) if not b]
    up=[sum(1<<j for j,y in enumerate(gaps) if y>=x and ok[y-x]) for x in gaps]
    down=[sum(1<<j for j,b in enumerate(up) if (b>>i)&1) for i in range(len(gaps))]
    @cache
    def count(mask):
        if not mask: return 1
        i=max((j for j in range(len(gaps)) if (mask>>j)&1),
              key=lambda j:(mask&down[j]).bit_count()*(mask&up[j]).bit_count())
        return count(mask&~up[i])+count(mask&~down[i])
    return len(gaps),count((1<<len(gaps))-1)

def upper(degrees):
    e,*rest=sorted(degrees)
    @cache
    def mons(w,lo=2):
        if w==0: return [()]
        return [(j,)+a for j in range(lo,min(w,e)+1) for a in mons(w-j,j)]
    @cache
    def relation(d,k):
        h=k//2
        def coefficient(a):
            n=len(a)
            c=factorial(h)//prod(factorial(i) for i in Counter(a).values())
            return c*e**(h-n)*prod(d-e*i for i in range(n))%PRIME
        return [(a,coefficient(a)) for a in mons(k)]
    hist=[]
    for w in range(160):
        index={a:i for i,a in enumerate(mons(w))}
        rows=[(d,k,b) for d in rest for k in range(d+1,min(w,d+e-1)+1) for b in mons(w-k)]
        A=nmod_mat(len(rows),len(index),PRIME)
        for i,(d,k,b) in enumerate(rows):
            for a,c in relation(d,k):
                A[i,index[tuple(sorted(a+b))]]=c
        hist.append(len(index)-A.rank())
        if len(hist)>=e and not any(hist[-e:]): return hist[:-e]
    raise ArithmeticError("no zero block")

def verify(degrees):
    assert gcd(*degrees)==1
    g,L=gaps(degrees)
    C=upper(degrees)
    assert sum(C)==L
    print('degrees',*degrees,'g',g,'length',L,'top',len(C)-1,'last',C[-1],'C',*C,flush=True)
    return C
if __name__=='__main__':
    cases=[(6,13,14),(7,13,25),(8,9,11),(7,8,11),(7,9,15),
           (7,8,10),(7,8,12),(5,11,13),(13,5,14),(16,5,18),
           (5,6,7,8,9),(6,8,9,11),(6,10,15)]
    for d in cases: verify(d)
    print('Laurent upper bounds meet gap counts',len(cases))
