"""Additional small scalar tests from centered moments, with Newton expansion
of the elementary functions. The quadratic-column recurrence is not used
to compute the integer. Compare with the shifted modular implementation.
"""
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/"limit.py"))
from math import prod,factorial
from functools import cache
from collections import Counter
from math import comb
from fractions import Fraction
@cache
def part(w,a,b):
    if w==0:return ((),)
    return tuple((i,)+t for i in range(a,min(b,w)+1) for t in part(w-i,i,b))

worker=run_path(str(here/'factor200.py'))
def exact(H,M,Q,cap):
    R=H*M-H-M-Q
    D,S=H*M,H+M
    @cache
    def mom(t):
        if t==():return factorial(R)**2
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
        answer,rem=divmod(ans,v*(R-v+1))
        assert not rem
        return answer

    for l in range(1,cap+1):
        a,b=divmod(R-l,2)
        t=(2,)*(a-b)+(3,)*b
        total=Fraction(0)
        for i in range(l+1):
            for m in part(i,2,i):
                mult=prod(factorial(k) for k in Counter(m).values())*prod(m)
                coeff=Fraction(comb(H-i,l-i)*(-1)**(i-len(m))*H**len(m),mult)
                total+=coeff*mom(tuple(sorted(t+m)))
        result=total/factorial(R)
        assert result.denominator==1 and result
        yield int(result)
    mom.cache_clear()
import argparse
parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument("--extended",action="store_true",help="Test every orientation with r <= 40")
extended=parser.parse_args().extended
n=cases=bits=0
seen=set()
for H,M,Q,cap in worker['factors']():
    r=H*M-H-M-Q
    if r>40 or (not extended and (r,H>M) in seen):continue
    seen.add((r,H>M))
    ints=list(exact(H,M,Q,cap))
    values=[v%prime for v in ints for prime in [worker['P'],worker['R']]]
    assert values==list(worker['shifted'](H,M,Q,cap))
    n+=len(ints)
    cases+=1
    bits=max(bits,*[v.bit_length() for v in ints])
if extended:
    print("All factors at r <= 40, scalars, reductions, maximum bits",cases,n,2*n,bits)
    assert (cases,n,bits)==(920,9981,303)
else:
    print("One factor per (r, orientation) at r <= 40, scalars, reductions, maximum bits",cases,n,2*n,bits)
    assert (cases,n,bits)==(32,260,213)
