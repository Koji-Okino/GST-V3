"""The finite comparison in Theorem 2, also by iterative descent."""
from pathlib import Path
from runpy import run_path
from math import isqrt
from functools import cache
run_path(str(Path(__file__).resolve().with_name("limit.py")))

def direct(n):
    B=1+n*(3*n+1)//2
    for e in range(n+2,2*n+1):
        for J in range(2,n+1):
            j=J-1
            c=max((e-n)//2,1+min((e-n-2+j)//2,(e-J)//4))
            for i in range(n//J,(B-1)//J):
                z=(i-n//J)//(e-J)
                p=i-z*(e-J)
                g=(p+c-1)//c
                assert j<n and 2*c<=e-j and (p+1)*J>n and (i+1)*J<B
                assert 2*(z*e+p)<B+4*n
                assert 2*(B+7*n-z*e)>B+10*n+2*p>2*e
                yield (e,J,i), z*e+3*p+2*g*j+n+2-B

def iterative(n):
    B=n*(n+2)+(n-1)*(n-2)//2
    for j in range(1,n):
        for e in range(2*n,n+1,-1):
            c=max(s for s in range(1,e) if 2*s+n<=e or
                  (2*s+n<=e+j and 4*(s-1)+j+1<=e))
            for A in range(1,B):
                if A*(j+1)>=B: break
                if A*(j+1)<=n: continue
                t=A-1
                cost=n+2
                while (t+1-e+j+1)*(j+1)>n:
                    cost+=e
                    t-=e-j-1
                cost+=3*t
                while t>0:
                    t-=c
                    cost+=2*j
                yield (e,j+1,A-1),cost-B

maxima=[]
count=0
for n in range(8,21):
    row=dict(direct(n))
    assert row==dict(iterative(n))
    maxima.append(max(row.values()))
    count+=len(row)
    assert maxima[-1]<=7*n
assert maxima==[4,-1,-2,-9,-26,-36,-42,-54,-80,-95,-106,-123,-158] and count==142995
print('Maxima',*maxima)
print('States by two methods',count)
for n in range(8,10001):
    w=n*(n+2)
    B=1+n*(3*n+1)//2
    assert 3*w*n+4*w+2*n*(n+4)<=2*n*(B+7*n)
    assert w*n+4*w+(3*n+2)*n<=(B+7*n)*n
    if n>=21:assert B+44*n+4<=2*(B+7*n)
    assert (n+1)*2*n>=B
print('Large e and cost estimates through n=10000')

@cache
def profiles(w,part):
    if not w:return [()]
    if not part:return []
    return [(k,)+t for k in range(w//part+1) for t in profiles(w-part*k,part-1)]
# Shortest-monomial grouping costs. Check arbitrary partitions through 40.
count=0
for w in range(1,41):
    for t in profiles(w,w):
        L=w-t.index(next(k for k in t if k))
        groups={}
        for l,k in enumerate(reversed(t),1):
            if k:
                a=1<<(l-1).bit_length()
                groups[a]=groups.get(a,0)+k
        cost=sum(a*(isqrt(k-1)+1) for a,k in groups.items())
        assert sum(groups)<4*L and sum(a*k for a,k in groups.items())<=2*w
        assert cost<=isqrt(8*L*w-1)+1+4*L
        count+=1
print('Dyadic assignments through weight 40',count)
