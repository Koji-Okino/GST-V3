"""Rational ranks of all monomial multiples of the new relations."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from base import Poly,x,character
from itertools import combinations
from math import factorial,prod
from functools import cache
from flint import fmpz_mat

@cache
def parts(n,m,k):
    if k==0:return ((),) if n==0 else ()
    if n<2*k or n>m*k:return ()
    return tuple((a,)+v for a in range(max(2,(n+k-1)//k),m+1) for v in parts(n-a,a,k-1))

def run(r,i):
    j=len(r)
    m=r[0]+1
    assert r[i-1]>=r[i]+2 and j>=i+2
    D=lambda h:h+sum(r[:h])
    a=tuple(t-2 for t in r[:i])+r[i:]
    b=tuple(t for t in a[:-1]+(a[-1]-1,) if t)
    R=character(r)
    loss=x**D(i)*(character(a)-character(b))
    out=Poly([])
    count=0
    for k in range(i+j,sum(r)+1):
        for n in range(2*k,R.degree()+1):
            mon=parts(n,m,k)
            loc={t:d for d,t in enumerate(mon)}
            if not mon:continue
            def rows(w,h,l=0):
                coeff={}
                for t in parts(w,m,h):
                    den=prod(factorial(t.count(a)) for a in set(t))
                    num=sum(prod(u) for u in combinations(t,l))*factorial(h-l)*factorial(l)
                    assert num%den==0
                    coeff[t]=num//den
                if not coeff:return
                for tail in parts(n-w,m,k-h):
                    row=[0]*len(mon)
                    for t,c in coeff.items():row[loc[tuple(sorted(t+tail,reverse=True))]]=c
                    yield row
            add=[row for h in range(i+j,k+1) for row in rows(D(i)+D(h-i)-2*i,h,2*i)]
            if not add:continue
            raw=[row for h in range(2,k+1)
                 for w in range(D(h)+1,min(n-2*(k-h),m*h)+1)
                 for row in rows(w,h)]
            diff=fmpz_mat(raw+add).rank()-(fmpz_mat(raw).rank() if raw else 0)
            if diff:print('i j degree weight rank gain',i,j,k,n,diff)
            count+=1
            out[n]=out[n]+diff
    assert loss==out
    print('rows',r,'bidegrees',count,'R loss C',R(1),out(1),R(1)-out(1))

if __name__=='__main__':
    for r,i in [((4,2,1,1),1),((4,4,2,1,1),2),((4,4,4,2,1,1),3),
                ((6,4,1,1,1),1),((6,2,1,1),1)]:
        run(r,i)
