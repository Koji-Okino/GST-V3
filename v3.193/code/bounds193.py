"""Exhaust short parameter ranges and check the cost identities exactly."""
from pathlib import Path
from runpy import run_path
from math import comb
run_path(str(Path(__file__).resolve().with_name("limit.py")))

def V(n):return (3*n**3+2*n**2+5*n-4)//2
def B(n):return 1+n*(3*n+1)//2

tests=0
for n in range(1,501):
    b=B(n)
    assert b==n*(n+2)+comb(n-min(2,n)+1,2)
    assert V(n)==n+(n+1)*(b-1)-n*(n-1)-2
    assert V(n)>=max(n+2*(b-2),b,n*(n+2)+comb(n,2))
    assert V(n+1)*n>V(n)*(n+1)
    for j in range(1,n):
        i=(b-1)//(j+1)-1
        assert i>0 and (i+1)*(j+1)<b<=(i+2)*(j+1)
        assert i*(j+1)*(j+2)+2*j+n<=V(n)
        tests+=1
    if n<=7:
        print(n+1,b,n+2*(3*n*(3*n+1)//2)**2,n+9*(b-1)**2//16,V(n))
print("Bound checks through n=500, mixed maxima",tests)
from math import gcd
nr=0
for n in range(1,8):
    for e in range(n*(n+2),n*(n+2)+5):
        for m in range(e+1,e+7):
            if gcd(e,m)!=1:continue
            for i in range(1,min(m,2*n+2)):
                for j in range(1,min(e,2*n+2)):
                    k=(i+1)*(j+1)
                    if e*m-e-m-i*e-j*m<=m or k<=n:continue
                    z={b*m+a*e for a in range(i+1) for b in range(j+1) if a+b}
                    z.update({e*m-x for x in z})
                    assert len(z)>=3*n-1 or m>=n+i*(j+1)*(j+2)+2*j
                    nr+=1
print("Explicit subset sums",nr)
