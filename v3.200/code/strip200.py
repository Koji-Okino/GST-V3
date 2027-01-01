"""Centered tail ideals over the integers and checks across a larger box."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import cache
from collections import Counter
from math import gcd,prod,factorial
from flint import fmpz_mat
@cache
def parts(n,m,l=2):
    return ((),) if n==0 else tuple((i,)+u for i in range(l,min(m,n)+1) for u in parts(n-i,m,i))
@cache
def coeffs(n,m,a):
    return [(u,prod(a-i*m for i in range(len(u)))*m**(n-len(u))*factorial(n)//prod(factorial(w) for w in Counter(u).values())) for u in parts(n,m)]
def direct(m,H,w):
    ix={u:i for i,u in enumerate(parts(w,m))}
    rows=[]
    for a in (H,2*H-m):
        for n in range(a+1,min(w,a+m)+1):
            for p in parts(w-n,m):
                rows.append([(ix[tuple(sorted(p+u))],c) for u,c in coeffs(n,m,a)])
    mat=fmpz_mat(len(rows),len(ix))
    for i,row in enumerate(rows):
        for j,c in row:mat[i,j]=c
    return len(ix)-mat.rank()
def series(n,div,mul):
    r=[1]+[0]*n
    for i in div:
        for j in range(i,n+1):r[j]+=r[j-i]
    for i in mul:
        for j in range(n,i-1,-1):r[j]-=r[j-i]
    return r
def verify(m,h,limit=-1):
    d=h-m;q=h+d;p=m-3
    t=(m-1)*(h-1)
    N=t+2
    B=lambda a:series(N,range(1,a+1),range(h+1,h+a+1))
    A=series(N,range(2,m+1),range(h+1,h+m))
    C=[0]*(N+1)
    for j in range(0,m//2+1):
        v=j*(j+d)
        for k,c in enumerate(series(N-v,[*range(1,j+1),*range(1,m-2*j+1)],[1,*range(d+j+1,d+m)])):C[k+v]+=c
    assert all(0<=c<=a for c,a in zip(C,A))
    L=B(p); R=B(p-1)
    Q=[L[n]-(R[n-h+1] if n>=h-1 else 0)-(A[n+q+1]-C[n+q+1] if n+q+1<=N else 0) for n in range(N+1)]
    assert all(z>=0 for z in Q) and Q[:q+3]==[0]*(q+2)+[1],(m,h)
    if m==6:assert [p*h-1-i for i,x in enumerate(Q) for _ in range(x)][::-1]==list(range(m,m+h-1,2))
    for w in range(limit+1):
        observed=direct(m,h,w)
        assert observed==C[w],(m,h,w,observed,C[w])
    if limit>=0:print('direct',m,h,limit,'Q',[(p*h-1-i,z) for i,z in enumerate(Q) if z],flush=True)
    return C
ts=0
for m,h,limit in [(6,7,19),(7,8,21),(7,9,23),(8,9,22),(9,10,23),(10,11,24),(9,11,26),(7,11,26)]:
    verify(m,h,limit);ts+=limit+1
print('direct total weights',ts)
total=0
for m in range(6,31):
    for d in range(1,16):
        if gcd(m,d)==1:verify(m,m+d);total+=1
print('formal cases',total)
assert ts==192 and total==229
