"""Rebuild the two finite screens, with balanced groups and dynamic programming."""
from collections import Counter
from functools import cache
from math import gcd,comb
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
data=here.parent/'data'
caps={9:190}

@cache
def weight(i,j,c):
    ans=10**10
    for g in range((i+c-1)//c,i+1):
        z,b=divmod(i,g)
        ans=min(ans,g*(j+z)*(j+z+1)+2*b*(j+z+1)+2*j)
    return ans

def cases(n):
    L=n*(n+2)
    for e in range(n+2,caps[n]):
        a=min(n,max(2,e-n-1))
        B=L+comb(n-a+1,2)
        for m in range(e+1,caps[n]):
            if gcd(e,m)>1:continue
            for j in range(e-2):
                stop=(m*(e-j-2)-1)//e
                if (j>0 and e>=L) or (j>=n and m>=L+comb(n-max(1,min(n,j-n))+1,2)):
                    stop=min(stop,1)  # retain the pure case
                for i in range(stop):
                    k=(i+1)*(j+1)
                    if k<=n or min(m,k)>=B:continue
                    r=i*e+j*m
                    q=e*m-e-m-r
                    assert q>m
                    if i*j:
                        if m>=n+weight(i,j,(e-max(n,j))//2):continue
                        if e>=2*i+2+max(n,j) and m>=n+(i+j)*(i+j+1)+2*i:continue
                    else:
                        H,M,T=(e,m,i) if i else (m,e,j)
                        if H>=n+2*((T-1)//(M-T-1)+1):continue
                    if m-e>=n+2 and (i-e+j+2)*(j+1)>n:continue
                    yield e,m,q,i,j,r,k

@cache
def dp(i,j,c):
    return min(dp(i-l,j,c)+(j+l)*(j+l+1) for l in range(1,min(c,i)+1)) if i else 0

# Independently enumerate positive A,B with q=(e-B)m-Ae > m.
def again(n):
    L=n*n+2*n
    for m in range(n+3,caps[n]):
        for e in range(n+2,m):
            if gcd(e,m)!=1:continue
            z=max(0,min(n-2,2*n+1-e))
            bound=L+z*(z+1)//2
            for A in range(1,m):
                last=e-2-(A*e)//m
                if A>1 and e>=L:last=min(1,last)
                if m>=bound:last=min(last,(bound-1)//A)
                for B in range(n//A+1,last+1):
                    q=(e-B)*m-A*e
                    if m>=e+n+2 and (A-e+B)*B>n:continue
                    if min(A,B)==1:
                        H,M=(e,m) if B==1 else (m,e)
                        if (H-n)//2 * (M-A*B) >= A*B-1:continue
                    else:
                        z=max(0,min(n-1,2*n+1-B))
                        if B>n and m>=L+z*(z+1)//2:continue
                        c=(e-max(n,B-1))//2
                        if c>=A and (A+B-2)*(A+B-1)+2*(A-1)<=m-n:continue
                        if dp(A-1,B-1,c)<=m-n-2*(B-1):continue
                    yield e,m,q,A-1,B-1,e*m-e-m-q,A*B



from hashlib import sha256
n=9
caps[n]=(3*n*n+15*n+2)//2
assert caps[n]==190
def code(t):
    e,m,q,i,j,r,k=t
    assert 11<=e<m<190 and q==e*m-e-m-r and q>m and r==i*e+j*m and k==(i+1)*(j+1)>n
    # e,m,i,j determine all other entries, each below 256.
    return e<<24|m<<16|i<<8|j
inputs={}
for t in again(n):
    e,m,q,i,j,r,k=t
    stage=0
    if i*j:
        c=max((e-max(n,j))//2,min((e-n+j)//2,(e-j+3)//4))
        if dp(i,j,c)<=m-n-2*j:stage=1
        elif (m-n-2-3*i)//(2*j)*c>=i:stage=2
    v=code(t)
    assert v not in inputs
    inputs[v]=stage
stages=Counter()
small=Counter()
edge=set()
pure=0
lo=10**8
hi=0
summ=sha256()
table=(data/'ten.tsv').open('rb')
seen=0
masks=Counter()
stats=Counter()
for t in cases(n):
    e,m,q,i,j,r,k=t
    stage=0
    if i*j:
        c=max((e-max(n,j))//2,1+min((e-n-2+j)//2,(e-j-1)//4))
        if n+weight(i,j,c)<=m:stage=1
        elif 3*i+2*((i+c-1)//c)*j+n+2<=m:stage=2
    assert inputs.pop(code(t))==stage
    stages[stage]+=1
    if stage:continue
    if k==10:small[i,j]+=1;edge.add(t)
    pure+=i*j==0
    lo=min(lo,r)
    hi=max(hi,r)
    summ.update(('\t'.join(map(str,t))+'\n').encode())
    if k==10:continue
    line=next(table)
    rec=tuple(map(int,line.split()))
    assert len(rec)==10 and rec[:7]==t and line==('\t'.join(map(str,rec))+'\n').encode()
    mask,x,y=rec[7:]
    if (e,m)==(11,12) and r%2==0:expect=4282384383
    elif e==11 and r%2:expect=2146435071
    elif e<=12 and not r%2:expect=2139095039
    else:expect=1073741823
    assert mask==expect and 0<x<2147483647 and 0<y<2147483629
    masks[mask]+=1
    stats[r%2, 'pure' if i*j==0 else 'mixed']+=1
    seen+=1
assert not inputs and seen==1650024 and not table.read(1)
table.close()
assert len(edge)==120 and small=={(0,9):3,(1,4):38,(4,1):70,(9,0):9}
assert summ.hexdigest()=='a9f749b4f433e77a9b1361f9b5c5df141607e3ad57832f61bac11f92ef9d7416'
print('Certificate counts by mask',sorted(masks.items()))
print('Counts by parity and type',sorted(stats.items()))
assert sum(stages.values())==2623781 and stages=={0:1650144,1:1099,2:972538}
print('Remaining after the k=10 comparison',stages[0]-len(edge))
print('Index ten, initial, cap, conductor, remaining',sum(stages.values()),stages[1],stages[2],stages[0])
print('Pure, mixed, r range',pure,stages[0]-pure,lo,hi)
print('Minimum k=10',sum(small.values()),sorted(small.items()))
print('Survivors, SHA256 of e,m,q,i,j,r,k TSV with LF and no header',summ.hexdigest())
