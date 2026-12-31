"""Rebuild the two finite screens, with balanced groups and dynamic programming."""
from collections import Counter
from functools import cache
from math import gcd,comb
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
data=here.parent/'data'
caps={8:157}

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


def stages(e,m,q,i,j,r,k):
    if not i*j:return 0
    c=max((e-max(8,j))//2,1+min((e-10+j)//2,(e-j-1)//4))
    if 8+weight(i,j,c)<=m:return 1
    if 3*i+2*((i+c-1)//c)*j+10<=m:return 2
    return 0
def survivors():
    for t in cases(8):
        if not stages(*t):
            yield t

header=b'e\tm\tq\ti\tj\tr\tk\tmask\tdet1000000007\tdet998244353\n'
cert=data/'cert9.tsv'

def rows():
    with cert.open('rb') as f:
        assert next(f)==header
        for line in f:
            entry=tuple(map(int,line.split(b'\t')))
            assert len(entry)==10 and line==('\t'.join(map(str,entry))+'\n').encode()
            yield entry

def predicted(e,m,r):
    if m==11:
        omit={14,23,24} if r%2 else {20,21}
    elif e==10 and r%2:
        omit={14}
    elif e<=11 and not r%2:
        omit={21}
    else:
        omit=set()
    return sum(1<<(j-1) for j in range(1,23+len(omit)) if j not in omit)

def main():
    # The alternative enumeration computes the full cap from the gap indices,
    # finds its optimum by dynamic programming and tests (11) by division.
    alt={}
    for t in again(8):
        e,m,q,i,j,r,k=t
        stage=0
        if i*j:
            c=max((e-max(8,j))//2,min((e-8+j)//2,(e-j+3)//4))
            if dp(i,j,c)<=m-8-2*j:
                stage=1
            elif (m-10-3*i)//(2*j)*c>=i:
                stage=2
        assert t not in alt
        alt[t]=stage
    assert len(alt)==1139329
    drops=Counter()
    def filtered():
        for t in cases(8):
            stage=stages(*t)
            assert stage==alt.pop(t)
            drops[stage]+=1
            if not stage:yield t
    masks=Counter()
    parity=Counter()
    small=Counter()
    pure=0
    hi=[0]*7
    lo=[10**7]*7
    for t,certrow in zip(filtered(),rows(),strict=True):
        assert t==certrow[:7]
        e,m,q,i,j,r,k,mask,d1,d2=certrow
        assert mask.bit_count()==22 and 0<mask<2**26
        assert 0<d1<1000000007 and 0<d2<998244353
        assert r==e*m-e-m-q and r==i*e+j*m and k==(i+1)*(j+1)>8 and q>m
        assert mask==predicted(e,m,r)
        masks[mask]+=1
        parity[r%2]+=1
        if k==9:small[i,j]+=1
        if i*j==0:pure+=1
        lo=list(map(min,lo,t))
        hi=list(map(max,hi,t))
    assert not alt and drops=={0:707562,1:682,2:431085}
    assert pure==496 and small=={(0,8):5,(2,2):32,(8,0):6}
    assert masks=={4194303:706643,7340031:696,8380415:207,15204351:8,20963327:8}
    assert parity=={0:345510,1:362052}
    assert lo==[10,11,13,0,0,42,9] and hi==[81,129,6698,74,78,6630,1482]
    print("Both enumerations agree: initial, full cap removed, further removed, final",sum(drops.values()),drops[1],drops[2],drops[0])
    print("Pure",pure,"mixed",drops[0]-pure,"even r",parity[0],"odd r",parity[1])
    print("At k=9:",sum(small.values()),sorted(small.items()))
    print("Masks:",sorted(masks.items()))
    print("Minimum and maximum in e,m,q,i,j,r,k:",lo,hi)

if __name__=='__main__':
    main()
