"""Rebuild the two finite screens, with balanced groups and dynamic programming."""
from collections import Counter
from functools import cache
from math import gcd,comb
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
data=here.parent/'data'
caps={7:252}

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


header=b'e\tm\tq\ti\tj\tr\tk\tmask\tdet1000000007\tdet998244353\n'
cert=data/'cert8.tsv'

def rows():
    with cert.open('rb') as file:
        assert next(file)==header
        for line in file:
            fields=tuple(map(int,line.split(b'\t')))
            assert len(fields)==10 and line==('\t'.join(map(str,fields))+'\n').encode()
            yield fields

def main():
    cache_set=set(again(7))
    assert len(cache_set)==481371
    masks=Counter()
    parity=Counter()
    tiny=Counter()
    count=pure=drop=0
    max_e=max_m=max_q=max_r=max_k=0
    min_r=10**6
    for case,record in zip(cases(7),rows(),strict=True):
        assert case==record[:7]
        cache_set.remove(case)
        e,m,q,i,j,r,k,mask,d1,d2=record
        assert 0<mask<2**17 and mask.bit_count()==15
        assert 0<d1<1000000007 and 0<d2<998244353
        assert r==e*m-e-m-q and r==i*e+j*m and k>7 and q>m
        # Equations of weights 10 and 11 determine the skipped rows.
        expected=32767
        if e==9 and r%2:expected=63487
        if e<=10 and not r%2:expected=118783 if m==10 else 57343
        assert mask==expected
        masks[mask]+=1
        parity[r%2]+=1
        min_r=min(min_r,r)
        max_e,max_m,max_q=max(max_e,e),max(max_m,m),max(max_q,q)
        max_r,max_k=max(max_r,r),max(max_k,k)
        count+=1
        if k==8:tiny[i,j]+=1
        if i*j==0:
            pure+=1
        else:
            # Diagnostic only. Keep the larger list for both rank checks.
            cap=max((e-max(7,j))//2,1+min((e-9+j)//2,(e-j-1)//4))
            if 7+weight(i,j,cap)<=m:drop+=1
    assert not cache_set and count==481371 and pure==287 and drop==296
    assert masks=={32767:479746,57343:1088,63487:532,118783:5}
    assert (min_r,max_r,max_e,max_m,max_q,max_k)==(37,4087,64,251,11420,900)
    assert tiny=={(1,3):123,(3,1):97,(0,7):3,(7,0):5}
    print("Two screens and certificate list agree on",count,"cases, pure",pure)
    print("Min r, max r, max e, max m, max q, max k:",min_r,max_r,max_e,max_m,max_q,max_k)
    print("Even r",parity[0],"odd r",parity[1])
    print("At k=8:",sum(tiny.values()),sorted(tiny.items()))
    print("Masks:",sorted(masks.items()))
    print("Additional exclusions with the larger cap:",drop,"leaving",count-drop)
    print("Cases retained for the two rank checks:",count)

if __name__=='__main__':
    main()
