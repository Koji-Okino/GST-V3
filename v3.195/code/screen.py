"""Rebuild the two finite screens, with balanced groups and dynamic programming."""
from collections import Counter
from functools import cache
from hashlib import sha256
from math import gcd,comb
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
data=here.parent/'data'
caps=(0,3,16,42,70,124,170)
counts=(0,0,28,1015,8926,43363,162635)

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

def read(h):
    with (data/f'cert{h}.tsv').open(encoding='ascii') as inp:
        assert next(inp).split()==['e','m','q','i','j','r','k','mask','det']
        for line in inp:
            v=tuple(map(int,line.split()))
            assert len(v)==9
            yield v

def main():
    old=(data/'remaining194.tsv').read_bytes()
    assert sha256(old).hexdigest()=='14f793bc0a4736b6fa66fff9a7173d8664f6277b6a35ea1041234fe9f38ec52c'
    prev={tuple(map(int,line.split())) for line in old.splitlines()[1:]}
    assert len(prev)==33090 and sum(t[-1]==10 for t in prev)==108
    print('h rows pure min_r max_r max_e max_m max_q max_k masks')
    for n in range(1,7):
        a=list(cases(n))
        assert len(a)==len(set(a))==counts[n]
        assert set(a)==set(again(n))
        if not a:continue
        masks=Counter()
        for t,v in zip(a,read(n+1),strict=True):
            assert t==v[:7]
            masks[v[-2]]+=1
        if n==5:assert prev<=set(a)
        print(n+1,len(a),sum(t[3]*t[4]==0 for t in a),min(t[5] for t in a),
              *(max(t[z] for t in a) for z in (5,0,1,2,6)),sorted(masks.items()))
    print('Two screens agree on',sum(counts),'cases. All 33090 old triples included.')
if __name__=='__main__':main()
