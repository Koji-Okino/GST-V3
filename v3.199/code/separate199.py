"""Exceptional factors in the separation theorem. Two normalizations
of the quadratic moments by v3.195 (24), with beta=1 and beta=0.
"""
from pathlib import Path
from runpy import run_path
from math import comb,gcd,factorial
from collections import Counter
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))

def exceptions(s):
    for H in range(s+2,33):
        for M in range(s+2,33):
            if gcd(H,M)!=1:continue
            a=min(H,M)
            b=max(H,M)
            if a<s+2:continue
            for i in range(1,s):
                for j in range(s):
                    if H==b and j==0:continue
                    Q=H*M-(i+1)*H-(j+1)*M
                    if Q<=b:continue
                    if M>=(2*i+1 if j==0 else (2*j+3)*i+3):continue
                    for l in range((i+1)*(j+1),s-(H-a)+1):yield H,M,Q,i,j,l

def centered(H,M,Q,l):
    r=H*M-H-M-Q
    u=(r-l)//2
    old=[0]*(H+2)
    for a in range(u+1):
        d=r-2*a
        f=[0]*(H+2)
        f[0]=1 if a==0 else (H-1)*(d+1)*(d+2)*old[0]-2*old[2]//H
        assert (2*old[2])%H==0
        for b in range(1,min(H,d)+1):
            num=(H+1-b)*(r-M*(b-1))*f[b-1]-2*a*((H-b)*(d+2-b)*old[b]-(b+1)*old[b+1])
            f[b],rem=divmod(num,b)
            assert not rem
        old=f
    if d==l:return f[l]
    assert u>0 and d==l+1
    num=(Q+2-H+2*l)*f[l]+(l+1)*f[l+1]
    assert num%(2*u)==0
    return num//(2*u)

def shifted(A,B,q,l):
    r=A*B-A-B-q
    prev=[0]*(A+2)
    h=(r-l)//2
    tot=[0,0]
    for a in range(h+1):
        d=r-2*a
        row=[0]*(A+2)
        assert not 2*prev[2]%A
        row[0]=A*(d+1)*(d+2)*prev[0]-2*prev[2]//A if a else 1
        for b in range(1,min(d,A)+1):
            x=(A+1-b)*(r+B-B*b)*row[b-1]+2*a*((b+1)*prev[b+1]-A*(d+2-b)*prev[b])
            assert x%b==0
            row[b]=x//b
        for b in range(l,l+1+(r-l)%2):
            tot[b-l]+=comb(h,a)*(-1)**(h-a)*row[b]*factorial(d-b)
        prev=row
    if (r-l)%2==0:return tot[0]
    num=(q+2-A+2*l)*tot[0]+(l+1)*tot[1]
    assert num%(r-l-1)==0
    return num//(r-l-1)
def data():
    cnt=Counter()
    for s in range(4,11):
        for H,M,Q,I,J,l in exceptions(s):
            val=centered(H,M,Q,l)
            assert val==shifted(H,M,Q,l)!=0,(s,H,M,Q,I,J,l,val)
            cnt[s]+=1
            yield s,H,M,Q,I,J,l,val
    print("s, exceptional factors",sorted(cnt.items()))
if __name__=='__main__':
    rows=list(data())
    assert [tuple(map(int,t.split())) for t in (here.parent/'data/separate.tsv').read_text().splitlines()]==rows
    print("Two integer tables. Nonzero",len(rows),"distinct",len({r[1:] for r in rows}))
