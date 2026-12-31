"""Compute the thresholds and filter the earlier table."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
data=Path(__file__).resolve().parents[1]/"data"
from math import comb,gcd
from collections import Counter
from functools import cache
def V(n):return (3*n**3+2*n**2+5*n-4)//2
def B(n):return 1+n*(3*n+1)//2
def W(i,j,g):
 z,r=divmod(i,g)
 return g*(j+z)*(j+1+z)+2*r*(j+z+1)+2*j
@cache
def fast(i,j,c):
 return min(W(i,j,g) for g in range((i+c-1)//c,i+1))
def best(n,e,i,j):
 c=(e-max(n,j))//2
 val=fast(i,j,c)
 assert val==by_parts(i,j,c)+2*j
 if e>=max(n,j)+2*i+2:val=min(val,W(j,i,1))
 return n+val
@cache
def by_parts(i,j,c):
    # Optimize independently by trying each possible first part.
    if i==0:return 0
    return min((j+t)*(j+t+1)+by_parts(i-t,j,c) for t in range(1,min(c,i)+1))
def bounds(n):
 b=B(n); L=n*(n+2)
 rows=[]
 for j in range(1,n):
    for e in range(n+2,L):
        a=min(n,max(2,e-n-1)); b0=L+comb(n-a+1,2)
        for i in range(n//(j+1),(b0-1)//(j+1)):
            w=best(n,e,i,j);s=e-j-1
            if i==n//(j+1):steps={};raw={}
            raw[i]=w
            if i-s>=n//(j+1):w=min(w,e+max(e+1,steps[i-s]))
            while w>1 and gcd(e,w-1)>1:w-=1
            steps[i]=w
            top=raw[i]-1
            for z in range(1,(i-n//(j+1))//s+1):top=min(top,z*e+max(e,raw[i-z*s]-1))
            assert w==1+next(v for v in range(top,0,-1) if gcd(e,v)==1)
            rows.append((w,n,e,i,j))
 return max([(max(b,n+2*(b-2)),n,0,0,0)]+rows),len(rows)
def read(f):
    return [tuple(map(int,L.split())) for L in (data/f).read_text().splitlines()[1:]]
def filter_table():
    rows=read('remaining193.tsv')
    left=[];cut=[];reverse=Counter();rank=[]
    for row in rows:
        e,m,q,i,j,r,k=row
        assert 7<=e<m<223 and q>m and gcd(e,m)==1 and i*j>0
        assert r==e*m-e-m-q==i*e+j*m and k==(i+1)*(j+1)>=9
        if r<=118:rank.append(row)
        if m>=best(5,e,i,j):
            cut.append(row)
            c=(e-max(5,j))//2
            cost,g=min((W(i,j,g),g) for g in range((i+c-1)//c,i+1))
            if m<5+cost:
                reverse[i,j]+=1
                assert r>118
                e,m,i,j,g=m,e,j,i,1
            assert (m-i-g)*e-j*m not in [s*(m-g*e) for s in range(-j,j+1)]
        elif r>118:left.append(row)
    assert len(rank)==845 and len(cut)==3214 and sum(t[5]<=118 for t in cut)==19
    assert len(left)==33090 and len(set(t[3:5] for t in left))==340
    assert reverse=={(2,3):24,(2,4):28,(3,4):32}
    ten=Counter(t[3:5] for t in left if t[-1]==10)
    assert ten=={(1,4):92,(4,1):16} and min(t[-1] for t in left)==10
    print('Direct exclusions',len(cut),'requiring reverse',sum(reverse.values()),'rank tests',len(rank),'overlap',19)
    print('Reverse required by (i,j):',sorted(reverse.items()))
    print('Remaining after conductors alone:',len(rows)-len(cut))
    print('Remaining k=10 by (i,j):',sorted(ten.items()))
    print('Ranges for e m q i j r k after both tests:')
    for col in zip(*left):print(min(col),max(col))
    print('Remaining after both tests',len(left),'groups',len(set(t[3:5] for t in left)))
    return left
if __name__=='__main__':
    fs=[];count=0
    print('n F U e i j cases')
    for n,expected in enumerate([3,16,42,70,124,170,252,312,420,496,632,724],1):
        (f,_,e,i,j),cnt=bounds(n);count+=cnt;fs.append(f)
        u=max((n//l)*v for l,v in enumerate(fs,1))
        print(n,f,u,e,i,j,cnt)
        assert u==expected
    print('Threshold states',count)
    assert filter_table()==read('remaining194.tsv')
