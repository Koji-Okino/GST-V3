"""Check the new width cap, the recursive cutoffs and the old terminal table."""
from pathlib import Path
from math import comb, gcd
from functools import cache
from collections import Counter
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))

def cap(n,e,j):
    t=e-j-2
    return max((e-max(n,j))//2,1+min((e-n-2+j)//2,(t+1)//4))

@cache
def parts(i,j,c):
    if not i:return 0
    return min((j+r)*(j+r+1)+parts(i-r,j,c) for r in range(1,min(c,i)+1))

@cache
def forward(i,j,c):
    choices=[]
    for g in range((i+c-1)//c,i+1):
        z,r=divmod(i,g)
        choices.append((g*(j+z)*(j+z+1)+2*r*(j+z+1)+2*j,g))
    w,g=min(choices)
    assert w==2*j+parts(i,j,c)
    return w,g

@cache
def width_check(n,e,j):
    c=cap(n,e,j)
    t=e-j-2
    assert 1<=c and 2*c<=e-j
    # Either the product fits immediately, or there can be at most one
    # high generator and the restricted partition factor fits at width l.
    for l in range(max(n-j,0)+1):
        assert l+2*(c-1)<=t or (l+2*j>n and 2*(c-1)<=l)
    return c

def direct(n,e,i,j):
    c=width_check(n,e,j)
    w,g=forward(i,j,c)
    if 2*i+2<=e-max(n,j):w=min(w,(i+j)*(i+j+1)+2*i)
    return n+w

def table(n):
    L=n*(n+2)
    B=1+n*(3*n+1)//2
    G=max(B,n+2*(B-2))
    peak=(G,0,0,0)
    count=0
    for e in range(n+2,L):
        a=min(n,max(2,e-n-1))
        cutoff=L+comb(n-a+1,2)
        for j in range(1,n):
            J=j+1
            first=n//J
            step=e-J
            P={};raw={}
            for i in range(first,(cutoff-1)//J):
                count+=1
                w=raw[i]=direct(n,e,i,j)
                if i-step in P:w=min(w,e+max(e+1,P[i-step]))
                while gcd(e,w-1)!=1:w-=1
                P[i]=w
                top=raw[i]-1
                for z in range(1,(i-first)//step+1):
                    top=min(top,z*e+max(e,raw[i-z*step]-1))
                assert w==1+next(v for v in range(top,0,-1) if gcd(e,v)==1)
                z=(i-first)//step
                p=i-z*step
                c=cap(n,e,j)
                g=(p+min(c,J)-1)//min(c,J)
                assert p*J<=L and 4*z*e<=3*n*n+7*n+2
                assert g*raw[p] <= 3*n*g+(g*J+p)**2
                assert G<=4*n*n
                if 2*J>n and 2*p>n:
                    assert z*e<=6*n+2
                if g>(p+J-1)//J and g>=5:
                    assert 2*J<=n and 2*p*J<=n*n+4*n
                assert 3*w<=16*(n+2)**2
                peak=max(peak,(w,e,i,j))
    return peak,count

def terminal():
    source=here.parent/'data'/'remaining194.tsv'
    data=[tuple(map(int,s.split())) for s in source.read_text().splitlines()[1:]]
    assert len(data)==len(set(data))==33090
    cut=[]; kept=[]
    for row in data:
        e,m,q,i,j,r,k=row
        assert 7<=e<m and gcd(e,m)==1 and q>m
        assert i*j>0 and (i+1)*(j+1)==k>5 and r==e*m-e-m-q==i*e+j*m
        assert 5+forward(i,j,(e-max(5,j))//2)[0]>m
        assert 2*i+2>e-max(5,j) or 5+(i+j)*(i+j+1)+2*i>m
        if direct(5,e,i,j)<=m:
            g=forward(i,j,cap(5,e,j))[1]
            assert (m-i-g)*e-j*m not in [s*(m-g*e) for s in range(-j,j+1)]
            cut.append(row)
        else:kept.append(row)
    print('Direct conductor exclusions',len(cut),'groups',len({t[3:5] for t in cut}))
    print('After conductor alone',len(kept),'groups',len({t[3:5] for t in kept}))
    print('Ranges',[(min(col),max(col)) for col in zip(*kept)])
    print('k=10 removed',sorted(Counter(t[3:5] for t in cut if t[6]==10).items()))
    return len(cut),len(kept)

if __name__=='__main__':
    fs=[];total=0
    print('n F U e i j states')
    for n in range(1,13):
        (f,e,i,j),count=table(n)
        total+=count
        fs.append(f)
        u=max((n//l)*v for l,v in enumerate(fs,1))
        assert f==u
        print(n,f,u,e,i,j,count)
    assert fs==[3,16,42,70,124,170,252,312,420,496,632,724]
    assert total==139099
    print('Threshold states',total)
    assert terminal()==(34,33056)
