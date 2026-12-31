"""Integer moments from L(D(x^(r-w+1) Y))=0 with wt(Y)=w.
Multiply every entry by (r!)^2. Each path divides by distinct w
and separately by distinct r-w+1. The recursion uses y coordinates only.
"""
from runpy import run_path
from pathlib import Path
here=Path(__file__).resolve().parent
run_path(str(here/"limit.py"))
from math import gcd,factorial
from collections import Counter
from functools import cache
@cache
def part(e,n,mn=2):
    if not n: return ((),)
    return tuple((i,)+t for i in range(mn,min(e,n)+1) for t in part(e,n-i,i))
def cases():
    for e in range(3,11):
        for m in range(e+1,61):
            if gcd(e,m)!=1: continue
            for i in range(1+40//e):
                for j in range(1+(40-i*e)//m):
                    r=i*e+j*m
                    k=(1+i)*(1+j)
                    q=e*m-e-m-r
                    if k>=e and q>m:
                        yield e,m,q,r,k
from flint import nmod_mat
def unite(a,b):return tuple(sorted(a+b))
@cache
def edges(t):
    acc={}
    def add(rest,ls,c,n=0,s=0):
        if 1 in ls:return
        end=unite(rest,tuple(v for v in ls if v))
        u=acc.setdefault(end,[0,0,0])
        u[0]+=c
        u[1]+=n
        u[2]+=s
    for i,l in enumerate(t):
        u=t[:i]+t[i+1:]
        for d in (1,2):
            h=l-d
            for a in range(h+1):
                add(u,(a,h-a),0,l)
        add(u,(l-1,),2*l*(l-1),-l,-l*(l-1))
        add(u,(l-2,),l*(l-1),0,-l*(l-1))
        for j in range(i):
            b=u[j]
            v=u[:j]+u[j+1:]
            c=2*l*b
            add(v,(l+b-1,),-c)
            add(v,(l,b-1),c)
            add(v,(b,l-1),c)
            add(v,(l+b-2,),-c)
            add(v,(b-1,l-1),c)
    return [(u,a,b,c) for u,(a,b,c) in acc.items() if a or b or c]
def verify(e,m,q,r,k):
    scale=factorial(r)**2
    N=e*m
    s=e+m
    @cache
    def moment(t):
        if not t:return scale
        w=sum(t)
        assert 0<w<=r
        val=sum((a+N*b+s*c)*moment(u) for u,a,b,c in edges(t))
        z,rem=divmod(val,w*(r+1-w))
        assert not rem
        return z
    results=[]
    for n in range(e-1,k):
        cols=[u for w in range(n+1) for u in part(e,w)]
        d=n//(e-1)
        rows=[]
        for a in range(d+1):
            for v in part(e,r-n-a):
                rows.append([moment(unite(u,v))%P for u in cols])
                if len(rows)==len(cols)+6:
                    if nmod_mat(rows,P).rank()==len(cols):break
            if rows and nmod_mat(rows,P).rank()==len(cols):
                assert a==d
                break
        assert nmod_mat(rows,P).rank()==len(cols)
        results.append((e,m,q,r,k,n,d,len(cols)))
    moment.cache_clear()
    return results
P=1000000007
if __name__=='__main__':
    records=[]
    for ix,case in enumerate(cases(),1):
        records.extend(verify(*case))
    assert (ix,len(records))==(810,3229)
    assert records==[tuple(map(int,line.split())) for line in (here.parent/'data/depth.tsv').read_text().splitlines()]
    print("Full column rank at predicted depth over",P,"cases, weights",ix,len(records))
    print("Depth counts",sorted(Counter(t[6] for t in records).items()))
    print("Largest rank",max(t[7] for t in records))
