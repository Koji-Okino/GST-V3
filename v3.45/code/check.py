"""Direct route counts on pairs of bit masks. Python 3.11+, Linux."""
import csv, io, resource, sys
from collections import defaultdict
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path
s,h=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(i for i in (s,h,27500000000) if i>=0),h))
if not __debug__: raise RuntimeError("Enable assertions")
def path_lists(a,b):
    n=a*b
    paths={}
    for rows in combinations(range(a+b-2),a-1):
        r=c=1
        p=[]
        points={}
        for i in range(a+b-1):
            p.extend([n-(a-r)*(b-c)]*(r*c-len(p)))
            if r<a and c<b: points[r*c]=(r,c)
            if i in rows: r+=1
            else: c+=1
        paths[tuple(p)]=points
    front={}
    for p in sorted(paths):
        if not any(all(u<=v for u,v in zip(q,p)) for q in front):
            front[p]=paths[p]
    return front, paths

def audit(a,b):
    n=a*b
    requirements=[]
    for i in range(n):
        requirements.append((1<<i,sum(1<<j for j in (i-b,i-1)
            if j>=0 and (j==i-b or i%b!=0))))
    # For b=1 the only grid tested is 1 by 1.
    def rotate(x):
        return int(format(x,'0%db'%n)[::-1],2)
    reverse=[(rotate(bit),rotate(mask)) for bit,mask in requirements]
    @cache
    def moves(x,side):
        return [u for u,r in (reverse if side else requirements)
                if not x&u and x&r==r]
    def advance(states):
        out=[defaultdict(int),defaultdict(int)]
        for (x,y),v in states.items():
            for u in moves(x,0):out[int(bool(y&u))][x|u,y]+=v
            for u in moves(y,1):out[int(bool(x&u))][x,y|u]+=v
        return out
    def count(p):
        times={k+x for k,x in enumerate(p,1)}
        states={(0,0):1}
        for i in range(1,2*n+1):
            states=advance(states)[i in times]
        return sum(states.values())
    return cache(count)

from itertools import groupby
def bounds(p):
    lengths=[(v,len(list(g))) for v,g in groupby(p)]
    top=list(p); cuts=set(); start=0; weight=1
    for (v,l),(w,_) in zip(lengths,lengths[1:]):
        end=start+l; m=w-v
        top[start+1:end]=[w-1]*(l-1)
        weight*=comb(l+m-2,l-1)
        cuts.add(p[:start]+(v+1,)*l+p[end:])
        cuts.add(p[:end-1]+(w,)+p[end:])
        start=end
    return tuple(top),cuts,weight

def four(b):
    return 2 if b==4 else sum(comb(b-2,i-1) if i==j else i*(b-j)*2**(j-i-1)
        for i in range(2,b-2) for j in range(max(3,i),b-1))

def test(a,b):
    fr,ps=path_lists(a,b)
    L=comb(a+b,a)**2*(2**(a-1) if a==b else 2)
    count=audit(a,b)
    total=tests=0; boxes={}
    for p in fr:
        top,cuts,w=bounds(p)
        assert [q for q in ps if all(x<=y for x,y in zip(q,top))]==[p]
        assert count(p)==count(top)==L
        assert all(count(q)>L for q in cuts)
        boxes[p]=top
        detail.append([a,b,' '.join(map(str,p)),' '.join(map(str,top)),w,L,len(cuts),min(map(count,cuts))])
        total+=w;tests+=len(cuts)
    if a==4: assert total==four(b)
    if a==b:
        prod=1
        for h in range(1,a-1):
            prod*=comb(a-2,h-1)*comb(a-3,h-1)
        assert total==prod
    seen=set(); tested=set()
    if b<=5 or (a==4 and b<=7):
        todo=list(fr);seen=set(fr)
        while todo:
            x=todo.pop()
            assert sum(all(l<=v<=u for l,v,u in zip(p,x,t)) for p,t in boxes.items())==1
            for k in range(len(x)-1):
                if x[k]==x[k+1]: continue
                y=x[:k]+(x[k]+1,)+x[k+1:]
                tested.add(y)
                assert count(y)>=L
                if count(y)==L and y not in seen:
                    seen.add(y);todo.append(y)
        assert len(seen)==total
    count.cache_clear()
    return [a,b,len(fr),total,tests,len(seen) or '',len(tested) or '']

def save(name,rows):
    buf=io.StringIO()
    csv.writer(buf,lineterminator='\n').writerows(rows)
    data=buf.getvalue().encode()
    p=Path(__file__).resolve().parents[1]/'results'/name
    if sys.argv[1:]==['--write']: p.write_bytes(data)
    else: assert p.read_bytes()==data

detail=[['a','b','minimal','top','weight','L','strict_tests','least_exit_count']]
grids=[['a','b','minima','minimizers','strict_tests','walk_minimizers','walk_candidates']]
for b in range(3,9):
    for a in range(3,b+1):
        grids.append(test(a,b))
four_rows=[['b','count']]
for b in range(4,101):
    val=four(b)
    if b>=5: assert val==11*2**(b-3)-(b**3+3*b*b+8*b)//6
    four_rows.append([b,val])
save('intervals.csv',detail)
save('grids.csv',grids)
save('four_rows.csv',four_rows)
print('PASS grids, tops, strict exits:',len(grids)-1,len(detail)-1,sum(r[4] for r in grids[1:]))
walk=[r for r in grids[1:] if r[5]]
print('PASS traversal grids, minimizers, candidates:',len(walk),sum(r[5] for r in walk),sum(r[6] for r in walk))
print('PASS four-row sums vs closed form: b = 5..100')

def strip(a,b):
    assert 3<=a<b
    @cache
    def rec(r,c,length):
        if (r,c)==(a-1,b-1): return 1
        val=0
        if r<a-1 and c>r:
            val+=comb(length+b-c-2,length-1)*rec(r+1,c,c)
        if c<b-1 and c-r<b-a:
            val+=comb(length+a-r-2,length-1)*rec(r,c+1,r)
        return val
    answer=rec(1,1,1)
    rec.cache_clear()
    return answer
for a,b,_,total,*_ in grids[1:]:
    if a<b: assert total==strip(a,b)
for b,val in four_rows[2:]:
    assert strip(4,b)==val
print('PASS strip recurrence: 15 nonsquares and four rows b = 5..100')
