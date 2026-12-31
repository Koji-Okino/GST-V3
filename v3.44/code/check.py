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
    least=comb(2*b,b) if a==1 else comb(a+b,a)**2*(2**(a-1) if a==b else 2)
    front,paths=path_lists(a,b)
    for z in paths:
        for i in range(1,n):
            if z[i-1]<z[i]<n:
                j=i+1
                while j<n and z[j]==z[i]: j+=1
                assert z[i]-z[i-1]+j-i in (a,b)
    ties=tests=0
    for p,pts in front.items():
        assert count(p)==least
        for k in range(1,n):
            if p[k-1]==p[k]: continue
            r,c=pts[k]
            q=p[:k-1]+(p[k-1]+1,)+p[k:]
            v=count(q)
            tie=(1<c<b-1 if a==2 else min(r,c,a-r,b-c)>=2)
            assert v>=least and (v==least)==tie,(a,b,p,k,v,least)
            if a>=3 and tie:
                assert q[k-2]+1==q[k-1]<q[k] and q not in paths
                assert [z for z in front if all(i<=j for i,j in zip(z,q))]==[p]
            details.append([a,b,' '.join(map(str,p)),k,r,c,least,v,int(tie)])
            tests+=1
            ties+=tie
    assert (ties==0)==(a in (1,3) or (a==2 and b<=3))
    total=attain=''
    if n<=16:
        dist={}
        def visit(states,p,t):
            if t==2*n:
                dist[p]=sum(states.values())
                return
            op,cl=advance(states)
            if op:visit(op,p,t+1)
            if cl:visit(cl,p+(t-len(p),),t+1)
        visit({(0,0):1},(),0)
        assert min(dist.values())==least
        assert all(dist[p]==least for p in front)
        assert (sum(v==least for v in dist.values())==len(front))==(ties==0)
        for p,v in dist.items():
            for k in range(n-1):
                if p[k]<p[k+1]:
                    assert dist[p[:k]+(p[k]+1,)+p[k+1:]]>=v
        total=len(dist)
        attain=sum(v==least for v in dist.values())
    if a==2 and total:
        best={p for p,v in dist.items() if v==least}
        assert best=={p for p in dist if p[0]==b+1 and p[b-2]==2*b-1}
        assert len(best)==comb(2*b-4,b-2)//(b-1)
    moves.cache_clear()
    return [a,b,least,len(front),tests,ties,total,attain]
def save(name,rows):
    out=io.StringIO()
    csv.writer(out,lineterminator='\n').writerows(rows)
    data=out.getvalue().encode()
    p=Path(__file__).resolve().parents[1]/'results'/name
    if sys.argv[1:]==['--write']: p.write_bytes(data)
    else: assert p.read_bytes()==data
details=[['a','b','minimal_list','k','r','c','minimum','cover_routes','tie']]
grids=[['a','b','minimum','minimal_lists','covers','ties','all_traces','all_minimizers']]
for b in range(1,9):
    for a in range(1,b+1):
        grids.append(audit(a,b))
save('grids.csv',grids)
save('covers.csv',details)
print('PASS grids, minima, covers, ties:',len(grids)-1,*(sum(r[j] for r in grids[1:]) for j in (3,4,5)))
full=[r for r in grids[1:] if r[6]]
print('PASS exhaustive grids, traces, minimizers:',len(full),sum(r[6] for r in full),sum(r[7] for r in full))
print('PASS interior singleton exclusions:',sum(row[0]>=3 and row[-1] for row in details[1:]))
