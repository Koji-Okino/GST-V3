"""Exhaustive full-path audit and separate bounded-walk count checks."""
import resource
s,h=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (s,h,27500000000) if x>=0),h))
import csv,io,sys
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
if not __debug__: raise RuntimeError('Enable assertions')

def brute(a,b):
    # Use actual row/column unions, without a strip restriction.
    cols=[sum(1<<(i*b+j) for i in range(a)) for j in reversed(range(b))]
    rows=[((1<<b)-1)<<(i*b) for i in range(a)]
    freq=Counter()
    for steps in combinations(range(a+b-2),a-1):
        i=j=0
        I,J=rows[i],cols[j]
        x=[(I|J).bit_count()]
        for k in range(a+b-2):
            if k in steps:
                i+=1
                I|=rows[i]
            else:
                j+=1
                J|=cols[j]
            x.extend([(I|J).bit_count()]*((I&J).bit_count()-len(x)))
        assert len(x)==a*b
        freq[tuple(x)]+=1
    # A strict dominator always precedes the dominated list lexicographically.
    front={}
    for x in sorted(freq):
        if not any(all(u<=v for u,v in zip(y,x)) for y in front):
            front[x]=freq[x]
    assert sum(freq.values())==comb(a+b-2,a-1)
    return front,len(freq)

def predicted(a,b):
    if a==1:return {(b,)*b:1}
    out={}
    def visit(r,c,p):
        q=p+(a*b-(a-r)*(b-c),)*(r*c-len(p))
        if (r,c)==(a-1,b-1):
            x=q+(a*b,)*(a*b-len(q))
            assert x not in out
            out[x]=2 if a<b else 2**(a-1)
            return
        if c<b-1 and c-r<max(1,b-a):visit(r,c+1,q)
        if r<a-1 and c>r:visit(r+1,c,q)
    visit(1,1,())
    return out

def walk(m,d):
    v=[1]+[0]*d
    for _ in range(2*m+d):
        v=[(v[i-1] if i else 0)+(v[i+1] if i<d else 0) for i in range(d+1)]
    return v[d]

def reflection(m,d):
    n=2*m+d
    def B(k):return comb(n,k) if 0<=k<=n else 0
    return sum(B(m+j*(d+2))-B(m-1+j*(d+2)) for j in range(-n//(d+2)-1,n//(d+2)+2))

def series(d,limit):
    coeff=[(-1)**i*comb(d+1-i,i) for i in range((d+1)//2+1)]
    f=[1]
    for k in range(1,limit+1):
        f.append(-sum(c*f[k-i] for i,c in enumerate(coeff[1:k+1],1)))
    return f

def save(name,rows):
    f=Path(__file__).resolve().parents[1]/'results'/name
    buf=io.StringIO()
    csv.writer(buf,lineterminator='\n').writerows(rows)
    data=buf.getvalue().encode()
    if sys.argv[1:]==['--write']: f.write_bytes(data)
    else: assert f.read_bytes()==data

stats=[['a','b','full_paths','distinct_lists','minimal_lists','paths_per_minimum']]
lists=[['a','b','full_paths_for_list','opening_counts']]
for b in range(1,11):
    for a in range(1,b+1):
        F,total=brute(a,b)
        assert F==predicted(a,b)
        if 1<a<b:assert len(F)==walk(a-2,b-a)
        assert (len(F)==1)==(a<=2 or b-a<=1)
        stats.append([a,b,comb(a+b-2,a-1),total,len(F),next(iter(F.values()))])
        for x,v in F.items():lists.append([a,b,v,' '.join(map(str,x))])
save('grids.csv',stats)
save('minima.csv',lists)
print('PASS grids',len(stats)-1,'full paths',sum(x[2] for x in stats[1:]),'minimal lists',len(lists)-1)
counts=[['a','b','difference','minimal_lists']]
for d in range(1,41):
    for m,val in enumerate(series(d,40)):
        assert val==walk(m,d)==reflection(m,d)
        if m==1:assert val==d
        if m==2:assert val==(d*d+3*d-2)//2
        if d==2:assert val==2**m
        counts.append([m+2,m+2+d,d,val])
save('counts.csv',counts)
print('PASS walk, reflection, generating function',len(counts)-1,'cases')
