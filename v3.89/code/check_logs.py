"""Exact verifier. No optimizer and no real-number arithmetic are used."""
from itertools import combinations, combinations_with_replacement, permutations
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S = list(combinations(range(5),1))+list(combinations(range(5),2))
FORMS = [None]
for template in [(1,-1,0,0,0),(1,1,-1,-1,0),(-2,-1,1,1,1)]:
    for h in sorted(set(permutations(template))):
        if -2 not in h and next(z for z in h if z)<0:
            continue
        vals = [sum(h[i] for i in split) for split in S]
        FORMS.append((1,vals,[int(v==0) for v in vals]))
assert len(FORMS)==46
for line in (ROOT/'data/quadrics.txt').read_text().splitlines():
    c=list(map(int,line.split()))
    assert len(c)==10 and any(c)
    # Matrix of twice the quadratic. Its product with y is the gradient.
    m=[[0]*4 for _ in range(4)]
    for (i,j),a in zip(combinations_with_replacement(range(4),2),c):
        m[i][j]+=a
        m[j][i]+=a
    val,mu=[],[]
    for split in S:
        y=[int(i in split)-int(4 in split) for i in range(4)]
        grad=[sum(t*u for t,u in zip(row,y)) for row in m]
        double=sum(t*u for t,u in zip(grad,y))
        assert double%2==0 and abs(double)<=8
        val.append(double//2)
        mu.append(0 if double else 1 if any(grad) else 2)
    FORMS.append((2,val,mu))
assert len(FORMS)==766
if not __debug__: raise RuntimeError("Run without -O")

def check(p,w,line,quadrics=False):
    """Return 0 for retention, 1 for a log certificate, 2 for excess charges."""
    if line.strip()=='0':
        return 0
    k=[ord(t.upper())-65 for t in w]
    n=len(k)
    left=[int(t)-k.count(i) for i,t in enumerate(p)]
    assert all(r>=0 and r%2==0 for r in left) and n%2 and n<=19
    def observations(f):
        a,h,mu=FORMS[f]
        q=9*a-sum(m*int(r) for m,r in zip(mu,p))
        seen={}
        sign=1
        for i,t in enumerate(k):
            if h[t]:
                seen[i]=sign*h[t]*(-1 if w[i].islower() and a==1 else 1)
            sign*=(-1)**mu[t]
        vis=list(seen)
        gaps=[]
        for i,j in zip(vis,vis[1:]+vis[:1]):
            if seen[i]*seen[j]*((-1)**q if j<=i else 1)<0:
                gaps.append((i,j))
        return a,h,mu,q,seen,gaps

    total=Counter()
    def bracket(i,j,r):
        assert i!=j
        total['B',min(i,j),max(i,j)]+=r
    strict=False
    cache={}
    for term in line.split():
        code,r=map(int,term.split(':'))
        f,t=divmod(code,400)
        x,y=divmod(t,20)
        assert 0<=f<=(765 if quadrics else 45) and x<n and y<n and r>0
        if not f:
            i,j=(x+1)%n,(y+1)%n
            assert len({x,i,y,j})==4
            bracket(x,y,r); bracket(i,j,r)
            bracket(x,j,-r); bracket(i,y,-r)
            strict=True
            continue
        if f not in cache:
            cache[f]=observations(f)
        a,h,mu,q,seen,gaps=cache[f]
        if x==y==0:
            assert len(gaps)>q and len(line.split())==1
            return 2
        assert x!=y and x in seen and y in seen and len(gaps)==q
        strict |= q>0
        for i,c in [(x,r),(y,-r)]:
            total['Z',i]+=c*a
            u=abs(h[k[i]])
            assert 1<=u<=4
            total[2]+=c*[0,0,1,0,2][u]
            total[3]+=c*int(u==3)
            for t,m in enumerate(mu):
                if left[t] and m:
                    assert k[i]!=t
                    total['U',i,t]-=c*m
            for j,t in enumerate(k):
                if mu[t]:
                    bracket(i,j,-c*mu[t])
        for u,v in gaps:
            assert x not in (u,v)
            z=u if (u-x)%n < (y-x)%n else v
            assert z not in (x,y)
            bracket(y,z,r); bracket(x,z,-r)
    a,b=total.pop(2,0),total.pop(3,0)
    assert all(v==0 for v in total.values())
    assert 2*a+3*b<=0 and 5*a+8*b<=0
    assert strict or a or b
    return 1
