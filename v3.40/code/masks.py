"""Second calculation using ideals and filters of rectangular grids."""
import resource
cap=27500000000
s,h=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(i for i in (s,h,cap) if i>=0),h))
from itertools import product
from collections import Counter
from functools import cache
from pathlib import Path
import csv
root=Path(__file__).resolve().parents[1]/'results'
def table(f):return list(csv.DictReader(open(root/f)))
def check(a,b,field=None):
    n=a*b;full=(1<<n)-1
    cells=[1<<i for i in range(n)]
    pred={x:sum(1<<j for j in (i-b if i>=b else -1,i-1 if i%b else -1) if j>=0) for i,x in enumerate(cells)}
    succ={x:sum(y for y in cells if pred[y]&x) for x in cells}
    @cache
    def enter(i,j):
        if i==j==0:return 1
        return sum(enter(i^x,j) for x in cells if i&x and not succ[x]&i)+sum(enter(i,j^x) for x in cells if j&x and not pred[x]&j)
    W={}
    for row in table(f'words_{a}x{b}.csv'):
        w=row['word'];lens=[i-j for j,i in enumerate(k for k,c in enumerate(w) if c=='A')][::-1]
        u=sum(((1<<k)-1)<<(b*t) for t,k in enumerate(lens))
        W[u]=enter(u,full^u)
        assert W[u]==int(row['A'])
    if not field:return W
    @cache
    def solve(i,j):
        if i==j==full:return Counter({0:1})
        c=Counter()
        for x in cells:
            if not i&x and not pred[x]&~i:c.update(solve(i|x,j))
            if not j&x and not succ[x]&~j:c.update(solve(i,j|x))
        # Absolute stage cost, including initial but excluding terminal vertex.
        cost=n-(i^j).bit_count()
        return Counter({k+cost:v for k,v in c.items()})
    raw=solve(0,0)
    assert raw==Counter({n*n+2*int(r['index']):int(r[field]) for r in table('area.csv') if int(r[field])})
    return raw
P=check(3,4,'P7');Q=check(2,5,'P17');W=check(5,4)
C=Counter()
for x,y in product(P,Q):C[x+y+2*sum(range(22,42))+42+24*30+20*32]+=P[x]*Q[y]
assert C==Counter({int(r['total_cost']):int(r['product']) for r in table('area.csv')})
freq=Counter(2*sum(C.values())*x*y for x,y in product(W.values(),repeat=2))
assert {k:1728*v for k,v in freq.items()}=={int(r['all_shortest']):int(r['ordered_endpoints']) for r in table('counts.csv')}
print('PASS masks',len(C),len(freq))
