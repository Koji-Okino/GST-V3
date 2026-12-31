"""Forward recurrence on pairs of words, without grid masks."""
import resource
s,h=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (s,h,27500000000) if x>=0),h))
from collections import defaultdict,Counter
from pathlib import Path
from functools import cache
from math import comb
import csv
if not __debug__:raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parents[1]/'results'
@cache
def neighbors(w,p):
    return [w[:i]+p[::-1]+w[i+2:] for i in range(len(w)-1) if w[i:i+2]==p]
@cache
def cost(u,v):
    # Each A crosses a prefix of the B chain.
    return sum(abs(i-j) for i,j in zip([i for i,c in enumerate(u) if c=='A'],[j for j,c in enumerate(v) if c=='A']))
def words(a,b,F):
    u='A'*a+'B'*b;v=u[::-1]
    layer={(u,v):Counter({'':1})}
    for _ in range(2*a*b):
        nxt=defaultdict(Counter)
        for (x,y),cnt in layer.items():
            for r,s in [(z,y) for z in neighbors(x,'AB')]+[(x,z) for z in neighbors(y,'BA')]:
                delta=cost(r,s)-cost(x,y)
                assert abs(delta)==1
                for t,k in cnt.items():nxt[r,s][t+('D' if delta<0 else 'U')]+=k
        layer=nxt
    assert set(layer)=={(v,u)}
    c=layer[v,u]
    assert c=={r['steps']:int(r['routes']) for r in rows("candidates.csv") if int(r["routes"])}
    assert sum(c.values())==comb(2*a*b,a*b)*F**2
    return c
def rows(f):return list(csv.DictReader((root/f).read_text().splitlines()))
g=words(3,5,6006)
assert len(g)==1446
from itertools import combinations
X=list(range(15))
B=[{j for j in X if (j//5-i//5)*(j%5-i%5)>=0} for i in X]
m=[];opt={}
for k in range(1,16):
 costs={S:len(set.union(*(B[i] for i in S))) for S in combinations(X,k)}
 m.append(min(costs.values()))
 if k in (3,4):opt[k]=[S for S,v in costs.items() if v==m[-1]]
assert m==[7,9,11,12,13,13,14,14]+[15]*7
assert opt=={3:[(2,3,4),(10,11,12)],4:[(3,4,8,9),(5,6,10,11)]}
def count(m):
 h=[1]+[0]*15
 for k in m:h=[sum(h[:i+1]) if i>=k else 0 for i in range(16)]
 return h[-1]
assert [count(m[:2]+p+m[4:]) for p in ([11,12],[12,12],[11,13],[12,13])]==[1590,1230,1230,1014]
print('PASS binary swaps, all 1446 positive weights, subset bounds, optimal sets and list counts')
