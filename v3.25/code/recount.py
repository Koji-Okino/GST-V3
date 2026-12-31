"""Alternate check of the count without the path enumerator or grid formula.
Test comparability of all intermediate vertices. Group positive chain lengths
as a multiset. For each split, explicitly loop over both cut offsets.
"""
import resource,json
from pathlib import Path
from collections import Counter
from itertools import combinations,product
from math import factorial
if not __debug__:raise RuntimeError('Keep assertions enabled')
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
root=Path(__file__).resolve().parents[1]/'data'
def read(n):return json.loads((root/n).read_text())
V=[frozenset(v['cells']) for v in sorted(read('vertices.json'),key=lambda v:v['id'])]
assert len(set(V))==len(V)==593
source=read('sources.json')['II']
file=read('extremes.json')
patterns=Counter({():1})
for index,u in enumerate(source):
    if index==6:continue
    c=Counter()
    for top in (t for t in V if t<=V[u]):
        candidates=[v for v in V if v<=top]
        for bot in candidates:
            points=sorted([w for w in candidates if bot<=w],key=len)
            if all(x<y for x,y in zip(points,points[1:])):
                c[len(points)-1]+=1
    assert [c[i] for i in range(max(c)+1)]==file['local_counts'].get(str(index),[1])
    new=Counter()
    for shape,count in patterns.items():
        for length,num in c.items():
            new[tuple(sorted(shape+(length,) if length else shape))]+=num*count
    patterns=new
recount=[ [Counter() for m in range(28)] for z in (0,1)]
heights=Counter()
for shape,v in patterns.items():
    m=sum(shape); s=len(shape);heights[m]+=v
    sides=Counter()
    for k in range(s+1):
        for left in combinations(range(s),k):
            sides[sum(shape[i] for i in left)]+=factorial(k)*factorial(s-k)
    assert sum(sides.values())==factorial(s+1)
    for z,d in enumerate((6,8)):
        if m<6+z:continue
        out=recount[z][m];out['backgrounds']+=v
        for a,count in sides.items():
            for x in range(a+1):
                for y in range(m-a+1):
                    long=7*m-x-y;short=6*m+d
                    if min(long,short)!=min(7*m,short):continue
                    cat='tie' if long==short else 'short_only' if short<long else 'long_only'
                    out[cat]+=count*v*(1 if z else 2)
                    out['ordered']+=count*v*(1 if z else 2)
assert file['chain_backgrounds']==[heights[i] for i in range(28)]
for z in (0,1):
    obj=file['digits'][z]
    for m,row in enumerate(recount[z]):
        assert all(k=='m' or row[k]==v for k,v in obj['by_height'][m].items())
    assert all(sum(r[k] for r in recount[z])==v for k,v in obj['totals'].items())
print('PASS interval comparability,',len(patterns),'length multisets, 56 height rows and both totals')
