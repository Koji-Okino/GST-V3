"""Direct graph check on the product of the six- and fourteen-element witnesses."""
from itertools import product
from collections import defaultdict, Counter
from pathlib import Path
import json,resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
if not __debug__:
    raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parents[1]
vertices=json.loads((root/'data/vertices.json').read_bytes())
v=[set(r['cells']) for r in vertices]
bridges=json.loads((root/'data/bridges.json').read_bytes())
r={tuple(a):tuple(b) for t in bridges for a,b in (t['sides'],t['sides'][::-1])}
def interval(a,b):
    return [i for i,w in enumerate(v) if v[b]<=w<=v[a]]
states=list(product(interval(565,530),interval(349,299)))
assert len(states)==84

def below(x,y):
    return x!=y and all(v[i]<=v[j] for i,j in zip(x,y))

low={x:{y for y in states if below(y,x)} for x in states}
edge={x:{y for y in low[x] if not any(y in low[t] for t in low[x])} for x in states}
chains=defaultdict(set)
for start in states:
    stack=[(start,)]
    while stack:
        p=stack.pop()
        chains[start,p[-1]].add(p)
        stack.extend((*p,z) for z in edge[p[-1]])

def changes(p,bound):
    for i in range(len(p)-2):
        a,b,c=p[i:i+3]
        if a[0]!=c[0] and a[1]!=c[1]:
            mid=(a[0],c[1]) if a[0]!=b[0] else (c[0],a[1])
            yield p[:i+1]+(mid,)+p[i+2:]
        for k in range(2,min(len(p)-i-1,bound)+1):
            part=p[i:i+k+1]
            for col in (0,1):
                if part[0][1-col]!=part[-1][1-col]:
                    continue
                other=r.get(tuple(x[col] for x in part))
                if other and len(other)<=bound+1:
                    block=tuple((x,a[1]) if col==0 else (a[0],x) for x in other)
                    yield p[:i]+block+p[i+k+1:]

def components(S,k):
    left=set(S)
    sizes=[]
    while left:
        q=[left.pop()]
        for p in q:
            for z in changes(p,k):
                assert z in S
                if z in left:
                    left.remove(z)
                    q.append(z)
        sizes.append(len(q))
    return sorted(sizes)

summary=Counter()
for (w,u),group in chains.items():
    assert components(group,4)==[len(group)]
    if len(group)<2:
        continue
    interior=[t for t in low[w] if u in low[t]]
    seen={interior[0]}
    todo=list(seen)
    for t in todo:
        for q in interior:
            if q not in seen and (t in low[q] or q in low[t]):
                seen.add(q)
                todo.append(q)
    if len(seen)!=len(interior):
        summary[len(interior)+2]+=1
full=chains[(565,349),(530,299)]
print("PASS direct product:",len(states),"states,",len(chains),"pairs,",
      sum(map(len,chains.values())),"chains, all connected at bound 4")
print("Disconnected interiors by closed interval size:",sorted(summary.items()))
print("Full interval, chains by length:",sorted(Counter(len(p)-1 for p in full).items()))
for bound in (2,3,4):
    parts=components(full,bound)
    print("Bound",bound,"component sizes",parts)
    assert (len(parts)==1)==(bound==4)
assert len(chains)==986 and sum(map(len,chains.values()))==6984
assert summary=={4:203,6:14,7:6,14:6}
assert components(full,2)==[10,15,40,70,120,560]
assert components(full,3)==[50,765] and components(full,4)==[815]
