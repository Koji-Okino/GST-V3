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
    assert c=={r['steps']:int(r['routes']) for r in rows(f'grid_{a}x{b}.csv')}
    assert sum(c.values())==comb(2*a*b,a*b)*F**2
    return c
def rows(f):return list(csv.DictReader((root/f).read_text().splitlines()))
p=words(3,4,462);q=words(2,5,42)
seen=set();freq=Counter()
for r in rows('traces.csv'):
    w=r['steps'];assert len(w)==84 and w.startswith('U'*20) and w.endswith('D'*20)
    assert w not in seen;seen.add(w)
    if r['first']=='7':x,y=w[20:44],w[44:64]
    else:
        assert r['first']=='17'
        y,x=w[20:40],w[40:64]
    assert p[x]*q[y]==int(r['weight'])
    freq[p[x]*q[y]]+=1
    assert 85*22+sum((84-i)*(1 if s=='U' else -1) for i,s in enumerate(w))==int(r['total_cost'])
assert len(seen)==2*len(p)*len(q)
assert freq=={int(r['weight']):int(r['traces']) for r in rows('weights.csv')}
print('PASS word calculation',len(p),len(q),len(seen),len(freq))
# Direct checks of the printed witness and the list recurrence.
moves=(root.parent/'paper.tex').read_text().split(r'\begin{verbatim}')[1].split(r'\end{verbatim}')[0].split()
sets={'I':set(),'J':set()};bounds=[]
for t,i,j in moves:
    x,y=int(i),int(j)
    assert 1<=x<=3 and 1<=y<=4 and (x,y) not in sets[t]
    delta=-1 if t=='I' else 1
    for u,v in [(x+delta,y),(x,y+delta)]:
        assert not (1<=u<=3 and 1<=v<=4) or (u,v) in sets[t]
    if (x,y) in sets['I']|sets['J']:bounds.append(len(sets['I']|sets['J']))
    sets[t].add((x,y))
assert bounds==[6,8,10,10,11,11,12,12,12,12,12,12] and len(moves)==24
H=[1]+[0]*12
for m in bounds:H=[sum(H[:r+1]) if r>=m else 0 for r in range(13)]
assert H[-1]==181
assert min(p.values())==2450 and min(q.values())==882
assert max(freq)==31281148705955613696 and freq[max(freq)]==2
def totals(k):
    return Counter(int(r['total_cost']) for r in rows('traces.csv') if int(r['weight'])==k)
assert totals(min(freq))=={2952:2,2954:2,2956:4,2958:2}
assert totals(max(freq))=={2906:2}
print('PASS witness, support recurrence and extreme weights')
