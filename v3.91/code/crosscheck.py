"""Check every recorded event list against the second angle implementation."""
from winding import ROOT, count, degrees, EDGES
from independent import trace
from collections import Counter
from itertools import combinations

if not __debug__:
    raise RuntimeError("Enable assertions")
def rows(f):
    return [line.split() for line in (ROOT/f).read_text().splitlines()]

inputs=rows("data/survivors.txt")
events=rows("results/events.txt")
certs=rows("results/certificates.txt")
assert len(certs)==1564 and len(events)==6869
items={}
labels=Counter()
for i,p,w,r,quad,p1,p2,q1,q2,t1,t2,m,h,lists in certs:
    assert inputs[int(i)-1]==[p,w] and i not in items
    assert sorted((p1,p2,q1,q2,t1,t2))==[''.join(pair) for pair in combinations(quad,2)]
    assert all(sorted(a+b)==list(quad) for a,b in [(p1,p2),(q1,q2),(t1,t2)])
    deg=dict(zip(EDGES,map(int,p[5:])))
    q=degrees(p)
    assert int(r)==sum(q[x] for x in (p1,p2,q1,q2))
    assert int(m)==deg[p1]+deg[p2] and int(h)==deg[t1]+deg[t2]
    items[i]=(int(m),int(h),int(r),int(lists))
assert set(items)==set(row[0] for row in events)
assert all(len(row)==12 for row in events)
assert len({(row[0],row[1]) for row in events})==len(events)
for i,z,*values,why in events:
    m,h,r,n=items[i]
    assert z.count('a')+z.count('b')==r
    v=count(z,m,h)
    assert list(map(int,values))==list(v[:-1]) and not v[-1]
    assert why==('negative' if min(v[-3:-1])<0 else 'hidden')
    rp,rm=trace(z,m,1),trace(z,m,-1)
    assert (rp,rm)==v[-3:-1]
    labels[i]+=1
    # Recut at each entry endpoint. The two branches may be exchanged.
    starts=[k for k,c in enumerate(z) if c in 'ab'][::2]
    for k in starts:
        rot=z[k:]+z[:k]
        vr=count(rot,m,h)
        assert not vr[-1] and sorted(vr[-3:-1])==sorted((rp,rm))
    # Interchange the first two matchings. The budgets are invariant as a pair.
    swapped=z.translate(str.maketrans("abPQ","baQP"))
    n=m+(z.count('a')-z.count('b'))//2
    dual=count(swapped,n,h)
    assert not dual[-1] and sorted(dual[-3:-1])==sorted((rp,rm))
assert all(labels[i]==v[-1] for i,v in items.items())
assert items['2875']==(3,3,2,3)
assert [tuple(row[1:]) for row in events if row[0]=='2875']==[
    tuple(x.split()) for x in ('aPbTQ 2 4 3 1 0 0 1 2 2 hidden',
                                'abTQP -2 3 4 0 1 1 0 2 2 hidden',
                                'baTQP -2 3 4 0 1 1 2 2 0 hidden')]
assert items['477']==(3,4,6,128)
assert '477 aPbQQababQ 6 6 3 0 0 2 1 4 2 hidden'.split() in events
print('Verified 1564 witnesses and all 6869 lists by a second turn count.')
print('All cut-entry rotations and matching interchanges preserve the unordered remainders.')
print('Examples at input lines 2875 and 477 verified.')
