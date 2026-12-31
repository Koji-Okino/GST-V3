"""Two counting methods, minimal separating tests, weight spectrum and rank checks."""
from profiles import *
from math import prod
from random import Random

def count_masks():
    # Forward enumeration, retaining even doomed prefixes.
    hist=Counter({ALLMASK:1})
    for k in ORDER:
        if set(FAIL[k])=={ALLMASK}:
            for m in hist:
                hist[m]*=len(G[k])
            continue
        step=Counter()
        for old,n in hist.items():
            for m in FAIL[k]:
                step[old&m]+=n
        hist=step
    assert sum(hist.values())==prod(len(t) for t in G.values())==1241210880000
    assert len(hist)==175926 and hist[0]==2288053248
    essential=[i for i in range(49) if hist[1<<i]]
    union=sum(1<<j for j in essential)
    assert len(essential)==23 and all(m==0 or union&m for m in hist)
    return hist,essential

def active():
    d={k:set() for k in G}
    for k in set(G)-set(ORDER):
        d[k].add(0)
    @cache
    def walk(i,live):
        if i==len(ORDER):
            assert live==0
            return
        k=ORDER[i]
        for j,m in enumerate(FAIL[k]):
            if size(i+1,live&m):
                d[k].add(j)
                walk(i+1,live&m)
    walk(0,ALLMASK)
    some,always=set(range(21)),set(range(21))
    for k,opts in d.items():
        t=[set(G[k][j]) for j in opts]
        some.update(set.union(*t))
        always.update(set.intersection(*t))
    return {k:sorted(v) for k,v in d.items()},sorted(some),sorted(always)

def main():
    boxes=[{(k,i) for k in G for i,t in enumerate(G[k])
            if all(V[j]&q for j in t)} for q in TESTS]
    assert len(TESTS)==49 and all(len(q)==38 and I<=q<=ALL and q not in F for q in TESTS)
    assert all({k for k,_ in b}==set(G) for b in boxes)
    assert all(not(a<=b or b<=a) for a,b in combinations(boxes,2))
    assert all(any(q.isdisjoint(v) for v in V) for q in TESTS)
    hist,ess=count_masks()
    joint=spectrum()
    assert sum(joint.values())==hist[0]
    cost,overlap=Counter(),Counter()
    for (a,b),n in joint.items():
        cost[a]+=n
        overlap[b]+=n
    d,some,always=active()
    assert (len(some),len(always))==(139,49)
    assert set(cost)==set(range(216,252)) and cost[216]==49152
    assert set(overlap)==set(range(45,58)) and overlap[57]==1872
    assert max(b for a,b in joint if a==216)==52 and joint[216,52]==512
    assert min(a for a,b in joint if b==57)==231 and joint[231,57]==192
    assert all((V[i] in OLDV)==(ROWS[i] in OLD) for i in some)
    old14=sorted(ROWS.index(r) for r in OLD14)
    assert weight(old14)==(237,57)
    ix=rank(old14)
    assert unrank(ix)==old14
    rng=Random(315)
    tests=0
    for target in [None]+sorted(cost):
        n=size(cost=target)
        for j in [0,n-1]+[rng.randrange(n) for _ in range(8)]:
            ids=unrank(j,target)
            assert rank(ids,target)==j and all(any(q.isdisjoint(V[x]) for x in ids) for q in TESTS)
            assert target is None or weight(ids)[0]==target
            tests+=1
    for j in (-1,size()):
        try:unrank(j)
        except ValueError:pass
        else:raise AssertionError('Invalid index accepted')
    report=dict(order=ORDER,groups=G,options_used=d,fixed_before_filter=FIXED,
                total_candidates=sum(hist.values()),failure_masks=len(hist),reduced_profiles=hist[0],
                essential_indices=ess,essential_private_counts={j:hist[1<<j] for j in ess},
                possible=some,always=always,total_cost=dict(cost),old_overlap=dict(overlap),
                bivariate=[[a,b,n] for (a,b),n in sorted(joint.items())],
                first_min_cost_profile=unrank(0,min(cost)),v314_profile_index=ix,
                round_trips=tests)
    check('data/profiles.json',report)
    print('PASS',hist[0],'profiles, 23 sufficient and necessary tests,',tests,'round trips')
    print('v3.14 index',ix,'first least-cost profile',report['first_min_cost_profile'])
if __name__=='__main__':
    main()
