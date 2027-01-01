"""Check the finite classification and the positive half of every local list."""
from instance import *
from math import prod

def ortho(s):
    return frozenset(Z - set().union(*(a for a in F if a&s)))

def rectangles():
    # Every common neighbourhood is an intersection of single neighbourhoods.
    closed={frozenset(Z)}
    for z in sorted(Z):
        closed |= {s & ortho({z}) for s in closed}
    assert len(closed)==32 and all(ortho(ortho(s))==s and not s&ortho(s) for s in closed)
    assert {ortho(s) for s in closed}==closed
    results={}
    for k in (61,62):
        ex=[frozenset(s) for s in EXCLUDED[str(k)]]
        assert len(set(ex))==len(ex)==(9 if k==61 else 14)
        assert all(e in closed for e in ex)
        ok={s for s in closed if not any(s<=e for e in ex)}
        pairs=sorted([(sorted(s),sorted(ortho(s))) for s in ok
                      if ortho(s) in ok and min(s)<min(ortho(s))])
        assert len(pairs)==(4 if k==61 else 1)
        a,b,c=[SLOTS['J'+str(k)+x] for x in 'abc']
        must=({3},{16}) if k==61 else ({18},{64,78})
        for first,second in pairs:
            assert a<=((U-{k}-set(first))|{k-28})
            assert b<=((U-{k}-set(second))|{k-28})
        for name,t in zip('ab',must):
            assert all(t<=V[j] for j in LISTS['J'+str(k)+name])
        assert c==set.union(*(s-{k} for s in F if s&set.union(*must)))
        assert all({k,k-28}<=V[j] for j in LISTS['J'+str(k)+'c'])
        results[str(k)]=pairs
    return results

def main():
    assert len(ROWS)==len(set(V))==222 and len(set(tuple(r['labels']) for r in ROWS))==222
    assert all(v and v<=ALL for v in V)
    assert [tuple(sorted(v)) for v in V]==sorted([tuple(sorted(v)) for v in V],key=lambda t:(len(t),t))
    assert V[:21]==[frozenset({i}) for i in sorted(I)]
    for i,r in enumerate(ROWS):
        assert r['bits']==(7 if i==20 else 6)
        assert violations(r['labels'],CELLS,r['bits'])==r['removed']
    assert all(not(a<=b or b<=a) for a,b in combinations(V,2))
    assert len(F)==204 and len(Z)==21 and len(SLOTS)==40 and SLOTS.keys()==LISTS.keys()
    assert set().union(*map(set,LISTS.values()))==set(range(21,222))
    for name,req in SLOTS.items():
        assert I<=req<=ALL and LISTS[name]==[j for j,v in enumerate(V) if v.isdisjoint(req)]
        for j in LISTS[name]:
            assert V[j]&BASE==({int(name[1:3])} if name.startswith('J') else set())
    assert len(list(obligations()))==63
    R=rectangles()
    G=groups()
    supports=[set().union(*map(set,opts)) for opts in G.values()]
    assert all(not(a&b) for a,b in combinations(supports,2))
    assert all(len(opts)==len(set(opts)) and len(set(map(len,opts)))==1 for opts in G.values())
    assert all(tuple(sorted(set(t)))==t for opts in G.values() for t in opts)
    assert sum(len(opts[0]) for opts in G.values())==45
    assert sum(map(len,supports))==193
    assert len(G)==36 and sum(map(len,G.values()))==329
    assert prod(map(len,G.values()))==1241210880000
    assert len(I)==21 and BASE==I|J and M==set.intersection(*F)
    assert U==set.union(*F)
    assert all(u not in U for u in [33,34])
    assert all(not(q&h) for i,h in H.items() for q in [Q[i]])
    assert sum(map(len,LISTS.values()))==213
    out=dict(closed_sides=32,remaining_rectangles=R,required={k:sorted(s) for k,s in SLOTS.items()},
             option_counts={k:len(a) for k,a in G.items()},local_tests=len(list(obligations())),
             entries=sum(map(len,LISTS.values())),distinct_local_records=201,
             post_pairing_records=sum(map(len,supports)),candidate_options=sum(map(len,G.values())))
    check('data/local.json',out)
    print('PASS 222 labels, 40 lists, 32 closed sides, 36 disjoint groups')
if __name__=='__main__':main()
