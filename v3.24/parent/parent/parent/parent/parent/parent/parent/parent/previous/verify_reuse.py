"""Maximum retention, the exact repair condition, and direct hitting-set checks."""
from profiles import *
from verify_counts import minima

def residual(bad):
    assert bad[:21]==[frozenset({x}) for x in sorted(I)]
    k,opts,_=minima(bad[21:])
    assert k==17
    return {frozenset(t)|I for t in opts}

def main():
    data=load('data/profiles.json')
    possible=data['possible']
    related=[[j for j in possible if V[j]<=v] for v in map(frozenset,(r['removed'] for r in OLD))]
    assert len(OLD)==72 and all(len(s)<=1 for s in related)
    lost=[j for j,x in enumerate(related) if not x]
    assert lost==[23,42,43,50,52,58,67]
    keep=[j for j,x in enumerate(related) if x]
    mapped=[related[j][0] for j in keep]
    assert len(set(mapped))==len(mapped)==65
    exact=[j for j in keep if OLD[j]==ROWS[related[j][0]]]
    assert len(exact)==57
    bad=[frozenset(OLD[j]['removed']) for j in keep]
    holes=residual(bad)
    catalogue=set(map(frozenset,F))
    assert len(holes)==240 and catalogue<=holes
    queries=holes-catalogue
    core=set.union(*(set(q) for q in queries))
    assert len(queries)==36 and len(core)==44 and core==SLOTS['J62a']
    assert all(139 in q and 62 not in q for q in queries)
    assert all(any(q.isdisjoint(v) for v in V) for q in queries)
    choices=LISTS['J62a']
    expected={frozenset([6,18,19,41,62,67,a,b,c]) for a in [5,63]
              for b in [27,72] for c in [28,73]}
    assert {V[j] for j in choices}==expected
    assert {j for j,v in enumerate(V) if v.isdisjoint(core)}==set(choices)
    assert sum(map(len,bad))==425
    for i in choices:
        assert rank(mapped+[i])>=0 and V[i].isdisjoint(core)
        assert weight(mapped+[i])==(237,57)
    # Also check the displayed cost-minimizing profile directly.
    best=data['first_min_cost_profile']
    assert residual([V[i] for i in best])==catalogue
    assert sum(len(V[j]) for j in best)==216
    confirm=dict(old_ids_retained=keep,old_ids_excluded=lost,exact_reduced_matches=exact,
                 contained_reduced_ids=related,minimum_unsolved=38,unsolved_count=len(holes),
                 compatible_holes=sorted(sorted(q) for q in queries),required_union=sorted(core),
                 best_new_records=choices,minimum_cost_with_maximum_retention=434,
                 reduced_indices=[rank(mapped+[i]) for i in choices])
    check('data/reuse.json',confirm)
    print('PASS 65 retained, 36 holes, union 44, eight minimum-cost replacements')
if __name__=='__main__':
    main()
