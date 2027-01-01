"""Check all positive sides and the accounting of the lower-bound certificate."""
from itertools import combinations, product
from model import (I, M, J, U, ALL, BASE, F, H, TRIPLES, GROUPS, read,
                   probes, records, targets, compare, checked)


def check():
    bank = records()
    bad = [set(r[2]) for r in bank]
    def solutions(q):
        return [i for i,v in enumerate(bad) if not v & q]
    def positive(q):
        assert q <= ALL and len(q) <= 38
        assert any(not q & v for v in bad)
    Q = probes()
    assert len(Q) == 29 and len(BASE) == 28
    assert [i for g in GROUPS for i in g] == list(range(29))
    ids = []
    for q in Q:
        positive(q)
        assert BASE <= q
        ids.append(solutions(q))
    for i,c in product(range(len(F)),sorted(I)):
        positive(F[i] - {c})
    # For k in J, every extension which still omits k is positive.
    tests = 0
    for k in J:
        for a in F:
            q = a - {k}
            assert len(q) == 37
            available = solutions(q)
            assert len(available) >= 2
            assert all(a & bad[j] == {k} for j in available)
            assert set.intersection(*(bad[j] for j in available)) == {k}
            for x in ALL - a:
                assert any(x not in bad[j] for j in available)
                tests += 1
    counts = {}
    for j,h in H.items():
        q = Q[j]
        assert not h & q and len(q) == 37
        ext = ALL - q - h
        for x in ext:
            positive(q | {x})
        assert set.union(*(q | {x} for x in ext)) == ALL - h
        counts[j] = len(ext)
    cross = [Q[i] | Q[j] for g,h in combinations(GROUPS,2) for i,j in product(g,h)]
    assert len(cross) == 400
    pairs = [p for g in TRIPLES for p in combinations(g,2)]
    rows = read("evidence/pair_witnesses.json")
    assert len(rows) == 6 and [tuple(r["probes"]) for r in rows] == pairs
    for (i,j),row in zip(pairs,rows):
        _,b,v = checked(row)
        assert b == 6 and (Q[i] | Q[j]).isdisjoint(v)
    neg = list(targets())
    assert len(neg) == 615 and len(set(map(frozenset, neg))) == 521
    assert neg[213:613] == cross and all(I <= a <= ALL for a in neg)
    assert all(not solutions(t) for t in neg)
    assert all(not t.isdisjoint(c) for t in neg for c in bad)
    categories = {}
    for i,v in enumerate(bad):
        key = tuple(sorted(v & BASE))
        assert len(key) <= 1
        categories.setdefault(str(key[0]) if key else "base", []).append(i)
    expect = {str(i):1 for i in I}
    expect.update({str(i):3 if i in (61,62) else 2 for i in J})
    expect["base"] = 29
    assert {k:len(v) for k,v in categories.items()} == expect
    return dict(base=sorted(BASE),record_groups=categories,
                common=sorted(M),support=sorted(U),probe_solutions=ids,
                positive_extensions_J=tests,positive_extensions_special=counts,
                cross_pairs=len(cross),compatible_pairs=len(pairs),
                triples=2,probe_cover=27,probe_packing=25,base_cost=29,
                lower_parts=[21,10,6,29],full_minimum=66,six_minimum=65,
                negative_rows=len(neg),distinct_negative_sets=len(set(map(frozenset,neg))))


if __name__ == "__main__":
    r = check()
    compare("lower_results.json",r)
    print({k:v for k,v in r.items() if isinstance(v,int)})
