"""Build the interval census, the bridge catalogue and exact rule counts."""
from intervals import *


def describe(d):
    flat = [[m,j,n] for (m,j),n in sorted(d.items()) if n]
    widths = [sum(n for m,j,n in flat if j == k) for k in range(4)]
    assert sum(widths) == sum(d.values()) and all(n > 0 for m,j,n in flat)
    return dict(count=sum(widths), spread=widths, by_minimum_and_spread=flat)


def rule_summary(counts):
    # A seven-element interval has 1 x 2 choices. An eight-element one has 1 x 4.
    return dict(by_kind=dict(counts), total=sum(counts.values()),
                unequal=counts['6']+counts['8']+counts['14'],
                exponent_2=counts['6']+counts['7']+2*counts['8'],
                exponent_3=2*counts['14'])


def main():
    emit('data/vertices.json', [record(v) for v in V])
    emit('data/intervals.json', [[w,u,list(poly(w,u))] for w,u in PAIRS], True)
    emit('data/bridges.json', list(BOOK))
    nonuniform = [(w,u) for (w,u),(m,d) in STATS.items() if d]
    minimal = [(w,u) for w,u in nonuniform if not any(
        a in CLOSED[w] and u in CLOSED[b] and (a,b)!=(w,u) for a,b in nonuniform)]
    assert set(minimal) == {e for e,k in KIND.items() if k in (6,8,14)}
    assert all(all(poly(*e)[m:]) for e,(m,d) in STATS.items())
    assert Counter(KIND.values()) == {4:748,6:5,7:6,8:6,14:6}
    for w in V:
        assert old.polyadd(poly(w,u) for u in CLOSED[w] if not LOW[u]) == old.S[MASKS[w]]
    local = Counter(str(k) for k in KIND.values())
    caps = []
    for i,mask in enumerate(old.CAPS):
        v = ID[mask]
        pairs = [(w,u) for w in CLOSED[v] for u in CLOSED[w]]
        caps.append(dict(cap=i, vertex=v, size=len(CLOSED[v]), intervals=len(pairs),
                         spread=[sum(STATS[e][1]==d for e in pairs) for d in range(3)],
                         bridges=dict(Counter(str(KIND[e]) for e in pairs if e in KIND))))
    result = dict(vertices=len(V), local_edges=sum(map(len,EDGE)), intervals=len(PAIRS),
                  local_paths=sum(sum(poly(*e)) for e in PAIRS), cap_rows=caps,
                  local_nonuniform=len(nonuniform), local_minimal=len(minimal),
                  local_rules=rule_summary(local))
    for terminal, key in [(False, 'all'), (True, 'terminal')]:
        by_ideal = {k:distribution(b,terminal) for k,b in IDEALS.items()}
        inclusive = by_ideal['I'] + by_ideal['II'] + by_ideal['III']
        inclusive.subtract(by_ideal['intersection'])
        pieces = [distribution(b,terminal) for b in BOXES]
        whole = sum(pieces,Counter())
        assert inclusive == whole
        assert max(d for m,d in whole)==3
        result[key] = dict(ideals={k:describe(h) for k,h in by_ideal.items()},
                            disjoint=[describe(h) for h in pieces], union=describe(whole),
                            sources={k:describe(distribution(tuple((w,) for w in t),terminal))
                                     for k,t in TOP.items()})
        print(key, sum(whole.values()), result[key]['union']['spread'])
    assert result['all']['union']['by_minimum_and_spread'][0] == [0,0,822085189632000]
    assert result['terminal']['union']['by_minimum_and_spread'][0] == [0,0,1843200]
    counts = sum(map(concrete,BOXES),Counter())
    subtract = sum((concrete(IDEALS[k]) for k in NAMES),Counter())
    subtract.subtract(concrete(IDEALS['intersection']))
    assert counts == subtract
    result['concrete_rules'] = rule_summary(counts)
    print(result['concrete_rules'])
    emit('data/census.json',result)


if __name__ == '__main__':
    main()
