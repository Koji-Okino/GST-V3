"""Check population products by integer evaluation and reconstruct v3.19 coefficients."""
from intervals import *
from itertools import product as cartesian
from math import factorial


def digits(factors):
    # All coefficients are nonnegative. Evaluating at one bounds each coefficient.
    base = 1 + prod(sum(f.values()) for f in factors)
    coded = prod(sum(n*pow(base,k) for k,n in f.items()) for f in factors)
    seq = []
    while coded:
        coded,r = divmod(coded,base)
        seq.append(r)
    assert sum(seq) == base-1
    return seq


def alternate(box,terminal,expected):
    factors = []
    for row in box:
        term = Counter()
        for w in row:
            for u in CLOSED[w]:
                if terminal and LOW[u]:
                    continue
                p = poly(w,u)
                lengths = [k for k,n in enumerate(p) if n]
                term[min(lengths)+64*(max(lengths)-min(lengths))] += 1
        factors.append(term)
    assert sum(max(k%64 for k in f) for f in factors)<=58
    pairs = [(i%64,i//64,n) for i,n in enumerate(digits(factors)) if n]
    assert [list(t) for t in sorted(pairs)] == expected['by_minimum_and_spread']
    assert sum(t[2] for t in pairs)==expected['count']
    assert [sum(n for m,d,n in pairs if d==j) for j in range(4)]==expected['spread']


def history_totals(box):
    # Sum over all reduced lower profiles before multiplying scaled EGFs.
    factors = []
    denominator = 1
    for row in box:
        paths_here = Counter()
        for w in row:
            for u in CLOSED[w]:
                if not LOW[u]:
                    paths_here.update(dict(enumerate(poly(w,u))))
        scale = factorial(max(paths_here))
        denominator *= scale
        factors.append({k:n*(scale//factorial(k)) for k,n in paths_here.items()})
    seq = []
    for i,n in enumerate(digits(factors)):
        x,r = divmod(n*factorial(i),denominator)
        assert not r
        seq.append(x)
    return seq


def rule_counts(box):
    equal,cover,swaps = 1,0,0
    types = Counter()
    for row in box:
        k = len(row)
        links = sum(len(EDGE[w]) for w in row)
        swaps,cover = swaps*k+cover*links,cover*k+equal*links
        for t in [4,6,7,8,14]:
            types[str(t)] = types[str(t)]*k + equal*sum(
                r['upper'] in row and r['size']==t for r in BOOK)
        equal *= k
    types['swap'] = swaps
    return types


def small_product():
    # Explicit two-coordinate test of the disconnected-interior criterion.
    a,b = (ID[old.CAPS[i]] for i in (0,5))
    states = list(cartesian(CLOSED[a],CLOSED[b]))
    total = 0
    dis = Counter()
    for w,v in states:
        for u,x in cartesian(CLOSED[w],CLOSED[v]):
            total += 1
            if w==u or v==x:
                pair = (v,x) if w==u else (w,u)
                if pair in KIND:
                    dis[str(KIND[pair])]+=1
            elif u in EDGE[w] and x in EDGE[v]:
                dis['swap']+=1
    assert dis==concrete((CLOSED[a],CLOSED[b]))
    assert sum(distribution((CLOSED[a],CLOSED[b]),False).values())==total
    print("PASS",len(states),"states and",total,"endpoint pairs in the cap 0 and 5 product")


def main():
    data = read('data/census.json')
    earlier = read('parent/data/histories.json')
    for key,terminal in [('all',False), ('terminal',True)]:
        section = data[key]
        for name,b in IDEALS.items():
            alternate(b,terminal,section['ideals'][name])
        for name,t in TOP.items():
            alternate(tuple((w,) for w in t),terminal,section['sources'][name])
        for box,ref in zip(BOXES,section['disjoint'],strict=True):
            alternate(box,terminal,ref)
        totals = Counter()
        for r in section['disjoint']:
            totals.update({(m,d):n for m,d,n in r['by_minimum_and_spread']})
        assert [[m,d,n] for (m,d),n in sorted(totals.items())]==section['union']['by_minimum_and_spread']
        assert sum(totals.values()) == section['union']['count']
        print("PASS",key,"integer products and",len(totals),"nonzero classes")
    pieces = [history_totals(b) for b in BOXES]
    for p,r in zip(pieces,earlier['disjoint_class_histories']['saturated'],strict=True):
        assert p==r['coefficients']
    assert old.polyadd(pieces)==earlier['union_histories']['saturated']['coefficients']
    for name,b in IDEALS.items():
        assert history_totals(b)==earlier['ideal_histories']['saturated'][name]['coefficients']
    for name,t in TOP.items():
        assert history_totals(tuple((w,) for w in t))==earlier['source_histories']['saturated'][name]['coefficients']
    print("PASS all v3.19 saturated coefficients after summing over fixed lower endpoints")
    counts = sum((rule_counts(box) for box in BOXES),Counter())
    assert counts==data['concrete_rules']['by_kind']
    print("PASS concrete rules by prefix accumulation",sum(counts.values()))
    small_product()


if __name__=='__main__':
    main()
