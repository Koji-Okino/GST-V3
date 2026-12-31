"""Check all ties and their rank endpoints using the 49 original tests.

A state returns the number of accepted suffixes, their extreme weight,
the cost histogram among ties and the first and last tied suffix ranks.
Ranks are relative to this state, before any multiplicity weighting.
"""
from collections import Counter
from functools import cache
from aggregate import cost, fixed, load, old, order, weight

@cache
def visit(i, mask, sign):
    if mask & old.DEAD[i]:
        return 0, None, Counter(), None, None
    if i == len(order):
        return 1, weight(fixed), Counter({cost(fixed): 1}), 0, 0
    count = 0
    best = first = last = None
    histogram = Counter()
    for opt, failures in zip(old.G[order[i]], old.FAIL[order[i]]):
        n, m, h, a, b = visit(i+1, mask & failures, sign)
        if not n:
            continue
        v = m * weight(opt)
        assert v > 0
        if best is None or sign*v > sign*best:
            best = v
            histogram.clear()
            first = count+a
        if v == best:
            histogram.update({k+cost(opt): value for k, value in h.items()})
            last = count+b
        # Every feasible branch contributes to the next rank offset.
        count += n
    return count, best, histogram, first, last

def main():
    data = load('data/extrema.json')
    reference = load('data/weighted.json')['extremes']
    for name, sign, pick in [('least', -1, min), ('greatest', 1, max)]:
        n, m, h, a, b = visit(0, old.ALLMASK, sign)
        t = data[name]
        assert n == 2288053248 and m == reference[name]['multiplicity']
        assert sum(h.values()) == t['profiles']
        assert (a,b) == (t['first_profile_index'], t['last_profile_index'])
        assert pick(a,b) == reference[name]['profile_index']
        assert dict(h) == {int(k): v for k,v in t['by_cost_six'].items()}
        print('PASS 49 tests', name, sum(h.values()), a, b, dict(sorted(h.items())))

if __name__ == '__main__':
    main()
