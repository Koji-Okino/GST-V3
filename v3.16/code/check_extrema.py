"""Enumerate the two factors of the profile set and recover all tied extrema.

This check uses the 23 tests directly. No calls to the weighted recurrence.
Indices refer to v3.15 profiles, including the virtual exceptional ID 20.
"""
from base import P, V, emit, load, old
from collections import Counter
from itertools import product
from math import prod

groups = P['groups']
order = P['order']
tests = [set(load('previous/data/tests.json')[j]) for j in P['essential_indices']]
weights = {int(j): a for j, a in load('data/counts.json')['ordinary'].items()}
fixed = list(range(20)) + [j for g, a in groups.items() if len(a) == 1 for j in a[0]]
assert len(fixed) == 46 and set(fixed + [20]) == set(old.FIXED)
assert len(tests) == 23 and all(q & V[j] for q in tests for j in fixed)

def weight(ids):
    return prod(weights[j] for j in ids)

# Each option is labelled by the tests it solves. Options containing
# inactive IDs cannot occur in a cover by the v3.15 classification.
options = {}
for g in order:
    rows = []
    for i, ids in enumerate(groups[g]):
        solved = sum(1 << j for j, q in enumerate(tests)
                     if any(q.isdisjoint(V[k]) for k in ids))
        rows.append((i, solved, weight(ids) if all(k in weights for k in ids) else 0))
    options[g] = rows
free = [g for g in order if not any(m for _, m, _ in options[g])]
core = [g for g in order if g not in free]
assert len(free) == 6 and len(core) == 9

def enumerate_factor(keys, target):
    possible = [0] * (len(keys) + 1)
    for i in reversed(range(len(keys))):
        possible[i] = possible[i+1]
        for _, mask, w in options[keys[i]]:
            if w:
                possible[i] |= mask

    def visit(i, missing, value, choices):
        if missing & ~possible[i]:
            return
        if i == len(keys):
            assert not missing
            yield value, choices
            return
        for index, mask, w in options[keys[i]]:
            if w:
                yield from visit(i+1, missing & ~mask, value*w, choices+(index,))

    count = total = 0
    best, ties = {}, {}
    for value, choices in visit(0, target, 1, ()):
        count += 1
        total += value
        for name, sign in [('least', 1), ('greatest', -1)]:
            if name not in best or sign*value < sign*best[name]:
                best[name], ties[name] = value, []
            if value == best[name]:
                ties[name].append(choices)
    return count, total, best, ties

def main():
    a, s, u, c = enumerate_factor(core, (1 << len(tests))-1)
    b, t, v, f = enumerate_factor(free, 0)
    truth = load('data/weighted.json')
    assert (a, b) == (458344, 4992)
    assert a*b == truth['reduced_profiles'] == 2288053248
    assert s*t*weight(fixed) == truth['totals']['6']
    print('PASS', a, 'constrained tuples x', b, 'free tuples and exact six-bit sum')
    out = dict(constrained_groups=core, free_groups=free, constrained_tuples=a, free_tuples=b)
    for name, count, which in [('least',4096,min), ('greatest',24576,max)]:
        target = truth['extremes'][name]
        value = weight(fixed)*u[name]*v[name]
        assert value == target['multiplicity']
        ranks = {}
        for x, y in product(c[name], f[name]):
            choice = dict(zip(core, x))
            choice.update(zip(free, y))
            ids = fixed + [j for g in order for j in groups[g][choice[g]]]
            assert weight(ids) == value
            r = old.rank(ids+[20])
            assert r not in ranks
            ranks[r] = sum(len(V[j]) for j in ids)
        assert len(ranks) == count == len(c[name])*len(f[name])
        assert which(ranks) == target['profile_index']
        assert ranks[which(ranks)] == target['cost']
        for r in (min(ranks), max(ranks)):
            ids = old.unrank(r)
            assert old.rank(ids) == r and weight([j for j in ids if j!=20]) == value
        out[name] = dict(constrained_ties=len(c[name]), free_ties=len(f[name]),
                         profiles=count, first_profile_index=min(ranks),
                         last_profile_index=max(ranks), by_cost_six=dict(Counter(ranks.values())))
        print('PASS', name, out[name])
    emit('data/extrema.json', out)

if __name__ == '__main__':
    main()
