"""Mutation tests on a copy of the first proof. Require both checkers to reject."""
import limit
from copy import deepcopy
from check125 import stream_trees, data, orders, check
from audit125 import verify

i, original = next(stream_trees(data / "trees125.json"))
assert i == 2
tests = [lambda t: check(i, t), lambda t: verify(*orders[i][1:], t)]
for test in tests:
    assert test(original)['leaves'] == 612

def leaf(t):
    while len(t) == 3:
        t = t[1]
    return t[0]

for name, mutate in [
    ('missing child', lambda t: t.pop()),
    ('negative triangle index', lambda t: t[0].__setitem__(0, -1)),
    ('zero left weight', lambda t: t[0].__setitem__(1, 0)),
    ('negative right weight', lambda t: t[0].__setitem__(2, -1)),
    ('reversed children', lambda t: t.__setitem__(slice(1,3), [t[2], t[1]])),
    ('empty sum', lambda t: leaf(t).clear()),
    ('duplicate row index', lambda t: leaf(t).insert(0, leaf(t)[0])),
    ('negative strict multiplier', lambda t: leaf(t)[0].__setitem__(1, -leaf(t)[0][1])),
    ('unit change', lambda t: leaf(t)[0].__setitem__(1, leaf(t)[0][1]+1)),
    ('zero multiplier', lambda t: leaf(t)[0].__setitem__(1, 0)),
    ('out-of-range row', lambda t: leaf(t)[-1].__setitem__(0, 10**9)),
]:
    t = deepcopy(original)
    mutate(t)
    for test in tests:
        try:
            test(t)
        except AssertionError:
            continue
        raise RuntimeError("Undetected mutation " + name)
    print("Rejected twice:", name)
for test in tests:
    assert test(original)['leaves'] == 612
print("Both verifiers accepted the unchanged proof before and after the tests.")
