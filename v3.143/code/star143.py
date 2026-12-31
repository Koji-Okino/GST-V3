"""Check the centered cubic test and compare the surviving profiles."""
import limit
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LABELS = tuple(range(5))
SPLITS = tuple((i,) for i in LABELS) + tuple(combinations(LABELS, 2))


def centered_cubics():
    for i in LABELS:
        J = tuple(j for j in LABELS if j != i)
        for j in J[1:]:
            A = {J[0], j}
            sign = {s: (1 if s in A else -1) for s in J}
            order = []
            for split in SPLITS:
                p = tuple(int(k in split) for k in LABELS)
                u = {k: 3*p[k] + p[i] - sum(p[l] for l in J) for k in J}
                value = sum(sign[k]*prod(u[l] for l in J if l != k) for k in J)
                if split == (i,):
                    assert value == 0
                    order.append(1)
                elif len(split) == 1:
                    assert value == -3*sign[split[0]]
                    order.append(0)
                elif i in split:
                    assert all(u[k] == 3*int(k in split) for k in J)
                    assert value == 0
                    order.append(2)
                elif sign[split[0]] != sign[split[1]]:
                    assert value == 0
                    order.append(1)
                else:
                    assert value == 12*sign[split[0]]
                    order.append(0)
            assert Counter(order) == {2: 4, 1: 5, 0: 6}
            yield tuple(order)


def main():
    original = (ROOT/'data'/'profiles142.txt').read_bytes()
    assert sha256(original).hexdigest() == '25da495fc084fe114c71aeb3eba94c5e81e349e84357bc1e28b11de87e433515'
    lines = original.decode('ascii').splitlines()
    tests = tuple(centered_cubics())
    assert len(tests) == len(set(tests)) == 15
    print('Centered tests:', len(tests))
    passed = []
    fails = []
    totals = Counter()
    for s in lines:
        w = tuple(map(int, s))
        assert len(w) == 15 and sum(w) == 18
        assert all(i >= 5 for i, a in enumerate(w) if a == 3)
        active = [sum(a*b for a, b in zip(w, row, strict=True)) for row in tests
                  if any(a and b == 0 for a, b in zip(w, row, strict=True))]
        score = max(active, default=0)
        if score > 27:
            fails.append(s)
            print('Excluded', s, 'maximum visible order', score)
            assert score == 28
        else:
            passed.append(s)
            totals[w.count(3)] += 1
    assert fails == ['000003332202111', '000003333111111',
                     '100003110333111', '100003111333110']
    assert len(lines) == 968 and len(passed) == 964
    assert max(totals) == 3 and totals[0] == 274
    print('Survivors by number of weights three:', sorted(totals.items()))
    print('Survivors by support size:', sorted(Counter(15-s.count('0') for s in passed).items()))
    assert (ROOT/'data'/'profiles143.txt').read_text('ascii').splitlines() == passed
    print('All 964 profiles agree.')


if __name__ == '__main__':
    main()
