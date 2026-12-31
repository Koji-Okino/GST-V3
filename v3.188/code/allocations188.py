"""Sparse generating series for the first two columns in Section 5.

An event of monomial t contributes 1/(1-t) for complex allocations.
For real multisets use 1/((1-yt)(1-t^2)), marking each real copy by y.
No order, sign or traversal routines are used.
"""
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
labels = range(5)
pairs = [frozenset(e) for e in combinations(labels, 2)]
splits = [frozenset([i]) for i in labels] + pairs


def count(profile, real):
    w = tuple(map(int, profile))
    singles, marks = w[:5], w[5:]
    r = tuple(15 - sum(d for s, d in zip(splits, w) if len(s & e) != 1)
              for e in pairs)
    assert min(r) >= 0 and sum(r) == 8
    # Remaining edges, Z budget, |K|, presence of R, M_0, M, N (Z added last).
    data = Counter({(r, 1, 0, False, 0, 0, 0): 1})

    def factor(size, terms, label=False, clear=None):
        nonlocal data
        # Local exponents for remaining split degree, distinction and R count.
        poly = Counter({(state, size, False, 0): value for state, value in data.items()})
        for name, cost, budget, used in terms:
            delta = dict(used)
            for ((a, b, k, reg, total, m, n), left, dist, nr), value in list(poly.items()):
                copies = 0
                while left >= cost and all(a[j] >= t for j, t in used):
                    copies += 1
                    left -= cost
                    b += budget
                    a = tuple(x-delta.get(j, 0) for j, x in enumerate(a))
                    dist = dist or name in 'TFJ'
                    if real:
                        nr += name == 'R'
                        total += name in 'STJ'
                    for v in range(copies, -1, -2) if real else (0,):
                        state = (a, b, k, reg, total, m+v*(name in 'STJ'),
                                 n+v*(name in 'BCDXYLU'))
                        poly[state, left, dist, nr] += value
        data = Counter()
        for ((a, b, k, reg, total, m, n), left, dist, nr), value in poly.items():
            if left or (clear is not None and (a[clear] or b < 0)):
                continue
            if label and not dist:
                if size == 0 or (real and nr == size):
                    continue
                k += int(real and size == 1)
            data[a, b, k, reg or bool(nr), total, m, n] += value

    for i, size in enumerate(singles):
        terms = [('S', 1, 0, ()), ('R', 1, -1, ()), ('W', 2, 0, ())]
        for tri in combinations([j for j in labels if i != j], 3):
            used = tuple((j, 1) for j, e in enumerate(pairs) if e <= set(tri))
            if all(r[j] for j, _ in used):
                terms += [(name, cost, 1, used) for cost, name in enumerate('TFJ')]
        factor(size, terms, label=True)
    for i, j in combinations(range(10), 2):
        if not pairs[i] & pairs[j] and r[i] and r[j]:
            factor(0, [(name, 0, 1, ((i, k), (j, h)))
                       for name, k, h in [('L', 1, 1), ('U', 1, 2), ('U', 2, 1)]])
    for j, size in enumerate(marks):
        factor(size, [(name, l, -int(l == 2), ((j, k-l),))
                      for name, (k, l) in zip('BCDXY', [(1,1), (2,2), (2,1), (3,1), (3,2)])],
               clear=j)
    if not real:
        return sum(data.values())
    result = 0
    for (a, b, k, reg, total, m, n), value in data.items():
        assert k and not any(a) and b >= 0
        for z in range(b, -1, -2):
            if n <= m+z and 2*k <= n+m+z and (reg or n != total+b):
                result += value
    return result


if __name__ == '__main__':
    root = Path(__file__).resolve().parents[1]
    profiles = [l.split()[3] for l in (root/'data/gap187.tsv').read_text('ascii').splitlines()
                if l.startswith('15\t5\t8\t')]
    rows = (root/'results/boundary188.log').read_text('ascii').splitlines()[1:19]
    assert len(profiles) == len(rows) == 18
    for real, total in [(False, 427974), (True, 20345)]:
        results = [count(p, real) for p in profiles]
        print('Real multisets' if real else 'Allocations', *results, flush=True)
        assert sum(results) == total
        assert results == [int(x.split()[2+real]) for x in rows]
    print('All 18 rows agree in both columns.')
