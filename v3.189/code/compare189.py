"""Compare allocations, real multisets and complete walks, not just row counts.
Both searches implement the same local hypotheses. Rejection reasons 1 and 2
refer to the reciprocal identity and differential signs, respectively.
"""
from collections import Counter
import csv
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
forward = run_path(str(here/'boundary189.py'))
reverse = run_path(str(here/'reverse189.py'))


def labels(mask):
    return ''.join(str(i + 1) for i in range(5) if mask & (1 << i))


def decode(event):
    kind, x, y = event
    if kind == 'T':
        return kind + labels(y) + labels(x)
    if kind == 'L':
        return kind + ''.join(sorted((labels(x), labels(y))))
    return kind + labels(x) + labels(y)


def encode_step(step):
    event, state = step
    order = reverse['ORDERS'][state & reverse['REV']]
    u = 1 if state & reverse['U'] else -1
    psi = 1 if state & reverse['PS'] else -1
    return ''.join(map(labels, order)), u, psi, decode(event)


def left(row):
    v = forward['V']
    w = dict(zip(list(v) + forward['edges'], map(int, row['profile']), strict=True))
    e = dict(zip(forward['edges'], map(int, row['edges'].split(',')), strict=True))
    for plan in forward['covers'](w, e):
        events = tuple(sorted(plan))
        yield (events,)
        for key, weak, bag in forward['expand'](w, plan):
            yield events, tuple(sorted(bag))
            missing = ''.join(i for i in v if w[i] == 0 and weak.count(i) == 1)
            for walk in forward['travel'](key, bag, missing):
                positive = sum(t[0] in 'SZ' and u > 0 for o, u, p, t in walk)
                if all(t[0] != 'R' for t in plan) and positive == sum(t[0] in 'SZ' for t in plan):
                    reason = 1
                elif forward['fail'](walk, plan):
                    reason = 2
                else:
                    raise AssertionError('Unexpected survivor')
                yield events, walk, reason
    forward['transit'].cache_clear()
    forward['incoming'].cache_clear()


def right(row):
    v = reverse['LABELS']
    w = dict(zip(v, map(int, row['profile'][:5]), strict=True))
    for full in reverse['all_allocations'](row['profile']):
        events = tuple(sorted(map(decode, full)))
        yield (events,)
        for key, weak, real in reverse['multisets'](w, full):
            yield events, tuple(sorted(map(decode, real)))
            missing = tuple(i for i in v if not w[i] and weak.count(i) == 1)
            for hist in reverse['backward'](key, real, missing):
                yield events, tuple(map(encode_step, hist)), reverse['classify'](hist, full)
    reverse['incoming'].cache_clear()
    reverse['sample'].cache_clear()


def main():
    table = here.parent/'data/boundary188.tsv'
    rows = list(csv.DictReader(table.read_text(encoding='ascii').splitlines(), delimiter='\t'))
    assert len(rows) == 54
    counts = Counter()
    for i, row in enumerate(rows, 1):
        a, b = Counter(left(row)), Counter(right(row))
        assert a == b, i
        counts.update(len(k) for k in a.elements())
    assert counts == {1:18222, 2:1385, 3:868}
    print('Identical multisets on 54 rows')
    print('18222 allocations, 1385 real selections, 868 complete walks with decisions')


if __name__ == '__main__':
    main()
