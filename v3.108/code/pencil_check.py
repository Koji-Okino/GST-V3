"""Check every line of indicators on the 141 retained inputs. Print one TSV row per input."""
import limit
from collections import Counter
from csv import DictReader
from functools import cache
from itertools import combinations
from math import lcm
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
ORDER = 'ABFHIJLNO'
BLOCKS = dict(zip('ABFGHIJKLMNO', '1 2 12 13 14 15 23 24 25 34 35 45'.split()))
E = {x: tuple(int((i in b) != ('5' in b)) for i in '1234') for x, b in BLOCKS.items()}
D = {x: 1 + int(x in ORDER[2:]) for x in E}


def det(rows):
    if not rows:
        return 1
    return sum((-1)**i * a * det([r[:i] + r[i+1:] for r in rows[1:]])
               for i, a in enumerate(rows[0]) if a)


@cache
def independent(xs):
    return any(det([tuple(E[x][j] for j in cols) for x in xs])
               for cols in combinations(range(4), len(xs)))


@cache
def closure(xs):
    assert independent(xs)
    return ''.join(y for y in E if not independent(xs + y))


LINES = sorted({closure(x + y) for x, y in combinations(E, 2)})


def witness(e, m, c, full):
    # Remove every split centered on the line. Outside it the pair has degree four.
    assert c in ('AJO', 'BHN')
    assert sum(D[x] for x in c) == 5 and sum(m[x] for x in c) == 4
    assert 'F' not in c
    s = {x: D[x] - m[x] - e * (x == 'F') for x in E}
    assert sum(s[x] for x in E if x not in c) == 8 - e
    planes = {x: ''.join(y for y in closure(c[:2] + x) if y not in c)
              for x in ORDER if x not in c and m[x] and not (e and x == 'F')}
    d = {x: 4 - sum(s[y] for y in p) - 2 * e * ('F' in p)
         for x, p in planes.items()}
    assert all(d[x] >= sum(m[y] for y in p if not (e and y == 'F'))
               for x, p in planes.items())
    degrees = ','.join(f'{x}={d[x]}({p})' for x, p in planes.items())
    singles = [x for x in d if m[x] == 1]
    if e:
        # A nonfull moving x generates the coefficient field together with q.
        for x in singles:
            if d[x] == 1:
                return degrees, 'q-degree', x + ' has degree at most 1 over q'
        assert len(singles) == 1
        x, = singles
        y, = [z for z in planes[x] if z in full]
        assert d[x] == 3 and (x, y) in (('L', 'J'), ('I', 'H'))
        return degrees, 'q-cubic', f'{x} has degree 2 over q, forcing a real root of {y}'

    # A full label generates on its own only when three OTHER full labels remain.
    if len(full) >= 4:
        graph = {k: {k * r // 2 for r in range(1, k) if k * r % 2 == 0}
                 for k in (2, 3, 4)}
        terms = [(x, graph[d[x]]) for x in d if x in full]
        assert terms
        allowed = set.intersection(*(a for _, a in terms))
        msg = ','.join(x + '={' + ','.join(map(str, sorted(a))) + '}' for x, a in terms)
        assert not allowed
        return degrees, 'graph', msg

    assert len(full) == 3 and len(singles) == 2
    x, y = singles
    k = lcm(2 * d[x], 2 * d[y])
    bound = d[x] * d[y]
    if k > bound:
        return degrees, 'product', f'{k} divides n, n <= {bound}'
    assert (x, y) in (('A', 'L'), ('B', 'I')) and 'F' in planes[x] and 'F' in full
    assert d[x] == d[y] == 3 and list(range(k, bound + 1, k)) == [6]
    return degrees, 'pencil-cubic', f'n=6, {x} has degree 2 over {y}, forcing a real root of F'


def main():
    with (ROOT / 'results/final.tsv').open(encoding='utf-8', newline='') as src:
        data = list(DictReader(src, delimiter='\t'))
    assert len(data) == 151
    assert len({(r['epsilon'], r['motion_' + ORDER]) for r in data}) == len(data)
    inputs = [r for r in data if r['result'] == 'retained']
    assert Counter(r['epsilon'] for r in inputs) == {'0': 101, '1': 40}
    out = ['motion_' + ORDER + '\tepsilon\tcenter\tdegrees(outside_plane_labels)\treason\twitness']
    hits, reasons, scans = Counter(), Counter(), Counter()
    exceptions = {}
    for row in inputs:
        e, v = int(row['epsilon']), row['motion_' + ORDER]
        assert len(v) == len(ORDER) and v.isdigit()
        m = dict.fromkeys(E, 0)
        m.update(zip(ORDER, map(int, v)))
        assert all(m[x] <= D[x] for x in E) and sum(m.values()) == 10
        assert not e or m['F'] == 1
        full = ''.join(x for x in ORDER if m[x] == 2)
        assert row['full'] == full and len(full) >= 3
        delta = {c: 9 - sum(D[x] + m[x] for x in c) for c in LINES}
        assert min(delta.values()) >= 0
        centers = [c for c in LINES if not delta[c]]
        if centers:
            hits[e] += 1
            if len(centers) > 1:
                assert centers == ['AJO', 'BHN'] and (e, v) == (0, '112202011')
        cols = [[], [], []]
        for c in centers:
            scans[e, c] += 1
            result = witness(e, m, c, full)
            reasons[e, result[1]] += 1
            if result[1].endswith('cubic'):
                exceptions[v] = c
            for col, z in zip(cols, result):
                col.append(z)
        out.append('\t'.join([v, str(e)] + [' | '.join(u) if u else '-' for u in [centers] + cols]))
    assert len(LINES) == 52
    assert reasons == {(0, 'graph'): 14, (0, 'product'): 10, (0, 'pencil-cubic'): 2,
                       (1, 'q-degree'): 10, (1, 'q-cubic'): 2}
    assert hits == {0: 25, 1: 12}
    assert scans == {(0, 'AJO'): 13, (0, 'BHN'): 13, (1, 'AJO'): 6, (1, 'BHN'): 6}
    assert exceptions == {'112202110': 'BHN', '112212001': 'AJO',
                          '011222110': 'BHN', '101212201': 'AJO'}
    assert len(out) == 142
    sys.stdout.buffer.write(('\n'.join(out) + '\n').encode('ascii'))


if __name__ == '__main__':
    main()
