#!/usr/bin/env python3
"""Independent v3.91 enumeration using oriented coordinate-axis crossings.

Run with Python 3, optionally passing a directory containing the v3.90
candidates.txt and survivors.txt. No other verification program is imported.
The two analytic branches are traced separately in integer quarter turns.
"""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LABELS = "12345"
EDGES = tuple(i+j for i, j in combinations(LABELS, 2))
SPLITS = tuple(LABELS) + EDGES


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def forced_intervals(edge, degree, word, marks):
    """One tuple of possible gaps per forced root. None means unsaturated."""
    if degree == 0:
        return ()
    i, j = edge
    seen = []
    for k, split in enumerate(marks):
        if (i in split) != (j in split):
            # Sign of the difference before removing its forced factors.
            seen.append((k, word[k].isupper() == (i in split)))
    if not seen:
        return None
    windows = []
    for a, (left, value) in enumerate(seen):
        right, following = seen[(a+1) % len(seen)]
        if right <= left:
            right += len(word)
            # The original difference is odd of degree nine.
            following = not following
        # Strictly intermediate marks are all invisible, each contributing
        # one sign change to the product of the forced factors.
        if (value != following) ^ bool((right-left-1) % 2):
            windows.append(tuple(t % len(word) for t in range(left, right)))
    require(len(windows) <= degree and (degree-len(windows)) % 2 == 0,
            (edge, word, degree, windows))
    return tuple(windows) if len(windows) == degree else None


def matchings(quartet):
    first = quartet[0]
    for second in quartet[1:]:
        yield (first+second, ''.join(x for x in quartet if x not in (first, second)))


def tests(profile, residual):
    d = dict(zip(SPLITS, map(int, profile)))
    q = dict(zip(EDGES, map(int, residual)))
    require(sum(d.values()) == 19, profile)
    for edge, degree in q.items():
        forced = sum(t for s, t in d.items() if (edge[0] in s) == (edge[1] in s))
        require(forced+degree == 9, (profile, edge))
    for quartet in combinations(LABELS, 4):
        triple = tuple(matchings(quartet))
        for target in triple:
            # Either order of the other matchings is valid.
            p, r = reversed([u for u in triple if u != target])
            total = [sum(2*d[e]+q[e] for e in u) for u in (p, r, target)]
            require(len(set(total)) == 1, (profile, quartet))
            if any(q[e] for e in p+r):
                yield p, r, target, sum(d[e] for e in p), sum(d[e] for e in target)


@lru_cache(None)
def gap_orders(a, b):
    """All strings of a denominator and b numerator endpoints in one gap."""
    return tuple(''.join('a' if i in subset else 'b' for i in range(a+b))
                 for subset in combinations(range(a+b), a))


def arrangements(symbols, den, num):
    """Place the forced endpoints for this single test only."""
    for placement in product(*(den+num)):
        count_a = Counter(placement[:len(den)])
        count_b = Counter(placement[len(den):])
        choices = [gap_orders(count_a[i], count_b[i]) for i in range(len(symbols))]
        for gaps in product(*choices):
            cycle = ''.join(mark+gap for mark, gap in zip(symbols, gaps))
            # Each endpoint toggles the sign of B/A. Either parity of
            # endpoints can enter the first forbidden interval, even if
            # the target has no recorded real root.
            starts = [j for j, x in enumerate(cycle) if x in 'ab']
            require(len(starts) >= 2 and len(starts) % 2 == 0, cycle)
            for start in starts[:2]:
                yield cycle[start:]+cycle[:start]


def turn(axes):
    """Signed quarter turns between successive coordinate-axis contacts."""
    angle = 0
    for (x, y), (u, v) in zip(axes, axes[1:]):
        # Between contacts the curve lies in one closed quadrant.
        require(x*u+y*v >= 0, axes)
        angle += x*v-y*u
    return angle


def trace(cycle, m, polarity):
    """Return the remaining zero budget of one branch, or None if impossible."""
    x = 1                           # sign of P
    u, v = polarity, 0              # direction of +/- sqrt(B/A) Q
    turns = 2*m + cycle.count('a')   # large arc and pole indentations
    demand = changes = 0
    axes = []
    signs = []
    for event in cycle:
        if event in 'ab':
            if v == 0:             # start a forbidden interval
                if signs:
                    signs.append(u if event == 'a' else x)
                    changes += sum(a != b for a, b in zip(signs, signs[1:]))
                    signs = []
                u, v = (0, u) if event == 'a' else (0, -u)
                axes = [(0, v) if event == 'a' else (x, 0)]
            else:                  # enter a real interval
                axes.append((0, v) if event == 'a' else (x, 0))
                turns += turn(axes)
                u, v = (-v, 0) if event == 'a' else (v, 0)
                signs = [u if event == 'a' else x]
        elif event == 'P':
            if v:
                axes.append((0, v))
            else:
                signs.append(u)
            x = -x
        elif event == 'Q':
            if v:
                axes.append((x, 0))
            else:
                signs.append(x)
            u, v = -u, -v
        else:
            require(event == 'T', cycle)
            if v:
                return None
            if x == u:
                signs.append(x)
            else:
                demand += 2
    # The last real interval crosses infinity. Homogeneity transports
    # the first endpoint sign by (-1)^m.
    require((x, u, v) == ((-1)**m, polarity*(-1)**m, 0), cycle)
    signs.append((polarity if cycle[0] == 'a' else 1)*(-1)**m)
    changes += sum(a != b for a, b in zip(signs, signs[1:]))
    require(turns >= 0 and turns % 2 == 0, (cycle, turns))
    room = turns//2 - demand - changes
    require(room % 2 == 0, (cycle, room))
    return room


@lru_cache(None)
def allowed(cycle, m, h):
    left = trace(cycle, m, 1)
    if left is None:
        return False
    right = trace(cycle, m, -1)
    hidden = h-cycle.count('T')
    require(hidden >= 0 and hidden % 2 == 0, cycle)
    # Each unrecorded pair of target degrees needs four zeros on one sheet.
    return min(left, right) >= 0 and left//4+right//4 >= hidden//2


def survives(word, residual, trials):
    marks = tuple(SPLITS[ord(c.upper())-65] for c in word)
    intervals = {e: forced_intervals(e, int(t), word, marks)
                 for e, t in zip(EDGES, residual)}
    for p, r, target, m, h in trials:
        if any(intervals[e] is None for e in p+r):
            continue
        den = intervals[p[0]] + intervals[p[1]]
        num = intervals[r[0]] + intervals[r[1]]
        key = {e: symbol for pair, symbol in zip((p, r, target), 'PQT') for e in pair}
        symbols = tuple(key.get(s, '') for s in marks)
        if not any(allowed(cycle, m, h) for cycle in arrangements(symbols, den, num)):
            return False
    return True


def run(data):
    rows = [line.split() for line in (data/'candidates.txt').read_text('ascii').splitlines()]
    words = [tuple(line.split()) for line in (data/'survivors.txt').read_text('ascii').splitlines()]
    require(len(rows) == 17 and len(words) == len(set(words)) == 2930, 'input dimensions')
    require(Counter(p for p, w in words) == {p: int(n) for p, q, n in rows}, 'input counts')
    bank = {p: (q, tuple(tests(p, q))) for p, q, n in rows}
    keep = [(p, w) for p, w in words if survives(w, *bank[p])]
    counts = Counter(p for p, w in keep)
    print('profile          input excluded retained')
    for p, q, n in rows:
        print(f'{p} {int(n):6} {int(n)-counts[p]:8} {counts[p]:8}')
    print(f'{"total":15} {len(words):6} {len(words)-len(keep):8} {len(keep):8}')
    require(len(keep) == 1366, 'unexpected survivor count')
    output = ''.join(f'{p} {w}\n' for p, w in keep).encode('ascii')
    expected = ROOT/'results'/'survivors.txt'
    if expected.is_file():
        require(output == expected.read_bytes(), 'survivors.txt differs')
        print('Exact survivor list matches results/survivors.txt.')
    else:
        print('No results/survivors.txt provided for comparison.')
    return output


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data', nargs='?', type=Path, default=ROOT/'data')
    run(parser.parse_args().data)
