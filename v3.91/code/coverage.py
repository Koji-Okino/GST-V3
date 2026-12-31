"""Produce one admissible event list per applicable test on each retained word.

The two enumerators choose opposite orders of the nontarget matchings.
Compare the sets of eligible tests, then check each selected list in both
orders. Tests on one word do not require a common placement of endpoints.
"""
from collections import Counter
from pathlib import Path
import sys

import independent as alt
import winding as main


def rows(name):
    return [s.split() for s in (main.ROOT / name).read_text('ascii').splitlines()]


def audit():
    residuals = {p: q for p, q, n in rows('data/candidates.txt')}
    trials = {p: tuple(alt.tests(p, q)) for p, q in residuals.items()}
    source = {tuple(row): i for i, row in enumerate(rows('data/survivors.txt'), 1)}
    retained = rows('results/survivors.txt')
    hist, empty = Counter(), Counter()
    output = []
    for profile, word in retained:
        marks = [main.S[ord(c.upper()) - 65] for c in word]
        windows = {e: main.slots(marks, word, e, q)
                   for e, q in main.degrees(profile).items()}
        other = {e: alt.forced_intervals(e, int(q), word, marks)
                 for e, q in zip(alt.EDGES, residuals[profile])}
        assert windows == other
        applicable = {(q, p, target) for q, p, target, _, _ in trials[profile]
                      if all(other[e] is not None for e in p + q)}
        passes = []
        for _, quartet, p, q, target, m, h in main.cases(profile):
            if any(windows[e] is None for e in p + q):
                continue
            applicable.remove((q, p, target))
            z = next(z for z in main.patterns(marks, p, q, target, windows)
                     if main.count(z, m, h)[-1])
            dual = z.translate(str.maketrans('abPQ', 'baQP'))
            symbols = ['P' if e in q else 'Q' if e in p else 'T' if e in target else ''
                       for e in marks]
            assert dual in alt.arrangements(symbols, other[q[0]] + other[q[1]],
                                           other[p[0]] + other[p[1]])
            n = m + (z.count('a') - z.count('b')) // 2
            assert alt.allowed(dual, n, h)
            assert sorted(main.count(z, m, h)[-3:-1]) == sorted(
                alt.trace(dual, n, direction) for direction in (1, -1))
            passes.append('/'.join((quartet, ''.join(target), z)))
        assert not applicable
        hist[len(passes)] += 1
        if not passes:
            empty[profile] += 1
        output.append(' '.join([str(source[profile, word]), profile, word,
                                str(len(passes)), *passes]))
    assert hist == {0: 138, 1: 352, 2: 208, 3: 382, 4: 74, 5: 190, 9: 22}
    assert empty == {'110001123222121': 52, '110002122212122': 34, '111001122212212': 52}
    total = sum(k * v for k, v in hist.items())
    assert len(output) == 1366 and total == 3358
    print('Applicable tests per retained order (number, frequency):', sorted(hist.items()))
    print('Orders with no applicable test by profile:', sorted(empty.items()))
    print('Both matching orders checked for', total, 'passing lists on',
          len(output) - hist[0], 'retained orders.')
    return ('\n'.join(output) + '\n').encode('ascii')


if __name__ == '__main__':
    content = audit()
    if len(sys.argv) == 1:
        assert content == (main.ROOT / 'results/coverage.txt').read_bytes()
        print('All 1366 coverage rows match byte for byte.')
    elif len(sys.argv) == 3 and sys.argv[1] == '--export':
        with Path(sys.argv[2]).open('xb') as target:
            target.write(content)
    else:
        raise SystemExit('Usage: python3 -B code/coverage.py [--export NEW_FILE]')
