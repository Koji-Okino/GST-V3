"""Alternate trace calculation. Reuse only the v3.145 projection tests."""
import limit
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product

from flint import fmpz_mat
from fixed145 import assignments, blocks, direction, line, profiles, project, test

if not __debug__:
    raise RuntimeError('Enable assertions.')

ORDER = ('free', 'linear', 'plane', 'unequal', 'inconsistent')


def survivors():
    """Recover both possible lift weights, including zeros, at every mark."""
    for word in profiles:
        for c, weight in zip(blocks, word, strict=True):
            if weight != '1':
                continue
            b = project(c, word)
            if line(b) > 4:
                continue
            lifts = defaultdict(dict)
            base = max(set(range(5)) - set(c))
            for j, (B, v) in enumerate(zip(blocks, word, strict=True)):
                if B == c:
                    continue
                q = direction(c, j)
                # With the first nonzero projected difference positive, a
                # nonzero difference from the base index normalizes to +1.
                h = int((c[0] in B) != (base in B))
                assert h not in lifts[q]
                lifts[q][h] = int(v)
            assert all(sum(lifts[q].values()) == n for q, n in b.items())
            for m in assignments(b):
                cost = sum(max(0, max(lifts[q].values())-m[q]) for q in b)
                if cost > 4:
                    continue
                dim = test(tuple(sorted(m.items())))
                if dim and dim > 0:
                    yield word, c, m, lifts


@lru_cache(None)
def packets(m, w0, w1):
    # Count every feasible collection of 00, 01 and 11 pairs, including
    # collections with more than the minimum number of pairs.
    return tuple((0,)*a + (1,)*b + (2,)*c
                 for a, b, c in product(range(m+1), repeat=3)
                 if 2*a+b <= w0 and b+2*c <= w1 and w0+w1-a-b-c <= m)


@lru_cache(None)
def relation(rows):
    # Six rows span all three projected coordinates by the line bound.
    # Hence a plane covering at least six is found using a basis triple.
    assert len(rows) >= 7
    for triple in combinations(sorted(set(rows)), 3):
        if fmpz_mat([p[:3] for p in triple]).det() == 0:
            continue
        A = fmpz_mat(list(triple))
        kernel, dim = A.nullspace()
        assert dim == 1 and kernel[3, 0]
        f = tuple(int(kernel[i, 0]) for i in range(4))
        n = sum(sum(a*b for a, b in zip(f, row, strict=True)) == 0 for row in rows)
        if 6 <= n < len(rows):
            return 'inconsistent', None
        if n == len(rows):
            return 'linear', f
    return 'free', None


def check(rows, lifts):
    state, f = relation(rows)
    if state != 'linear':
        return state
    # Compare reflected weights by exact division. Test incidence with
    # the resulting planes using four-by-four determinants.
    points = {(0, 0, 0, f[3]): 1}
    for q, height in lifts.items():
        for h, w in height.items():
            r = -sum(x*y for x, y in zip(f, q+(h,), strict=True))
            quotient, remainder = divmod(r, f[3])
            if not remainder and quotient in height and height[quotient] != w:
                return 'unequal'
            if not w:
                continue
            for z in (h*f[3], r):
                p = tuple(f[3]*x for x in q)+(z,)
                points[p] = max(w, points.get(p, 0))
    assert fmpz_mat(list(points)).rank() == 4
    for triple in combinations(points, 3):
        if fmpz_mat(list(triple)).rank() != 3:
            continue
        weight = sum(w for p, w in points.items() if fmpz_mat(list(triple)+[p]).det() == 0)
        if weight > 9:
            return 'plane'
    return 'linear'


def main():
    trials = Counter()
    choices = defaultdict(set)
    for word, c, m, lifts in survivors():
        options = [packets(m[q], lifts[q].get(0, 0), lifts[q].get(1, 0)) for q in m]
        states = set()
        for packet in product(*options):
            rows = tuple(sorted(q+(v,) for q, values in zip(m, packet, strict=True)
                                for v in values))
            if sum(row[3] != 1 for row in rows) <= 4:
                states.add(check(rows, lifts))
        assert states
        choices[word, c].update(states)
        trials[len(c), min(states, key=ORDER.index)] += 1

    centers = Counter()
    remaining = Counter()
    for (word, c), states in choices.items():
        state = min(states, key=ORDER.index)
        centers[len(c), state] += 1
        if state in ('free', 'linear'):
            remaining[word] += 1
    distribution = Counter(remaining[word] for word in profiles)
    by_profile = Counter((remaining[word], word.count('3')) for word in profiles)

    assert sum(trials.values()) == 771 and len(choices) == 623
    assert [[trials[i, s] for s in ORDER] for i in (1, 2)] == [
        [598, 0, 0, 0, 45], [63, 7, 5, 4, 49]]
    assert [[centers[i, s] for s in ORDER] for i in (1, 2)] == [
        [479, 0, 0, 0, 24], [60, 7, 5, 4, 44]]
    assert distribution == {0: 588, 1: 248, 2: 90, 3: 34, 4: 4}
    assert [[by_profile[i, j] for j in range(4)] for i in range(5)] == [
        [146, 282, 131, 29], [73, 115, 43, 17], [44, 28, 17, 1],
        [8, 26, 0, 0], [3, 1, 0, 0]]
    assert sum(by_profile.values()) == 964
    n = sum(remaining.values())
    assert n == 546 and 10940-n == 10394
    for label, counts in (('Assignments', trials), ('Centers', centers)):
        print(label, *ORDER)
        for i in (1, 2):
            print(i, *(counts[i, s] for s in ORDER))
    print('Profiles by open centers:', sorted(distribution.items()))
    print('Profiles by open centers and number of threes:', sorted(by_profile.items()))
    print('Remaining double-cover candidates:', n)
    print('Necessarily birational:', 10940-n, 'of 10940')


if __name__ == '__main__':
    main()
