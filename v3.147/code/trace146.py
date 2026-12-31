"""Trace test for the 623 open projections in v3.145, Theorem 3."""
import limit
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from flint import fmpz_mat
from fixed145 import test, profiles, blocks, project, line, assignments

STAGES = ('free', 'linear', 'plane', 'unequal', 'inconsistent')

if not __debug__:
    raise RuntimeError('Enable assertions.')


def lifts(w, center):
    # The fourth coordinate is z_i-z_b, i the first center index,
    # b the last index in its complement. Use the same sign as project().
    left = sorted(set(range(5)) - set(center))
    height = defaultdict(dict)
    for B, weight in zip(blocks, w, strict=True):
        if B == center:
            continue
        z = [int(i in B) for i in range(5)]
        v = [z[i] - z[left[-1]] for i in left[:-1]]
        if len(center) == 2:
            v.append(z[center[0]] - z[center[1]])
        sign = next(i for i in v if i)
        q = tuple(sign*i for i in v)
        h = sign*(z[center[0]] - z[left[-1]])
        assert h in (0, 1) and h not in height[q]
        height[q][h] = int(weight)
    return height


@lru_cache(None)
def sums(m, values):
    # Retain just max(0,b-m) disjoint pairs of the b labels.
    if len(values) <= m:
        return ((),)
    if len(values) == m+1:
        return tuple((s,) for s in sorted(set(map(sum, combinations(values, 2)))))
    assert m == 2 and len(values) == 4
    return tuple(sorted({tuple(sorted((values[0]+v, sum(values)-values[0]-v)))
                         for v in values[1:]}))


@lru_cache(None)
def trace(rows):
    assert len(rows) in (7, 8)
    A = fmpz_mat(list(rows))
    if A.rank() == 4:
        if any(fmpz_mat(list(S)).rank() < 4 for S in combinations(rows, 6)):
            return 'inconsistent', ()
        return 'free', ()
    K, dim = A.nullspace()
    assert dim == 1 and K[3, 0]
    return 'linear', tuple(int(K[i, 0]) for i in range(4))


@lru_cache(None)
def plane_test(entries, K):
    # Lifts on the original nonic and their images under the reflection.
    # Multiply all four coordinates by K[3] to avoid denominators.
    center = (0, 0, 0, K[3])
    weights = {center: 1}
    for q, h, w in entries:
        v = tuple(x*K[3] for x in q)
        reflected = -sum(q[i]*K[i] for i in range(3))-h*K[3]
        for z in (h*K[3], reflected):
            P = v+(z,)
            weights[P] = max(w, weights.get(P, 0))
    assert fmpz_mat(list(weights)).rank() == 4
    for triple in combinations(weights, 3):
        A = fmpz_mat(list(triple))
        if A.rank() < 3:
            continue
        N, dim = A.nullspace()
        assert dim == 1
        u = tuple(int(N[i, 0]) for i in range(4))
        weight = sum(w for P, w in weights.items()
                     if sum(x*y for x, y in zip(P, u, strict=True)) == 0)
        if weight > 9:
            return False
    return True


def classify(height, m):
    records = []
    for q, order in m.items():
        values = tuple(h for h, w in sorted(height[q].items()) for _ in range(w))
        records.append(sums(order, values))
    status = set()
    for pairing in product(*records):
        rows = tuple(sorted(q+(v,) for q, H in zip(m, pairing, strict=True) for v in H))
        if sum(r[3] != 1 for r in rows) > 4:
            continue
        state, K = trace(rows)
        if state == 'linear':
            # Check the exchange of the two split lifts over each direction.
            for q, weights in height.items():
                if len(weights) == 2 and weights[0] != weights[1]:
                    if sum(x*y for x, y in zip(q+(1,), K, strict=True)) == 0:
                        state = 'unequal'
                        break
        if state == 'linear':
            entries = tuple((q, h, w) for q, weights in height.items()
                            for h, w in weights.items() if w)
            if not plane_test(entries, K):
                state = 'plane'
        status.add(state)
    assert status
    return min(status, key=STAGES.index)


def main():
    trials = Counter()
    centers = Counter()
    distribution = Counter()
    by_profile = Counter()
    for w in profiles:
        remaining = 0
        for c, weight in zip(blocks, w, strict=True):
            if weight != '1':
                continue
            b = project(c, w)
            if line(b) > 4:
                continue
            height = lifts(w, c)
            assert {q: sum(W.values()) for q, W in height.items() if sum(W.values())} == b
            states = []
            for m in assignments(b):
                if sum(max(0, max(height[q].values())-m[q]) for q in m) > 4:
                    continue
                if (test(tuple(sorted(m.items()))) or 0) <= 0:
                    continue
                state = classify(height, m)
                trials[len(c), state] += 1
                states.append(state)
            if states:
                state = min(states, key=STAGES.index)
                centers[len(c), state] += 1
                remaining += int(state in STAGES[:2])
        distribution[remaining] += 1
        by_profile[remaining, w.count('3')] += 1
    assert sum(trials.values()) == 771 and sum(centers.values()) == 623
    assert [[trials[i, s] for s in STAGES] for i in (1, 2)] == [
        [598, 0, 0, 0, 45], [63, 7, 5, 4, 49]]
    assert [[centers[i, s] for s in STAGES] for i in (1, 2)] == [
        [479, 0, 0, 0, 24], [60, 7, 5, 4, 44]]
    assert distribution == {0: 588, 1: 248, 2: 90, 3: 34, 4: 4}
    assert [[by_profile[i, j] for j in range(4)] for i in range(5)] == [
        [146, 282, 131, 29], [73, 115, 43, 17], [44, 28, 17, 1],
        [8, 26, 0, 0], [3, 1, 0, 0]]
    assert sum(by_profile.values()) == 964
    for label, counts in (('Assignments', trials), ('Centers', centers)):
        print(label, *STAGES)
        for i in (1, 2):
            print(i, *(counts[i, s] for s in STAGES))
    print('Profiles by open centers:', sorted(distribution.items()))
    print('Profiles by open centers and number of threes:', sorted(by_profile.items()))
    n = sum(k*v for k, v in distribution.items())
    assert n == 546 and 10940-n == 10394
    print('Remaining double-cover candidates:', n)
    print('Necessarily birational:', 10940-n, 'of 10940')


if __name__ == '__main__':
    main()
