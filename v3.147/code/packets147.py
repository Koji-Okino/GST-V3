"""Second projection count using matchings of individually labelled copies."""
import limit
from collections import Counter
from functools import lru_cache
from itertools import product

from fixed145 import assignments, blocks, line, profiles, project, test
from trace146 import lifts, plane_test, trace


@lru_cache(None)
def matchings(order, zeros, ones):
    # Each copy has its own index. Partition the copies into at most
    # 'order' blocks of size one or two, retaining the sums for pairs.
    height = (0,) * zeros + (1,) * ones
    signatures = set()

    def visit(indices, slots, pairs):
        if not indices:
            signatures.add(tuple(sorted(pairs)))
            return
        if len(indices) > 2 * slots:
            return
        first, rest = indices[0], indices[1:]
        visit(rest, slots - 1, pairs)
        for j, other in enumerate(rest):
            visit(rest[:j] + rest[j+1:], slots - 1,
                  pairs + (height[first] + height[other],))

    visit(tuple(range(len(height))), order, ())
    assert signatures
    return tuple(sorted(signatures))


def projection_trials():
    for word in profiles:
        for center, digit in zip(blocks, word, strict=True):
            if digit != '1':
                continue
            weights = project(center, word)
            if line(weights) > 4:
                continue
            height = lifts(word, center)
            assert weights == {q: sum(h.values()) for q, h in height.items()
                               if any(h.values())}
            for m in assignments(weights):
                if sum(max(0, max(height[q].values()) - m[q]) for q in m) > 4:
                    continue
                if (test(tuple(sorted(m.items()))) or 0) > 0:
                    yield word, tuple(i+1 for i in center), m, height


def trace_status(rows, height):
    state, kernel = trace(rows)
    if state == 'free':
        return 'A', ()
    if state != 'linear':
        return None, ()
    # For a reflection the new height is -q.K[:3]/K[3] - h.
    for q, weights in height.items():
        dot = sum(a*b for a, b in zip(q, kernel[:3], strict=True))
        if dot == -kernel[3] and len(weights) == 2 and weights[0] != weights[1]:
            return None, ()
    entries = tuple((q, z, n) for q, weights in height.items()
                    for z, n in weights.items() if n)
    return ('B', kernel) if plane_test(entries, kernel) else (None, ())


def conic_obstruction(size, m, height, packet):
    if size != 1 or len(m) != 7 or sum(m.values()) != 10:
        return False
    assert all(m[q] == 1 + (sum(q) == 2) for q in m)
    for q, pairs in packet.items():
        if m[q] == 2:
            multiplicities = list(height[q].values()) + list(Counter(pairs).values())
            if not any(x & 1 for x in multiplicities):
                return False
    return True


def reflection_obstruction(m, height, kernel):
    # Recognize the geometric configuration from the data, before
    # inspecting the profile or the name of the center.
    if not kernel or kernel[:3] != (-kernel[3],) * 3:
        return False
    data = {q: (m[q], height[q].get(0, 0), height[q].get(1, 0)) for q in m}
    return data == {
        (1, 0, 0): (2, 2, 2), (0, 1, 0): (2, 2, 2), (1, 1, 1): (1, 0, 1),
        (0, 1, 1): (1, 0, 2), (1, 0, 1): (1, 0, 2),
        (0, 1, -1): (1, 2, 0), (1, 0, -1): (1, 2, 0)}


def main():
    trials = 0
    checked = Counter()
    before, after = {}, {}
    old, new = Counter(), Counter()
    removed = set()
    for word, c, m, height in projection_trials():
        trials += 1
        key = word, c
        options = [matchings(m[q], height[q].get(0, 0), height[q].get(1, 0))
                   for q in m]
        for values in product(*options):
            packet = dict(zip(m, values, strict=True))
            rows = tuple(sorted(q + (s,) for q in m for s in packet[q]))
            if sum(s != 1 for *_, s in rows) > 4:
                continue
            checked[len(rows)] += 1
            state, kernel = trace_status(rows, height)
            if not state:
                continue
            before[key] = min(state, before.get(key, state))
            old[len(c)] += 1
            if conic_obstruction(len(c), m, height, packet):
                continue
            if reflection_obstruction(m, height, kernel):
                removed.add(key)
                continue
            after[key] = min(state, after.get(key, state))
            new[len(c)] += 1
    assert trials == 771 and checked == {7: 1304, 8: 637}
    assert old == {1: 1550, 2: 72} and new == {1: 1021, 2: 70}
    assert sum(old.values()) == 1622 and sum(new.values()) == 1091
    assert removed == {('220000222222011', (3, 5)), ('220000222222011', (4, 5))}
    expected_B = {('111101221221111', (1, 2)), ('111101221221111', (3, 4)),
                  ('111110122111221', (1, 3)), ('210001122232101', (4, 5)),
                  ('210001221222111', (3, 4))}
    assert {key for key in before if before[key] == 'B'} == expected_B | removed
    assert {key for key in after if after[key] == 'B'} == expected_B
    assert len(before) == 546 and len(after) == 434
    assert Counter(len(c) for w, c in before) == {1: 479, 2: 67}
    assert Counter(len(c) for w, c in after) == {1: 369, 2: 65}

    def distribution(cases):
        counts = Counter(w for w, c in cases)
        return [sum(counts[w] == j for w in profiles) for j in range(5)]

    assert distribution(before) == [588, 248, 90, 34, 4]
    assert distribution(after) == [653, 213, 74, 23, 1]
    print('Multiplicity assignments:', trials)
    print('Matchings by row count after equal-height limit:', sorted(checked.items()))
    print('Choices before and after real tests:', sum(old.values()), sum(new.values()))
    print('Open centers before and after real tests:', len(before), len(after))
    print('Remaining B centers:', sorted(expected_B))
    print('Profiles by open centers:', distribution(after))
    print('Necessarily birational:', 10940-len(after), 'of 10940')


if __name__ == '__main__':
    main()
