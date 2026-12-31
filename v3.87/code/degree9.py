"""GST v3.87, Sections 9–10. Check the exclusions for d = 6 and 7.

The labels are fixed. The enumeration uses only integer arithmetic and
reads no profiles or other stored results.
"""

from itertools import combinations, combinations_with_replacement
import resource

if not __debug__:
    raise RuntimeError("Enable assertions to run this check.")

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
ceiling = min(n for n in (soft, hard, 27_500_000_000) if n >= 0)
resource.setrlimit(resource.RLIMIT_AS, (ceiling, hard))

LABELS = (1, 2, 3, 4, 5)
EDGES = tuple(combinations(LABELS, 2))
DISJOINT = {e: tuple(f for f in EDGES if set(e).isdisjoint(f)) for e in EDGES}


def weights(indices, total):
    """Each weak composition corresponds to one multiset of unit positions."""
    for units in combinations_with_replacement(indices, total):
        yield {index: units.count(index) for index in indices}


def quartets():
    for x in LABELS:
        a, b, c, d = (i for i in LABELS if i != x)
        matchings = (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c)))
        edges = tuple(e for e in EDGES if x not in e)
        yield x, edges, matchings


QUARTETS = tuple(quartets())


def plane_bounds(s, m):
    """For each matching, the other four edges cross the partition in (38)."""
    return all(s[x] + sum(m[e] for e in edges if e not in matching) <= 9
               for x, edges, matchings in QUARTETS for matching in matchings)


def obstruction(m, q):
    """A quartet violating the even-degree requirement following (37)."""
    for _, edges, matchings in QUARTETS:
        if all(q[e] == 0 for e in edges):
            if all(any(m[e] % 2 for e in matching) for matching in matchings):
                return True
    return False


def check(d):
    vectors = candidates = excluded = 0
    for q in weights(EDGES, 14 - 2*d):  # (35)
        vectors += 1
        sums = {e: sum(q[f] for f in DISJOINT[e]) for e in EDGES}
        if any(value % 2 for value in sums.values()):
            continue  # (36) would give a nonintegral pair degree.
        for s in weights(LABELS, d):
            m = {(i, j): 4 - s[i] - s[j] - sums[i, j] // 2 for i, j in EDGES}
            if min(m.values()) < 0:
                continue
            assert sum(s.values()) == d and sum(m.values()) == 19 - d
            # Recompute (5) directly from membership in each split.
            for i, j in EDGES:
                forced = sum(s[k] for k in LABELS if k != i and k != j)
                forced += sum(m[e] for e in EDGES if (i in e) == (j in e))
                assert 9 - forced == q[i, j]
            if not plane_bounds(s, m):
                continue
            candidates += 1
            assert obstruction(m, q), (s, m, q)
            excluded += 1
    assert (vectors, candidates, excluded) == {6: (55, 50, 50), 7: (1, 30, 30)}[d]
    print(f"d = {d} | residual vectors {vectors} | labelled candidates {candidates}"
          f" | excluded by quartet parity {excluded} | remaining {candidates - excluded}")


if __name__ == "__main__":
    for degree in (6, 7):
        check(degree)
