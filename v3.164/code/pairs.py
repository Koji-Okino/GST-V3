"""Projective recognition under the promise that all directions are pairs."""

import limit
from collections import Counter
from itertools import combinations, permutations
from math import gcd, prod

names = ["".join(t) for t in combinations("12345", 2)]
edges = tuple(range(10))
V = [tuple(int(i in s) - int("5" in s) for i in "1234") for s in names]
group = [
    tuple(names.index("".join(sorted(p[int(i) - 1] for i in s))) for s in names)
    for p in permutations("12345")
]
assert len(set(group)) == 120


def normal(x):
    d = gcd(*x)
    assert d
    if next(z for z in x if z) < 0:
        d = -d
    return tuple(z // d for z in x)


def det(cols):
    if len(cols) == 1:
        return cols[0][0]
    return sum(
        (-1) ** i * z * det([c[:i] + c[i + 1 :] for c in cols[1:]])
        for i, z in enumerate(cols[0]) if z
    )


bases = {I for I in combinations(edges, 4) if det([V[i] for i in I])}
frames = [I for I in combinations(edges, 5)
          if all(J in bases for J in combinations(I, 4))]
assert len(frames) == 102
reps = set()
for I in frames:
    for F in permutations(I):
        reps.add(min(tuple(p[i] for i in F) for p in group))
assert len(reps) == 102


def normalize(F):
    A = [V[i] for i in F[:4]]

    def cramer(x):
        return [det(A[:i] + [x] + A[i + 1 :]) for i in range(4)]

    c = cramer(V[F[4]])
    assert all(c)
    u = [normal([z * (prod(c) // h) for z, h in zip(cramer(x), c)]) for x in V]
    assert len(set(u)) == 10 and u[F[4]] == (1, 1, 1, 1)
    return u


targets = [normalize(F) for F in sorted(reps)]
assert len(set(frozenset(t) for t in targets)) == 102
print("Pair frames: 102 unordered, 102 ordered orbits.")


def canonical(I):
    return min(tuple(sorted(p[i] for i in I)) for p in group)


def missing(I):
    return " ".join(names[i] for i in edges if i not in I)


def extend(I, kind):
    return any(len(set(names[i]) & set(names[j])) == kind
               for i, j in combinations(set(edges) - set(I), 2))


# Relation columns of the two six-point sets without a frame, in edge order.
relations = {
    "15 25 35 45": [(0, 1), (1, 0), (-1, -1), (-1, -1), (1, 0), (0, 1)],
    "15 23 24 34": [(1, 1), (-1, 0), (0, -1), (-1, -1), (1, 0), (0, 1)],
}
# Map each subset to its orbit representative under label permutations.
rep = {I: canonical(I) for n in (6, 7) for I in combinations(edges, n)}
mult = Counter(rep.values())
copy_counts = {}
print("Omissions | labelled sets, frames, copy counts (any, adjacent, disjoint)")
for I in sorted(mult, key=lambda I: -len(I)):
    M = missing(I)
    inside = [F for F in frames if set(F) <= set(I)]
    if inside:
        c = normalize(inside[0])
        hits = [tuple(sorted(t.index(c[i]) for i in I))
                for t in targets if all(c[i] in t for i in I)]
        assert {rep[J] for J in hits} == {I}
        values = [len(hits)] + [sum(extend(J, k) for J in hits) for k in (1, 0)]
    else:
        assert M in relations and any(B in bases for B in combinations(I, 4))
        R = relations[M]
        for row in range(4):
            for col in range(2):
                assert sum(V[i][row] * r[col] for i, r in zip(I, R)) == 0
        assert sorted(Counter(normal(r) for r in R).values()) == [2, 2, 2]
        # Three doubled Gale points give 3! 2^3 = 48 projectivities per target.
        hits = [J for J in rep if missing(rep[J]) in relations]
        assert len(hits) == 15
        totals = [len(hits)] + [sum(extend(J, k) for J in hits) for k in (1, 0)]
        assert totals == [15, 15, 10]
        values = [48 * t // 120 for t in totals]
        assert [120 * v for v in values] == [48 * t for t in totals]
    copy_counts[I] = values
    print(M, "|", mult[I], len(inside), *values)

assert all(copy_counts[rep[I]][0] == 1 for I in rep if len(I) == 7)
assert Counter(copy_counts[rep[I]][0] for I in rep if len(I) == 6) == {
    1: 15, 2: 60, 4: 60, 6: 15, 8: 60
}
assert {missing(I) for I in mult if len(I) == 6 and copy_counts[I][0] == 1} == {
    "24 25 34 35"
}
for E in combinations(edges, 8):
    kind = 1 if extend(E, 1) else 2
    for n in (6, 7):
        for promise in (0, kind):
            histogram = Counter(copy_counts[rep[I]][promise] for I in combinations(E, n))
            assert 0 not in histogram and histogram[1] == (2 if n == 6 else 8)
            if canonical(E) == E:
                print(missing(E), "kept", n, "promise", promise, sorted(histogram.items()))
print("Seven pairs always suffice. Two of 28 six-point remnants suffice in either case.")
