"""Exact graph and pair-selection checks for GST v3.77 (Python 3.10+, Linux/WSL).

The variables are (alpha_1, ..., alpha_5, h), all nonnegative. A seventh
coordinate z homogenizes the deficit-two check. We use
homogeneous inequalities throughout.  A vector of integer coefficients
represents a linear form.  No sampling or floating-point solver is needed.
The calculations concern degrees only, not the existence of binary forms.
"""
import resource
from itertools import combinations, combinations_with_replacement, permutations
from math import gcd

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(x for x in (soft, hard, 27_500_000_000) if x >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

I = tuple(range(5))
PAIRS = tuple(combinations(I, 2))
BASIS = tuple(tuple(int(i == j) for j in range(6)) for i in range(6))
ALPHA, H = BASIS[:5], BASIS[5]
A = (1, 1, 1, 1, 1, 0)
PATH = ((0, 1), (1, 2), (2, 3), (3, 4))


def add(*terms):
    return tuple(map(sum, zip(*terms))) if terms else (0,)*6


def neg(row):
    return tuple(-x for x in row)


def dot(row, ray):
    return sum(x*y for x, y in zip(row, ray))


D = {e: add(A, neg(ALPHA[e[0]]), neg(ALPHA[e[1]])) for e in PAIRS}


def cut(rays, row):
    """Generators after intersection with row >= 0.

    Keep all nonnegative generators. Pair every positive generator with
    every negative one at the combination that balances their row values.
    These suffice: in any feasible nonnegative linear combination, match
    each negative contribution against positive ones until it is absorbed.
    The unused contributions are nonnegative. All arithmetic is integral.
    """
    out, pos, negs = set(), [], []
    for v in rays:
        y = dot(row, v)
        if y >= 0:
            out.add(v)
        if y > 0:
            pos.append((y, v))
        elif y < 0:
            negs.append((-y, v))
    for a, v in pos:
        for b, w in negs:
            z = tuple(b*x+a*y for x, y in zip(v, w))
            g = gcd(*z)
            out.add(tuple(x//g for x in z))
    return out


def intersect(rays, rows):
    for row in rows:
        rays = cut(rays, row)
        if not rays:
            break
    return rays


def strict_possible(rays, rows):
    """All rows are already nonnegative. Their sum test uses all rays."""
    if not rays:
        return False
    witness = add(*rays)
    return all(dot(row, witness) > 0 for row in rows)


def relabel(edges, p):
    return tuple(sorted(tuple(sorted((p[i], p[j]))) for i, j in edges))


def graph_types():
    """Take the path first so its representative has the natural order."""
    todo = {edges for n in range(11) for edges in combinations(PAIRS, n)}
    count = 0
    while todo:
        graph = PATH if PATH in todo else min(todo)
        orbit = {relabel(graph, p) for p in permutations(I)}
        assert orbit <= todo
        todo -= orbit
        count += len(orbit)
        yield graph, len(orbit)
    assert count == 1024


def graph_check():
    types = labelled = feasible = labelled_feasible = 0
    for graph, size in graph_types():
        types += 1
        labelled += size
        balance = add(*(D[e] for e in graph), neg(A), neg(A))
        strict = [add(A, neg(H))] + [D[e] for e in graph]
        rows = [balance, neg(balance)] + strict
        for i in I:
            n = add(*(D[e] for e in graph if i in e))
            rows.extend((add(ALPHA[i], H, neg(n)), add(ALPHA[i], n, neg(H))))
        rays = intersect(BASIS, rows)
        assert all(dot(row, v) >= 0 for v in rays for row in rows)
        possible = strict_possible(rays, strict)
        assert possible == (graph == PATH)
        if not possible:
            continue
        feasible += 1
        labelled_feasible += size
        # The two limiting generators belong to the closed cone.
        # Positive degree on each omitted edge and h<A require a>0.
        assert {(0, 0, 1, 0, 0, 1), (0, 2, 1, 2, 0, 3)} <= rays
        for v in rays:
            _, a, b, _, _, h = v
            assert v == (0, a, b, a, 0, a+b)
            assert 0 <= a <= 2*b
            assert [dot(D[e], v) for e in PATH] == [h, a, a, h]
            for i, residual in enumerate((0, 0, 2*b-a, 0, 0)):
                n = sum(dot(D[e], v) for e in PATH if i in e)
                assert v[i]+h-n == residual
                assert v[i]+n-h == (0, 2*a, a, 2*a, 0)[i]
        assert all(dot(r, (0, 1, 1, 1, 0, 2)) > 0 for r in strict)
    assert (types, labelled, feasible, labelled_feasible) == (34, 1024, 1, 60)
    print(f"Graph types: {types}, labelled graphs: {labelled}.")
    print(f"Feasible: {feasible} type (P5), {labelled_feasible} labelled paths.")
    print("Path weights (0,a,b,a,0), h=a+b, 0<a<=2b. Both residual degree lists checked.")


def deficit_two_check():
    """A positive value of z allows rescaling to z=1.

    The homogenized starting cone has alpha_i >= 2z, h >= 0, z >= 0.
    Its generators are the six coordinate vectors at z=0 together with
    (2,2,2,2,2,0,1).  All remaining rows are exact weak inequalities.
    Thus feasibility is equivalent to a final generator having z>0.
    """
    start = [v+(0,) for v in BASIS] + [(2, 2, 2, 2, 2, 0, 1)]
    initial = [a+(-2,) for a in ALPHA] + [H+(0,), (0, 0, 0, 0, 0, 0, 1)]
    types = labelled = 0
    for graph, size in graph_types():
        types += 1
        labelled += size
        balance = add(*(D[e] for e in graph), neg(A), neg(A)) + (-2,)
        rows = [balance, neg(balance),               # sum of d_e = 2A+2z
                add(A, neg(H)) + (-2,),             # h <= A-2z
                (-3, -3, -3, -3, -3, 5, 0)]        # 5h >= 3A
        for i in I:
            n = add(*(D[e] for e in graph if i in e))
            # h-alpha_i <= n_i <= h+alpha_i+2z
            rows.extend((add(ALPHA[i], n, neg(H)) + (0,),
                         add(ALPHA[i], H, neg(n)) + (2,)))
        rays = start
        for k, row in enumerate(rows, 1):
            rays = cut(rays, row)
            # Remove generators whose positive constraint set strictly
            # contains another's. Subtract a maximal multiple of that
            # other generator until one more constraint vanishes. The
            # remainder is in the cone and uses only generators with
            # smaller positive sets. Induction justifies all deletions.
            tests = initial + rows[:k]
            supports = {v: {j for j, t in enumerate(tests) if dot(t, v) > 0}
                        for v in rays}
            rays = [v for v, s in supports.items()
                    if not any(t < s for t in supports.values())]
        for v in rays:
            assert all(dot(row, v) >= 0 for row in rows)
            assert 0 <= v[6] and all(v[i] >= 2*v[6] for i in I)
            assert v[6] == 0, (graph, v)
    assert (types, labelled) == (34, 1024)
    print(f"Deficit two with alpha_i>=2: no feasible graph in {types} types "
          f"({labelled} labelled graphs).")


# With x1>=...>=x5>=0, the prefix indicators generate the sorted cone.
# h is unused here. Each entry below is an OR of inequalities row>=0
# for the sum of the k largest degrees to reach 4A.
SORTED = tuple(add(*ALPHA[:n]) for n in range(1, 6))
CRITERIA = {
    3: (neg(A),),                                  # impossible for A>0
    4: (add(ALPHA[0], neg(A)),),                   # x1=A
    5: ((1, -1, -1, -2, -2, 0),),
    6: ((2, -1, -1, -1, -1, 0), (1, 0, 0, -1, -2, 0)),
    7: (A,),                                       # always
}


def selection_check():
    count = 0
    for k, criteria in CRITERIA.items():
        # Brute-force all size-k subsets, with exact linear forms.
        scores = [add(*(D[e] for e in subset), *([neg(A)]*4))
                  for subset in combinations(PAIRS, k)]
        count += len(scores)
        # No successful subset can have all criteria strictly negative.
        opposite = [neg(c) for c in criteria]
        fail = intersect(SORTED, opposite)
        for score in scores:
            assert not strict_possible(cut(fail, score), opposite)
        # Each sufficient alternative has a fixed subset which works
        # on its whole cone. For k=7 also check strictness away from 0.
        for c in criteria:
            rays = cut(SORTED, c)
            assert any(all(dot(score, v) >= 0 for v in rays) for score in scores)
            if k == 7:
                assert any(all(dot(score, v) > 0 for v in rays) for score in scores)
    assert count == 912
    print(f"Sorted-weight criteria: 3 through 7 pairs, {count} subsets, both implications.")

    # Additional finite comparison by direct sums, independent of cone cuts.
    examples = 0
    for increasing in combinations_with_replacement(range(21), 5):
        total = sum(increasing)
        if not 1 <= total <= 20:
            continue
        x = increasing[::-1]
        degrees = [total-x[i]-x[j] for i, j in PAIRS]
        for k, criteria in CRITERIA.items():
            best = max(map(sum, combinations(degrees, k)))
            assert (best >= 4*total) == any(dot(c, x+(0,)) >= 0 for c in criteria)
        examples += 1
    print(f"Finite cross-check: {examples} sorted integer patterns with 1<=A<=20.")


if __name__ == "__main__":
    graph_check()
    deficit_two_check()
    selection_check()
