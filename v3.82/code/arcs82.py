"""Finite sign and degree checks for GST v3.82.

U, S, M denote minority sizes 0, 1, 2. Ends are ordered along the circle.
The checks take the analytic zero counts and the per-quadratic residue
constraint from the proof as hypotheses. They count formal patterns only.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from rebuild import ROOT  # apply the common address-space limit

if not __debug__:
    raise RuntimeError("Run without -O")

I = tuple(range(5))
E = tuple(combinations(I, 2))
SIGNS = tuple(product((-1, 1), repeat=5))


def end(state):
    return "USM"[min(state.count(-1), state.count(1))]


def reverse(state, labels):
    return tuple(-s if i in labels else s for i, s in enumerate(state))


def poles():
    # Z is the total outside zero order at one pole. Z >= 2 already
    # makes Z + m > 1, where m counts M ends. For Z = 1 the zero
    # is simple, so exactly that outsider changes sign across the pole.
    allowed = set()
    for Z in (0, 1):
        trials = Counter()
        tight = Counter()
        for pair, left in product(E, SIGNS):
            if left[pair[0]] != left[pair[1]]:
                continue
            outside = [i for i in I if i not in pair]
            for zeros in combinations(outside, Z):
                right = reverse(left, pair + zeros)
                kinds = end(left) + end(right)
                trials[kinds] += 1
                charge = Z + kinds.count("M")
                assert charge >= 1
                if charge == 1:
                    tight[kinds] += 1
                    assert kinds.count("U") <= 1
        if Z == 0:
            assert trials == tight == {"UM": 20, "MU": 20, "MS": 60, "SM": 60}
        else:
            assert trials == {"UM": 60, "MU": 60, "MS": 60, "SM": 60,
                              "MM": 120, "SS": 120}
            assert tight == {"SS": 120}
        allowed.update(tight)
        print(f"Pole Z={Z}: {sum(trials.values())} trials, charge one: " +
              ", ".join(f"{p} {tight[p]}" for p in sorted(tight)) + ".")
    return allowed


def budget():
    # Z and m now sum the orders and the M ends over all R poles.
    # Each A zero with four or more vanishing K values (t such zeros)
    # covers at most two M ends. All other demands cost distinct zeros.
    # Feasibility implies 0 <= s <= 5, Z <= cap and 4*t <= cap.
    cases = set()
    for excess in range(6):
        cap = 10 - 2*excess
        for R in range(10, 61-excess):
            for Z in range(cap+1):
                for m in range(R-Z, 2*R+1):
                    for t in range(cap//4+1):
                        needed = Z + 4*t + max(m-2*t, 0)
                        assert needed >= Z + m + 2*t >= R + 2*t
                        if needed <= cap:
                            cases.add((excess, R, t, Z+m))
    assert cases == {(0, 10, 0, 10)}
    print("Only (s,R,t,total charge)=(0,10,0,10) survives. Each pole costs one.")


def arcs():
    # Equality leaves one simple flip for each M end, none for S or U.
    # All A zeros on the arc have the same sign word, with >=4 alike.
    def options(state):
        return [(i,) for i in I] if end(state) == "M" else [()]

    counts = Counter()
    trials = 0
    for left, right in product(SIGNS, repeat=2):
        for a, b in product(options(left), options(right)):
            trials += 1
            mid = reverse(left, a)
            if mid != reverse(right, b) or end(mid) == "M":
                continue
            kinds = end(left) + end(right)
            counts[kinds] += 1
            if end(mid) == "U":
                assert kinds == "UU" and left == mid == right
            else:
                assert "U" not in kinds and end(mid) == "S"
                singleton, = [h for h in I if mid.count(mid[h]) == 1]
                assert [h for h in I if len({mid[k] for k in I if k != h}) == 1] == [singleton]
                for state, changed in ((left, a), (right, b)):
                    if changed:
                        j, = changed
                        assert j != singleton and state[j] == state[singleton]
                        assert state.count(state[j]) == 2
    assert trials == 12544
    assert counts == {"UU": 2, "MM": 160, "MS": 40, "SM": 40, "SS": 10}
    assert [n for n in (1, 2) if n % 2 == 1] == [1]
    assert -4*2 > -36  # two singleton residues cannot share a quadratic
    print(f"{trials} end-and-flip trials: " +
          ", ".join(f"{p} {counts[p]}" for p in sorted(counts)) + ".")
    print("Every non-UU arc has a unique singleton in its middle sign word.")
    return set(counts)


def cycles(pole_types, arc_types):
    # First count binary words directly. One means a singleton middle.
    # The residue bound permits at most five such arcs. A pole cannot
    # have two U ends, so two adjacent UU arcs are impossible.
    words = [w for w in product((0, 1), repeat=10)
             if sum(w) <= 5 and all(w[k-1] or w[k] for k in range(10))]
    assert len(words) == 2 and all(sum(w) == 5 for w in words)
    assert all(w[k-1] != w[k] for w in words for k in range(10))
    print("1024 binary circular words: two alternating words survive.")

    # Independently compose named end types around ten indexed arcs.
    # Do not impose alternation or count sign assignments as extra words.
    # State = last end, number of singleton arcs, occurrence of any S.
    totals = Counter()
    for first in sorted(arc_types):
        states = Counter({(first[1], int(first != "UU"), "S" in first): 1})
        for _ in range(9):
            new = Counter()
            for (last, n, has_S), count in states.items():
                for arc in sorted(arc_types):
                    if last + arc[0] in pole_types:
                        new[arc[1], n + (arc != "UU"), has_S or "S" in arc] += count
            states = new
        for (last, n, has_S), count in states.items():
            if last + first[0] in pole_types:
                totals[n, has_S] += count
    by_n = {n: totals[n, False]+totals[n, True] for n in range(11) if
            totals[n, False]+totals[n, True]}
    assert by_n == {5: 2, 6: 225, 7: 4050, 8: 25515, 9: 65610, 10: 59049}
    assert {key: c for key, c in totals.items() if key[0] <= 5} == {(5, False): 2}
    assert {a for a in arc_types if "S" not in a} == {"UU", "MM"}
    assert {p for p in pole_types if "S" not in p} == {"UM", "MU"}
    print(f"{sum(totals.values())} locally compatible indexed type cycles: "
          "two with at most five singleton arcs, both alternating UU/MM.")


def degrees():
    # Recount the formal s=4 patterns in v3.81. An odd edge must be a side.
    pentagons = {frozenset(tuple(sorted((w[h-1], w[h]))) for h in I)
                 for tail in permutations(I[1:]) for w in [(0,) + tail]}
    assert len(pentagons) == 12
    by_doubles = Counter()
    for seq in combinations_with_replacement(E, 4):
        d = Counter(seq)
        if any(sum(v for e, v in d.items() if i in e) > 2 for i in I):
            continue
        odd = {e for e, v in d.items() if v % 2}
        if any(odd <= pentagon for pentagon in pentagons):
            by_doubles[sum(v == 2 for v in d.values())] += 1
    assert by_doubles == {0: 60, 1: 30, 2: 15}
    assert 10-2*4 == 2 < 10
    print("At 56 distinct roots: 60 + 30 + 15 formal profiles, all require R <= 2 and R >= 10.")

    for n, expected in [(30, (2, 2, 2, 2, 2)), (36, (2, 2, 2, 2, 4))]:
        m = n//3
        degrees = [a for a in combinations_with_replacement(range(2, m+1, 2), 5)
                   if sum(a) == m]
        assert degrees == [expected]
        edges = Counter(m-expected[i]-expected[j] for i, j in E)
        assert edges == ({6: 10} if n == 30 else {6: 4, 8: 6})
    print("Even singleton profiles at degrees 30 and 36 agree with the degree calculation.")


if __name__ == '__main__':
    pole_types = poles()
    budget()
    arc_types = arcs()
    cycles(pole_types, arc_types)
    degrees()
