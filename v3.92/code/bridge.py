"""Two reversed words of profile 110002122212122. Pure integer checks."""
from collections import Counter
from itertools import combinations, permutations, product

PROFILE = "110002122212122"
WORD = "AGkbiiMll"
REVERSE = "ALLmIIBKg"
EDGES = tuple(a+b for a, b in combinations("12345", 2))
SPLITS = tuple("12345") + EDGES
D = dict(zip(SPLITS, map(int, PROFILE)))
MARKS = tuple(SPLITS[ord(c.upper())-65] for c in WORD)


def visible(edge, split):
    return (edge[0] in split) != (edge[1] in split)


def residual(edge):
    return 9 - sum(D[s] for s in SPLITS if not visible(edge, s))


def windows(edge):
    """Count sign changes of R_edge on a half-turn, including the wrap."""
    n = len(WORD)
    samples = []
    # Every intervening invisible mark reverses the forced product.
    # In the next half-turn all original degree-nine signs are reversed.
    for k, c in enumerate(WORD + WORD.swapcase()):
        split = MARKS[k % n]
        if visible(edge, split):
            positive = c.isupper() == (edge[0] in split)
            samples.append((k, positive))
    result = []
    for (i, a), (j, b) in zip(samples, samples[1:]):
        if i >= n:
            break
        if (a != b) ^ bool((j-i-1) % 2):
            result.append(tuple(k % n for k in range(i, j)))
    assert len(result) == residual(edge)
    return tuple(result)


def count(seq):
    """Specialization of v3.91 (16)-(19) to the two quartets."""
    assert Counter(seq) == Counter("aabbQQTTT") and seq[0] in "ab"
    # P has no mark and can be chosen nonnegative. On each cut f_+
    # stays in the closed right half-plane, away from zero. Hence the
    # change in argument is the end angle minus the start angle.
    phase = 0                    # phase of SQ in units of pi/2
    delta = 0                    # total cut angle in units of pi/4
    assigned = [0, 0]
    changes = [0, 0]
    previous = [0, 0]

    def sample(signs):
        for i, s in enumerate(signs):
            if s:
                changes[i] += previous[i] == -s
                previous[i] = s

    def endpoint(c):
        assert phase in (0, 2)
        y = 1-phase
        sample((y, -y) if c == "a" else (1, 1))

    for c in seq:
        if c in "ab":
            step = 1 if c == "a" else -1
            if phase % 2 == 0:       # enter a cut
                endpoint(c)
                previous[:] = [0, 0]
                phase = (phase+step) % 4
                if c == "a":
                    delta -= 2*(2-phase)
            else:                    # leave a cut
                if c == "a":
                    delta += 2*(2-phase)
                phase = (phase+step) % 4
                endpoint(c)
        elif c == "Q":
            if phase % 2 == 0:
                sample((1, 1))
            phase = (phase+2) % 4
        else:
            assert c == "T" and phase % 2 == 0
            branch = 1 if phase == 0 else 0
            assigned[branch] += 1
            sample((1, 0) if branch == 1 else (0, 1))
    assert phase == 0                # m=4, no sign reversal on closing
    endpoint(seq[0])
    assert delta % 4 == 0
    capacity = (5+delta//4, 5-delta//4)    # m=4 and alpha=2
    room = tuple(k-2*n-c for k, n, c in zip(capacity, assigned, changes))
    assert sum(assigned) == 3        # h=3, no unmarked target degree
    return delta, capacity, tuple(assigned), tuple(changes), room


def lists_for(raw):
    """Try each colouring, rooted at the first entry into a cut."""
    ends = [i for i, c in enumerate(raw) if c in "ab"]
    assert len(ends) == 4
    for start in ends[:2]:
        seq = raw[start:] + raw[:start]
        cut = False
        for c in seq:
            if c in "ab":
                cut = not cut
            elif c == "T" and cut:
                break
        else:
            assert not cut
            yield seq


def test(quartet, P, Q, T, edge, expected_pairs, expected_lists):
    assert set(P+Q+T) == {i+j for i, j in combinations(quartet, 2)}
    assert all("".join(sorted(a+b)) == quartet for a, b in (P, Q, T))
    assert [D[a]+D[b] for a, b in (P, Q, T)] == [4, 4, 3]
    assert [residual(a)+residual(b) for a, b in (P, Q, T)] == [2, 2, 4]
    assert "12" in P and edge in Q
    marks = ["P" if e in P else "Q" if e in Q else "T" if e in T else ""
             for e in MARKS]
    assert Counter("".join(marks)) == Counter("QQTTT")
    seen, passing, placements = {}, set(), set()
    total = 0
    for x, y, r, s in product(*(windows("12") + windows(edge))):
        # x,y are the two R12 roots. r,s stand for r,s or u,z.
        gaps = [[] for _ in MARKS]
        for k, c in ((x, "a"), (y, "a"), (r, "b"), (s, "b")):
            gaps[k].append(c)
        for order in product(*(permutations(v) for v in gaps)):
            total += 1
            raw = "".join(c+"".join(v) for c, v in zip(marks, order))
            for seq in lists_for(raw):
                delta, K, n, changes, room = count(seq)
                assert (delta, K, n) == (-4, (4, 6), (0, 3))
                assert (changes, room) in (((0, 0), (4, 0)), ((0, 2), (4, -2)))
                seen[seq] = room
                if min(room) >= 0:
                    passing.add(seq)
                    assert x < r or (x == r and order[x] == ("a", "b"))
                    assert s < y or (s == y and order[y] == ("b", "a"))
                    placements.add((r, s))
    assert total == 14 and len(seen) == 8
    assert passing == expected_lists and placements == expected_pairs
    assert Counter(seen.values()) == {(4, 0): 3, (4, -2): 5}
    print(quartet, "14 placements, 8 lists, 3 pass:", *sorted(passing))
    print("  R"+edge, "gap pairs:", sorted(placements), "first root after x")


def check(words):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    assert words == {WORD, REVERSE}
    assert WORD[0]+WORD[:0:-1].swapcase() == REVERSE
    assert Counter(MARKS) == Counter({e: D[e] for e in SPLITS if e in MARKS})
    assert all((D[e]-MARKS.count(e)) % 2 == 0 for e in SPLITS)
    assert windows("12") == ((3,), (8,))
    assert windows("15") == ((1, 2, 3, 4, 5, 6), (8,))
    assert windows("25") == ((3,), (5, 6, 7, 8, 0, 1))
    test("1235", ("12", "35"), ("15", "23"), ("13", "25"), "15",
         {(i, 8) for i in (3, 4, 5, 6)},
         {"aQQbTTbaT", "aQbQTTbaT", "abQQTTbaT"})
    test("1245", ("12", "45"), ("14", "25"), ("15", "24"), "25",
         {(3, i) for i in (5, 6, 7, 8)},
         {"abTTQQbaT", "abTTQbQaT", "abTTbQQaT"})
    # x lies in gap 3. T15 starts positive at G and passes two
    # invisible marks. T25 starts negative at b. Neither residual
    # changes sign before x, since the forced orders are strict.
    assert WORD[1:4] == "Gkb" and MARKS[1:4] == ("13", "24", "2")
    for edge, start, required in (("15", 1, 1), ("25", 3, -1)):
        split = MARKS[start]
        initial = (1 if WORD[start].isupper() else -1) * (
            int(edge[0] in split) - int(edge[1] in split))
        crossed = MARKS[start+1:4]
        assert all(not visible(edge, e) for e in crossed)
        assert initial * (-1)**len(crossed) == required
    assert visible("12", MARKS[3]) and visible("12", MARKS[4])
    # At x, T12=0 and T15>=0>=T25 would force labels 1,2,5 to agree.
    possible = [e for e in SPLITS if D[e] and not set(e).intersection("125")]
    assert possible == ["34"] and D["34"] == 1 and MARKS.index("34") == 6
    print(PROFILE, "excluded by the common R12 root:", WORD, REVERSE)


if __name__ == "__main__":
    check({WORD, REVERSE})
