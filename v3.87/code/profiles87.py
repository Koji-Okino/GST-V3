"""GST v3.87. Verify the six profiles by split incidence and arc parity."""
from collections import Counter
from itertools import combinations, product
import resource

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
limit = min(x for x in (soft, hard, 27_500_000_000) if x >= 0)
resource.setrlimit(resource.RLIMIT_AS, (limit, hard))

PROFILES = (
    "100002222011222", "100002222012122", "100002222111122",
    "111000112112222", "111001111112222", "111001112112122",
)
LABELS = "12345"
PAIRS = tuple(map("".join, combinations(LABELS, 2)))
SPLITS = tuple(LABELS) + PAIRS
MATCHINGS = (("23", "45"), ("24", "35"), ("25", "34"))


def edge(i, j):
    return "".join(sorted(i + j))


def residual(i, j):
    return "R" + edge(i, j)


def forced(plus, minus):
    """A split forces a zero iff its indicator gives a zero signed sum."""
    return [p for p in SPLITS if sum(i in plus for i in p) == sum(i in minus for i in p)]


def check(row, profile):
    # Single digits denote D_i, pairs denote b_ij, and Rij denotes R_ij.
    deg = dict(zip(SPLITS, map(int, profile), strict=True))
    if row == 3:
        swap = str.maketrans("35", "53")
        deg = {"".join(sorted(k.translate(swap))): v for k, v in deg.items()}

    def degree(factors):
        return sum(deg[f] for f in factors)

    def same(left, right):
        # Only the empty singleton factors are suppressed in (11) and (15).
        def bag(fs):
            return Counter(f for f in fs if len(f) > 1 or deg[f])
        assert bag(left) == bag(right), (row, left, right)

    def T(i, j):
        return forced(i, j) + [residual(i, j)]

    d, e = degree(LABELS), degree(PAIRS)
    assert (d, e, 16 - e) == ((1, 16, 0) if row <= 3 else (3, 14, 2))
    for i, j in PAIRS:
        complement = [a for a in LABELS if a not in (i, j)]
        expected = complement + [edge(i, j)] + [edge(*p) for p in combinations(complement, 2)]
        assert Counter(forced(i, j)) == Counter(expected)  # (5)
        deg[residual(i, j)] = 8 - degree(expected)
        assert deg[residual(i, j)] >= 0 and degree(T(i, j)) == 8
    assert sum(deg["R" + p] for p in PAIRS) == 80 - 6*d - 4*e

    if row <= 3:
        assert degree("1") == 1 and all(deg["1"+i] == 2 for i in "2345")
        assert tuple(map(degree, MATCHINGS)) == (2, 3, 3)
        for pair, opposite in MATCHINGS:
            others = [f for match in MATCHINGS if match != (pair, opposite) for f in match]
            balanced = forced(pair, opposite)
            same(balanced, ["1"] + others)
            M = degree([pair, opposite])
            assert 8 - degree(balanced) == M - 1  # (11)
            for (i, j), (h, l) in ((pair, opposite), (opposite, pair)):
                same(forced(i, j), ["1", "1"+h, "1"+l, pair, opposite])
                # Common factor upon subtracting the two expressions in (10).
                same(forced(i, j) + balanced,
                     ["1", "1"] + [p for p in PAIRS if p not in ("1"+i, "1"+j)])
                assert deg[residual(i, j)] == 3 - M  # (12)
        print(f"Row {row} | matching degrees 2 3 3 | balanced residuals 1 2 2")
        return

    assert [deg[a] for a in LABELS] == [1, 1, 1, 0, 0] and deg["45"] == 2
    R = {a: [residual(a, "4"), residual(a, "5")] for a in "123"}
    q = tuple((deg[x], deg[y]) for x, y in R.values())
    assert q == {4: ((0, 0), (0, 0), (0, 2)), 5: ((0, 1), (1, 0), (0, 1)),
                 6: ((0, 1), (0, 1), (0, 1))}[row]
    P = {}
    for c in ("3" if row == 4 else "123"):
        i, j = "123".replace(c, "")
        ij = edge(i, j)
        assert deg[ij] == int(row > 4)
        H = [i, j] + [edge(u, v) for u in (i, j) for v in (c, "4", "5")]
        div = [c+"4", c+"5"]
        denominator = [i, j] + [p for p in PAIRS if p != ij]
        same(denominator, H + div + ["45"])
        Qdeg = 32 - 2*degree(denominator)
        assert Qdeg == 2*deg[ij]  # (14)
        ell = {c: ["45"]*2, "4": [c, c+"5"]*2, "5": [c, c+"4"]*2}
        for a, factors in ell.items():
            factors.extend([residual(i, a), residual(j, a)])
            same(T(i, a) + T(j, a), H + factors)  # (15)
            assert degree(factors) == 16 - degree(H)
        assert 2*degree(ell[c]) == 2*degree(div + ["45"]) + Qdeg  # (16)
        same(ell["4"] + ell["5"], div*2 + [c]*4 + R[i] + R[j])
        Ndeg = degree(ell[c]) - degree(div)
        assert Ndeg == 2 + deg[ij]
        assert 2*Ndeg == 4 + Qdeg == degree([c]*4 + R[i] + R[j])  # (17)
        P[c] = div + [residual(i, "4"), residual(j, "4")]
    print(f"Row {row} | (q_a4,q_a5) {q} | quartic reductions {len(P)}")
    if row == 4:
        return

    common = [c+b for c in "123" for b in "45"]
    assert tuple(map(degree, P.values())) == ((3, 3, 5) if row == 5 else (3, 3, 3))
    for a in "123":
        h, l = "123".replace(a, "")
        assert degree(R[a]) == 1
        same(T(a, "4") + T(a, "5"), [h, l, edge(h, l)]*2 + common + R[a])  # (30)
    same(sum(P.values(), []), common + [residual(a, "4") for a in "123"]*2)  # (31)
    parity(row, deg, R, P)


def parity(row, deg, R, P):
    """Six bits record the three pair products and the three linear R_a."""
    count30 = count_both = omit_c3 = 0
    for bits in product((0, 1), repeat=6):
        a, t = dict(zip("123", bits[:3])), dict(zip("123", bits[3:]))
        total = sum(a.values()) % 2
        s = {}
        for c in "123":
            i, j = "123".replace(c, "")
            # R_h4 is constant or the only linear factor of R_h.
            s[c] = (a[c] + sum(t[h]*deg[R[h][0]] for h in (i, j))) % 2
            assert sum(deg[f] for f in P[c]) % 2 == 1  # (28)
        assert sum(s.values()) % 2 == total  # (31)
        if all(t[h] == total for h in "123"):  # (30)
            count30 += 1
            if all((t[h] + s[c]) % 2 == 1 for c in "12" for h in "123" if h != c):
                omit_c3 += 1
            if all((t[h] + s[c]) % 2 == 1 for c in "123" for h in "123" if h != c):
                count_both += 1  # (27)
    assert (count30, count_both, omit_c3) == (8, 0, 2)
    print(f"Row {row} | 64 assignments | (30) {count30} | (30) and (27) {count_both} | omitting c=3 in (27) {omit_c3}")


if __name__ == "__main__":
    for number, text in enumerate(PROFILES, 1):
        check(number, text)
    print("All 60 difference factorizations and all seven quartic reductions verified.")
