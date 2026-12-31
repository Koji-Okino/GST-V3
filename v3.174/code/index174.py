"""Index the low residual degrees and the choices with upper bound eight."""
import limit
from collections import Counter
from csv import DictReader
from functools import cache
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

LABELS = tuple("12345") + tuple(map("".join, combinations("12345", 2)))
# Indicators modulo constants, using differences with the fifth coordinate.
V = {s: tuple(int(i in s) - int("5" in s) for i in "1234") for s in LABELS}


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**k * x * det([r[:k] + r[k+1:] for r in rows[1:]])
               for k, x in enumerate(rows[0]) if x)


@cache
def independent(*names):
    return any(det([tuple(V[s][i] for i in cols) for s in names])
               for cols in combinations(range(4), len(names)))


def incidence(row):
    w = dict(zip(LABELS, map(int, row["profile"]), strict=True))
    O = set(row["observed"].split(","))
    heavy = {s for s in LABELS if w[s] >= 2}
    assert len(O) == 5 and O <= heavy and len(heavy) == 7
    a, b = sorted(heavy - O)
    L = {s for s in LABELS if not independent(a, b, s)}
    assert L.isdisjoint(O) and w[a] == w[b] == 2 and sum(w[s] for s in L) == 4
    off = set(LABELS) - L
    o = {s: sum(not independent(a, b, s, i) for i in O) for s in off}
    # The one-record test uses any x off L with j_x > 0, including x in O.
    one = sorted(x for x in off if o[x] == 1 and w[x] > 2 * int(x in O))
    assert any(independent(*four) for four in combinations(sorted(O), 4))
    assert any(sum(w[s] for s in off if not independent(a, b, s, k)) >= 4 for k in O)
    for x in one:
        k, = [i for i in O if not independent(a, b, x, i)]
        assert w[x] == 1 and independent(k, x, a) and independent(k, x, b)
    pairs = [(x, y) for x, y in combinations(one, 2) if not independent(a, b, x, y)]
    shared = [(x, y) for x, y in pairs if any(not independent(z, x, y) for z in (a, b))]
    kind = 'none' if not one else 'single' if not pairs else 'shared' if shared else 'distinct'
    def display(seq):
        return ','.join(seq) or '-'
    pair = (shared or pairs or [()])[0]
    # All three points are off L and eligible. They must lie in the same
    # plane through L, be collinear, and have finite nonzero height slope.
    eligible = sorted(s for s in off if w[s] == 1 and o[s] == 0)
    line = []
    for S in combinations(eligible, 3):
        if independent(*S) or any(independent(a, b, S[0], s) for s in S[1:]):
            continue
        assert all(independent(c, i, j) for c in (a, b) for i, j in combinations(S, 2))
        line = S
        break
    return kind, display(one), display(pair), display(line)


def check(name, lines):
    p = Path(__file__).resolve().parents[1] / "results" / name
    data = ("\n".join("\t".join(row) for row in lines)+"\n").encode("ascii")
    assert data == p.read_bytes(), name


def small_profiles():
    table = [["n", "A", "E", "profile", "residual_edges", "witness"]]
    counts = Counter()
    file = Path(__file__).resolve().parents[1] / "results" / "collisions174.tsv"
    with file.open(encoding="ascii", newline="") as f:
        rows = list(DictReader(f, delimiter="\t"))
    assert len(rows) == 615
    for row in rows:
        if row["status"] == "fail":
            continue
        n = int(row["n"])
        w = dict(zip(LABELS, map(int, row["profile"]), strict=True))
        A = sum(w[i] for i in LABELS[:5])
        E = 2*(n//3+4-A)
        if E not in (2, 4):
            continue
        assert row["status"] == "pass" and A >= 5
        residual = []
        for i, j in combinations("12345", 2):
            e = n - sum(w[s] for s in LABELS if (i in s) == (j in s))
            assert e >= 0
            residual.extend([i+j] * e)
        assert len(residual) == E
        counts[n, E] += 1
        table.append([str(n), str(A), str(E), row["profile"], ",".join(residual), row["witness"]])
    assert counts == {(12, 2): 1, (12, 4): 15, (15, 2): 3, (15, 4): 13}
    table[1:] = sorted(table[1:], key=lambda r: (r[0], r[2], r[3]))
    check('small174.tsv', table)
    print('Gap six, E=2 or 4, surviving profiles', *sorted(counts.items()))


def main():
    file = Path(__file__).resolve().parents[1] / "results" / "five174.tsv"
    with file.open(encoding="ascii", newline="") as f:
        rows = list(DictReader(f, delimiter="\t"))
    assert len(rows) == len({(r["profile"], r["observed"]) for r in rows}) == 5166
    table = [["profile", "observed", "bound173", "method", "plane_case", "one_record_splits",
              "example_pair", "eligible_triple"]]
    count, plane = Counter(), Counter()
    for row in rows:
        if int(row["bound174"]) != 8:
            continue
        old = int(row["bound173"])
        assert old in (8, 9) and (old == 8) == (row["method"] == "-")
        kind, one, pair, line = incidence(row)
        table.append([row["profile"], row["observed"], str(old), row["method"], kind, one, pair, line])
        plane[kind] += 1
        count[(old, row["method"], one != "-", line != "-")] += 1
    assert count == {(8, "-", True, False): 103, (8, "-", True, True): 3,
                     (9, "line", False, True): 2, (9, "direction", False, False): 2,
                     (9, "triple", False, False): 8, (9, "pair", False, False): 2}
    assert plane == {"single": 26, "shared": 49, "distinct": 31, "none": 14}
    check('eight174.tsv', table)
    print("bound173 method one_record_plane eligible_collinear_triple choices")
    for key, n in sorted(count.items()):
        print(*key, n)
    print("120 choices with bound eight, 106 with a one-record plane, 5 with a triple, 3 with both.")
    print("One-record plane cases", *sorted(plane.items()))
    small_profiles()


if __name__ == "__main__":
    main()
