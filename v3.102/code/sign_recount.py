"""Recount the sign patterns in (23)-(31) using ordered samples.

This stand-alone check uses only the standard library. Supply a path to
data/survivors.txt, or run from the distributed code directory without
arguments. No signs or chart table are imported from another program.
"""
import limit
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from sys import argv


def sign(x):
    return (x > 0) - (x < 0)


def observations(path):
    # Traverse after M in the direction G -> K. Count quadratic crossings
    # from the left. Every monic quadratic is positive at minus infinity.
    charts = {}
    rows = path.read_text(encoding="ascii").splitlines()
    assert len(rows) == 76
    for line in rows:
        _, word = line.upper().split()
        head, tail = word.split("M")
        walk = tail + head
        if walk.index("G") > walk.index("K"):
            walk = walk[::-1]
        current = dict.fromkeys("FHIJLNO", 1)
        marks = {}
        for x in walk:
            if x in current:
                current[x] *= -1
            else:
                assert x in "AGKB" and x not in marks
                assert all(current[y] == 1 for y in "FHJNO")
                marks[x] = (current["I"], current["L"])
        assert all(v == 1 for v in current.values())
        order = "".join(marks)
        assert len(order) == 4
        assert charts.setdefault(order, marks) == marks
    assert len(charts) == 6
    return charts


def patterns(n):
    """Sample n ordered marks at 2,4,...,2n and a zero at 1,...,2n+1.

    A positive slope gives all these signatures. A negative slope
    reverses all signs. The two constant signs already occur.
    """
    positive = {}
    arbitrary = set()
    for zero in range(1, 2*n + 2):
        row = tuple(sign(2*i-zero) for i in range(1, n+1))
        positive[row] = zero
        arbitrary.add(row)
        arbitrary.add(tuple(-v for v in row))
    return positive, arbitrary


def recount(order, marks):
    pos = {x: order.index(x) for x in order}
    a, g, k, b = (pos[x] for x in "AGKB")
    I, L = zip(*marks.values())
    assert -I[g]*L[g] == sign((g-a)*(g-b)) == sign((k-a)*(k-b))
    monic, affine = patterns(4)
    larger_monic, larger_affine = patterns(5)
    assert len(monic) == 9 and len(affine) == 16
    counts = Counter()
    for u, v, r, s in product(monic, repeat=4):
        counts["all"] += 1
        # (23) at G, K. The two endpoint beta values cannot vanish.
        if not r[g] or not s[k] or r[g]*L[g] != v[g] or s[k]*I[k] != u[k]:
            continue
        c, d = [None]*4, [None]*4
        c[g], c[k] = -v[g], -s[k]*L[k]
        d[g], d[k] = r[g]*I[g], u[k]
        # (26) and the last identity of (23) at A, B.
        for j in (a, b):
            c[j] = -sign(j-g)*L[j]*I[j]*u[j]
            d[j] = -sign(j-k)*I[j]*L[j]*v[j]
        if any(r[j]*sign(j-k) != s[j]*sign(j-g) for j in (a, b)):
            continue
        c, d = tuple(c), tuple(d)
        if c not in affine or d not in affine:
            continue
        counts["pass"] += 1
        # Both signs of an affine form at an extra point are tested by
        # resampling five ordered marks. A candidate square must have
        # positive signs throughout and cannot have its zero on a mark.
        for name, square, root, tied, slope, left, right, need in (
                ("I", I, u, d, 1, c, v, -1),
                ("L", L, v, c, -1, d, u, 1)):
            if min(square) < 0 or 0 in root or any(y != slope*x for x, y in zip(root, tied)):
                continue
            counts[name] += 1
            gap = monic[root] // 2
            for x in (-1, 1):
                test_left = left[:gap] + (x,) + left[gap:]
                test_right = right[:gap] + (need*x,) + right[gap:]
                if test_left in larger_affine and test_right in larger_monic:
                    counts[name + "_after"] += 1
                    break
        # A pair with a shared nonzero affine cofactor is impossible.
        # The four remaining pair tests use (23) and beta/Gamma.
        tied = {}
        if v == s and 0 not in v:
            tied["H"] = v
        if u == r and 0 not in u:
            tied["J"] = u
        if 0 not in r and len({x*y for x, y in zip(r, d)}) == 1:
            tied["N"] = r
        if 0 not in s and len({x*y for x, y in zip(s, c)}) == 1:
            tied["O"] = s
        for first, second in combinations(tied, 2):
            pair = first + second
            if pair in ("HO", "JN"):  # same cofactor
                continue
            if pair == "NO":  # r-s = 4(r-s) while the roots differ
                continue
            if pair == "HJ" and b > a:  # b-a = -2
                continue
            x, y = tied[first], tied[second]
            # A monic linear form must not fall from positive to negative.
            if -r[g]*x[g]*y[g] > 0 > -s[k]*x[k]*y[k]:
                continue
            counts["pairs_after"] += 1
    return counts


def main(path):
    total = Counter()
    fields = ("all", "pass", "I", "L", "I_after", "L_after", "pairs_after")
    print("chart", *fields, sep="\t")
    for order, marks in sorted(observations(path).items()):
        counts = recount(order, marks)
        print(order, *(counts[x] for x in fields), sep="\t")
        total.update(counts)
    print("total", *(total[x] for x in fields), sep="\t")
    assert [total[x] for x in fields] == [39366, 224, 15, 15, 0, 0, 0]


if __name__ == "__main__":
    main(Path(argv[1]) if len(argv) > 1 else
         Path(__file__).resolve().parents[1] / "data" / "survivors.txt")
