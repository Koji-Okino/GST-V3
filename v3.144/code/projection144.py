"""Exact projection tests on equality profiles. Run from the archive root."""
import limit
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
from flint import fmpz_mat

BLOCKS = [(i,) for i in range(1, 6)] + list(combinations(range(1, 6), 2))
ROOT = Path(__file__).resolve().parents[1]
WORDS = (ROOT / "data/profiles143.txt").read_text("ascii").splitlines()
assert len(WORDS) == len(set(WORDS)) == 964

def project(center, word):
    i, j, k = sorted(set(range(1, 6)) - set(center))
    l, m = center
    result = Counter()
    for block, entry in zip(BLOCKS, word, strict=True):
        if block == center or entry == "0":
            continue
        def value(a):
            return int(a in block)
        x, y, z = value(i)-value(k), value(j)-value(k), value(l)-value(m)
        first = next(c for c in (x, y, z) if c)
        result[x*first, y*first, z*first] += int(entry)
    assert sum(result.values()) == 15
    return result

def line(b):
 def det(p,q,r):
    a,b,c=p;x,y,z=q;g,h,i=r
    return (b*z-c*y)*g+(c*x-a*z)*h+(a*y-b*x)*i
 return max(sum((a+1)//2 for r,a in b.items() if not det(p,q,r)) for p,q in combinations(b,2))
counts = Counter()
genus = Counter()
extremes = []
for w in WORDS:
    for center, entry in zip(BLOCKS, w, strict=True):
        if entry != "3":
            continue
        b = project(center, w)
        quadrics = [[x*x, x*y, x*z, y*y, y*z, z*z] for x, y, z in b]
        assert fmpz_mat(quadrics).rank() == 6
        maximum = line(b)
        counts[w.count("3"), maximum] += 1
        delta = sum(comb(a, 2) for a in b.values())
        genus[delta] += 1
        if delta == 10:
            assert maximum >= 4
            extremes.append((w, ''.join(map(str, center)), ''.join(map(str, sorted(b.values(), reverse=True)))))
assert counts == {(1,3):150, (1,4):275, (1,5):27, (2,4):285, (2,5):97, (3,4):75, (3,5):66}
assert genus == {5:127, 6:268, 7:327, 8:163, 9:84, 10:6}
print("Quadratic rank six in all", sum(counts.values()), "projections.")
print("Counts by number of weights three and maximum line sum:")
for key in sorted(counts):
    print(*key, counts[key])
print("Birational by the line test:", sum(v for (n,k),v in counts.items() if k >= 4))
print("Genus sums:", sorted(genus.items()))
print("Genus sum ten: profile, center, positive weights in decreasing order")
for row in extremes:
    print(*row)
