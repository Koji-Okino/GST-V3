"""Recount the input profiles of [4] and identify the rows of [1, Theorem 5]."""
from pathlib import Path
from runpy import run_path
from hashlib import sha256
from collections import Counter
from itertools import combinations

root = Path(__file__).resolve().parents[1]
run_path(str(root / "code/limit.py"))
raw = (root / "data/gap190.tsv").read_bytes()
assert sha256(raw).hexdigest() == "a34131076cd507b9c84d381d36a7e7bd1679742159af48686c6d36afc060750c"
header, *records = raw.decode("ascii").splitlines()
assert header == "n\tA\tE\tprofile\tstatus\tedges"
assert len(records) == 393
labels = set(range(1,6))
edges = list(combinations(sorted(labels), 2))
counts = Counter()
boundary, stars, seen = [], [], set()
for row in records:
    n,A,E,profile,status,vec = row.split("\t")
    n,A,E = map(int, (n,A,E))
    assert (n,profile) not in seen and status == 'outside'
    seen.add((n,profile))
    counts[n,E] += 1
    d = list(map(int,profile))
    single = dict(zip(sorted(labels),d[:5],strict=True))
    weight = dict(zip(edges,d[5:],strict=True))
    assert sum(single.values()) == A and 7*n-3*sum(d)==6
    # At edge ab, remove every split in which a,b are on the same side.
    # Equivalently, start with n minus all degrees and add the separating splits.
    residual = {}
    for a,b in edges:
        sep = single[a] + single[b] + sum(w for edge,w in weight.items()
                                         if (a in edge) != (b in edge))
        residual[a,b] = n-sum(d)+sep
    assert list(residual.values()) == list(map(int,vec.split(',')))
    assert min(residual.values())>=0 and sum(residual.values())==E
    if E!=8:
        continue
    boundary.append(row)
    centers = [a for a in labels if sum(w for e,w in residual.items() if a in e)==E]
    if not centers:
        continue
    center, = centers
    assert n==12 and single[center]==2
    i,h = sorted(a for a in labels-{center} if single[a]==1)
    rest = labels-{center,i,h}
    def pair(a,b):
        return weight[tuple(sorted((a,b)))]
    c = pair(i,h)
    assert c+pair(*rest)==4
    for a,b in [sorted(rest),sorted(rest,reverse=True)]:
        assert pair(i,a)+pair(h,b)==4
    sides = sorted(sorted(pair(s,a) for a in rest) for s in [i,h])
    small, large = sorted(map(sum,sides))
    assert small+large==8 and sides[0] in ([1,2],[2,2])
    # For fixed data use the degree bound from [1] in the nondegenerate case.
    bound = 1+2*c if small==3 else 4+c
    stars.append((len(boundary),profile,center,small,c,bound))

assert counts == {(12,8):51,(12,10):56,(12,12):75,(15,10):165,(15,12):46}
assert sha256(('\n'.join([header]+boundary)+'\n').encode()).hexdigest() == (
    'bbc0a011d95f094f367e882eebf5c6ca2202141d351694f59b1dd4f8ba35b470')
assert [(r,d,c,b) for r,_,_,d,c,b in stars] == [
    (3,4,3,7),(5,3,2,5),(8,4,2,6),(11,3,1,3),(13,4,1,5),(16,4,0,4)]
print('Degree E=8 E=10 E=12 Total')
for n in [12,15]:
    nums = [counts[n,E] for E in [8,10,12]]
    print(n,*nums,sum(nums))
print('All',*(counts[12,E]+counts[15,E] for E in [8,10,12]),len(records))
print('E=8 row, profile, original center, d, c, fixed-data bound')
for record in stars:
    print(*record)
print('Six stars among 51 profiles at E=8. No profile removed.')
