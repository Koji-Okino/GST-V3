"""Audit the supplied recovery certificates using affine coordinates over Q."""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from csv import DictReader
from functools import lru_cache
from itertools import combinations
from sympy import Matrix

root = Path(__file__).resolve().parents[1]
labels = ["".join(q) for k in (1,2) for q in combinations("12345", k)]
# Work modulo constant translations by taking four successive differences.
points = Matrix([[int(i in t)-int(j in t) for t in labels]
                 for i,j in zip("1234","2345")])


def read(path, header):
    with (root/path).open(encoding="ascii", newline="") as stream:
        data = DictReader(stream, delimiter="\t")
        assert data.fieldnames == header.split()
        rows = list(data)
    assert all(len(row) == len(data.fieldnames) and all(row.values()) for row in rows)
    return rows


def key(row):
    return row["profile"], row["observed"]


def listed(text, group):
    # The certificate orders labels numerically, unlike the observed column.
    return text == ",".join(sorted(group, key=int))


@lru_cache(None)
def frame(x,s,b,a):
    cols = [labels.index(i) for i in (x,s,b,a)]
    basis = points[:, cols]
    coeff = basis.inv() * points
    assert basis*coeff == points and coeff[:,cols] == Matrix.eye(4)
    return {name:tuple(coeff[:,j]) for j,name in enumerate(labels)}


def check(cert):
    profile, obs = key(cert)
    weight = dict(zip(labels, map(int,profile), strict=True))
    O = set(obs.split(","))
    a,b,x,s,u,v = [cert[name] for name in ("a","b","x","s","u","v")]
    method = cert["method"]
    assert [i for i in labels if weight[i]>=2 and i not in O] == [a,b]
    assert weight[a] == weight[b] == 2
    z = frame(x,s,b,a)
    assert Matrix([z[i] for i in O]).rank() == 4
    centers = {i for i,(X,S,r,l) in z.items() if X==S==0}
    assert O.isdisjoint(centers) and sum(weight[i] for i in centers) == 4
    assert sum(weight[i]-2*(i in O) for i in labels if i not in centers) == 4

    def fiber(direction):
        # Vanishing S selects x, vanishing X selects s.
        zero = 1 if direction == x else 0
        return {i for i in labels if i not in centers and not z[i][zero]}

    def flag(direction):
        Z = fiber(direction)
        assert direction in Z and weight[direction]-2*(direction in O) == 1
        assert sum(weight[i] for i in Z) == 5 and len(Z&O) == 2
        # The center a is the fourth basis vector, and b is the third.
        align = {c:sum(z[i][k]==0 for i in Z&O) for c,k in ((a,2),(b,3))}
        assert max(align.values()) <= 1
        return align

    inner, second = fiber(x)&O, fiber(s)&O
    assert listed(cert["inner"],inner) and not (inner & second)
    aligned = flag(x)
    if method == "forced":
        assert u in (a,b) and listed(v,second)
        assert aligned[u] != flag(s)[u]
        return 4

    assert weight[s] == 1 and s not in O
    if method in ("zero","rank"):
        assert len(second) == 1
        t, = second
        assert z[t][2] != 0 and z[t][3] != 0
    else:
        assert not second

    if method in ("zero","rank","mixed"):
        # Both x and s have zero heights. Normalize the outside records to S=1.
        pairs = {i:(r/S,l/S) for i in O-inner-second for X,S,r,l in [z[i]]}
        assert len(pairs) == (3 if method == "mixed" else 2)
        if method == "rank":
            assert x in O and listed(",".join((u,v)),pairs)
            assert aligned[a] == aligned[b] == 1
            assert Matrix([pairs[u],pairs[v]]).rank() == 2
            return 4
        if method == "mixed":
            assert aligned[a] + aligned[b] == 1
        r,l = pairs[u]
        if v == "r":
            assert r == 0 and l != 0 and aligned[a] == 1
        else:
            assert v == "l" and l == 0 and r != 0 and aligned[b] == 1
        return 5 if method == "mixed" else 4

    # The common graph is now at s. Normalize each record to X=1.
    assert aligned[a] == aligned[b] == 1
    pairs = {i:(r/X,l/X) for i in O for X,S,r,l in [z[i]]}
    if method == "partner":
        assert x in O and u in (a,b)
        partner, = inner-{x}
        keep = O-{partner}
        group = set(v.split(","))
        assert len(group)==2 and group <= keep and listed(v,group)
        index = 0 if u == a else 1
        value, = {pairs[i][index] for i in group}
        assert {i for i in keep if pairs[i][index]==value} == group
        return 5
    if method == "repeat":
        assert int(u) < int(v) and pairs[u] == pairs[v]
        assert {i for i in O if pairs[i] == pairs[u]} == {u,v}
        return 5
    assert method == "line" and v == "-"
    group = set(u.split(","))
    assert len(group)==3 and group <= O and listed(u,group)
    assert len(set(pairs.values())) == 5
    # The affine line through these three points misses the two others.
    # Also check the absence of any collinear quadruple directly.
    assert all(Matrix([[1,*pairs[i]] for i in q]).rank() == 3
               for q in combinations(O,4))
    mat = Matrix([[1,*pairs[i]] for i in group])
    normal, = mat.nullspace()
    assert {i for i in O if normal.dot(Matrix([1,*pairs[i]]))==0} == group
    return 6


old = read("data/five176.tsv", "profile observed bound175 bound176 method")
header = "profile observed bound176 bound177 method"
new = read("results/five177.tsv", header)
tail = read("results/seven177.tsv", header)
high = read("data/eight176.tsv", "profile observed method a b x s k")
proofs = read("results/witnesses177.tsv", "profile observed method a b x s inner u v")
profiles = {row["profile"] for row in old}
assert len(profiles) == 196
expected = set()
for p in profiles:
    assert len(p) == 15 and sum(map(int,p)) == 18 and set(p) <= set("0123")
    heavy = sorted(t for i,t in enumerate(labels) if int(p[i])>=2)
    expected.update((p,",".join(group)) for group in combinations(heavy,5))
assert len(old) == len(expected) == 5166 and set(map(key,old)) == expected
assert list(map(key,old)) == list(map(key,new))
changes = [row for row in new if row["method"] != "-"]
assert len(proofs) == len(changes) == 481
assert list(map(key,changes)) == list(map(key,proofs))
for prior,row in zip(old,new,strict=True):
    assert prior["bound176"] == row["bound176"]
    if row["method"] == "-":
        assert row["bound177"] == prior["bound176"]
for row,cert in zip(changes,proofs,strict=True):
    assert cert["method"] == row["method"]
    assert check(cert) == int(row["bound177"]) < int(row["bound176"])

counts = Counter(int(row["bound177"]) for row in new)
methods = Counter(c["method"] for c in proofs)
assert counts == {1:1135, 2:404, 4:2814, 5:172, 6:591, 7:47, 8:3}
assert methods == {"forced":158,"zero":216,"rank":17,"mixed":19,
                   "partner":47,"repeat":12,"line":12}
assert tail == [row for row in new if int(row["bound177"])>=7]
assert list(map(key,high)) == [key(r) for r in tail if r["bound177"]=="8"]
low = {line.split()[0] for line in (root/"data/minimum163.txt").read_text(
       encoding="ascii").splitlines()}
assert len(low) == 14 and low <= profiles
assert Counter(int(r["bound177"]) for r in new if r["profile"] in low) == {
    1:183, 2:39, 4:562}

print("Successive differences: 196 profiles, 5166 choices, 481 certificates.")
print("Coordinate checks", sorted(methods.items()))
print("Upper bounds", sorted(counts.items()))
print("All 50 rows at bounds 7 or 8 and all 784 minimum-profile choices agree.")
