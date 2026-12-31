"""Projective incidence and cubic evaluation for the 234 remaining omissions."""
import limit
from collections import Counter
from csv import DictReader
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from math import gcd, prod
from sympy import Matrix

path = Path(__file__).resolve().parents[1] / "results" / "choices165.tsv"
labels = list("12345") + ["".join(a) for a in combinations("12345", 2)]
V = {s: tuple(int(i in s) - int("5" in s) for i in "1234") for s in labels}

def project(s, u):
    """Normalize a representative after projection from v_u."""
    a, b = V[s], V[u]
    j = next(i for i in range(4) if b[i])
    c = tuple(a[i]*b[j] - b[i]*a[j] for i in range(4) if i != j)
    g = gcd(*c)
    assert g > 0
    if next(x for x in c if x) < 0:
        g = -g
    return tuple(x//g for x in c)

def det(a, b, c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3] - b[(i+2)%3]*c[(i+1)%3])
               for i in range(3))

mon = list(combinations_with_replacement(range(3), 3))
def cubic_rank(pts):
    return Matrix([[prod(p[j] for j in f) for f in mon] for p in pts]).rank()

stats = Counter()
quadratic = Counter()
signs = Counter()
seen = set()
report = ["profile	observed	old_bound	projected_points	max_collinear	negative_signs	reason	new_bound"]
def record(row, reason, bound, size="-", line="-", neg="-"):
    report.append("\t".join(map(str,(row["profile"], row["observed"], row["upper_bound"],
                               size, line, neg, reason, bound))))
with path.open(encoding="ascii", newline="") as h:
    for row in DictReader(h, delimiter="\t"):
        if row["upper_bound"] != "2":
            assert row["upper_bound"] == "1"
            record(row,"inherited_"+row["test"],1)
            continue
        w = dict(zip(labels, map(int, row["profile"])))
        u = row["unobserved_heavy"]
        obs = set(row["observed"].split(","))
        light = {s for s in labels if w[s] == 1}
        assert len(u) == 2 and len(obs) == 6 and len(light) == 6-w[u]
        assert all(w[s] == 2 for s in obs)
        assert (row["profile"], u) not in seen
        seen.add((row["profile"], u))
        x = {s: project(s,u) for s in obs | light}
        pts = sorted(set(x.values()))
        assert len({x[s] for s in obs}) == 6
        assert not {x[s] for s in obs} & {x[s] for s in light}
        lines = {frozenset(p for p in pts if not det(a,b,p))
                 for a,b in combinations(pts, 2)}
        k = max(map(len, lines))
        if w[u] == 2:
            quadratic[len(pts), k] += 1
            if len(pts) == 10:
                i, j = u
                assert (i in obs | light) != (j in obs | light)
                A = set("12345") - set(u)
                negative = 0
                for t in A:
                    pair = "".join(sorted(A - {t}))
                    assert (t in obs | light) != (pair in obs | light)
                    negative += int(pair in obs | light)
                    assert all("".join(sorted((t,r))) in obs | light for r in u)
                signs[negative] += 1
                assert set(pts) == {project(s,u) for s in labels if s != u}
                reason = {0:"all_positive",2:"two_negative",3:"all_negative_open"}[negative]
                record(row,reason,1+int(negative == 3),len(pts),k,negative)
            else:
                record(row,"light_collision",1,len(pts),k)
            continue
        assert w[u] == 3 and row["residual_degree_16"] == "2"
        stats[len(pts), k] += 1
        reason = {(9,4):"four_collinear",(9,3):"cubic_pencil",(8,3):"eight_points_open"}
        record(row,reason[len(pts),k],1+int(len(pts)==8),len(pts),k)
        if k == 3:
            grid = {project(s,u) for s in labels if len(s) == 2 and s != u}
            assert len(grid) == 9 and set(pts) <= grid
            assert cubic_rank(pts) == cubic_rank(grid) == 8
            triples = [line for line in lines if len(line) == 3]
            assert set().union(*triples) == set(pts)
            if len(pts) == 8:
                assert sorted(Counter(x.values()).values()) == [1]*7 + [2]

assert stats == {(9,4):30, (9,3):40, (8,3):18}
assert quadratic == {(10,4):72, (9,4):55, (9,3):18, (8,3):1}
assert len(seen) == 234 and signs == {0:2, 2:19, 3:51}
print("Quadratic omissions with previous bound two:", sum(quadratic.values()))
print("Projected counts (points, max collinear, choices):",
      sorted((n,k,v) for (n,k),v in quadratic.items()))
print("Quadratic omissions with light collisions:", sum(quadratic.values())-quadratic[10,4])
print("Quadratic omissions with ten points (negative signs, choices):", sorted(signs.items()))
print("Cubic omissions with previous bound two:", sum(stats.values()))
print("Nine projected points, four collinear:", stats[9,4])
print("Nine projected points, cubic rank eight, all on triples:", stats[9,3])
print("Eight projected points, cubic rank eight, two light marks coincide:", stats[8,3])

assert len(report) == 2017
assert len({tuple(line.split("\t")[:2]) for line in report[1:]}) == 2016
assert Counter(line.split("\t")[-1] for line in report[1:]) == {"1":1947,"2":69}
table = ("\n".join(report)+"\n").encode("ascii")
assert table == path.with_name("choices166.tsv").read_bytes()
print("All 2016 rows of choices166.tsv reproduced. Bounds one and two: 1947, 69.")

# Check the line restrictions in (16)–(22) on the plane X1+X2+X3=0.
from sympy import symbols, cancel
x, y, z, c = symbols("x y z c")
X = (x, y, -x-y)
k = symbols("k1:4")
L = [a+z for a in X]
T = sum(k)
H = sum(a*b*(b-z) for a,b in zip(k,X))
R = 2*z**2-sum((k[i]+k[j])*L[i]*L[j]/(T-2*k[3-i-j])
               for i,j in combinations(range(3),2))
assert (H-2*T*z**2+sum((k[i]+k[j])*L[i]*L[j]
              for i,j in combinations(range(3),2))).expand()==0
for i,sub in enumerate(({x:-z},{y:-z},{y:z-x})):
    assert cancel((H-4*k[i]*z**2-(T-2*k[i])*R).subs(sub))==0
    if i:
        special = x*(x-z)+2*z**2+c*L[1]*L[2]
        vals = dict(zip(k,(0,1,-1)))
        assert (H-4*k[i]*z**2+k[i]*special).subs(vals).subs(sub).expand()==0
for signs in [(1,1,1),(-1,-1,1)]:
    r = signs.count(-1)
    total = sum(a*b*(b+e*z) for a,b,e in zip(k,X,signs))
    diff = (total+2*(r-1)*signs[0]*k[0]*z**2).subs(x,signs[0]*z)
    rhs = (k[1]+k[2])*y*(y+z) if r==0 else (y-z)*(k[1]*y+k[2]*(y-2*z))
    assert (diff-rhs).expand()==0
print("Restrictions for zero, two and three negative signs verified.")
