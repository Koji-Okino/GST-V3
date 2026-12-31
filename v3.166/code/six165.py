"""Exact finite incidence tests for recovery from six quadratic records."""
import limit
from collections import Counter
from itertools import combinations as choose
from pathlib import Path

data = Path(__file__).resolve().parents[1] / "data"
words = {line.split()[0] for line in (data/"allocations152.txt").read_text().splitlines()}
minimal = {line.split()[0] for line in (data/"minimum163.txt").read_text().splitlines()}
V = {"".join(t): tuple(int(i in t)-int("5" in t) for i in "1234")
     for k in (1, 2) for t in choose("12345", k)}
pairs = {s for s in V if len(s)==2}

def det(rows):
    if len(rows)==1:
        return rows[0][0]
    return sum((-1)**i * a * det([r[:i]+r[i+1:] for r in rows[1:]])
               for i,a in enumerate(rows[0]) if a)

def plane(t):
    rows = [V[z] for z in t]
    return frozenset(s for s in V if not det(rows+[V[s]]))

triples = {t:plane(t) for t in choose(V,3)}
lines = {frozenset(t) for t,p in triples.items() if len(p)==15}
planes = {p for p in triples.values() if len(p)<15}
assert len(lines)==25 and len(planes)==45 and all(len(p & pairs)<=4 for p in planes)
assert all(len(a & b)<=1 for a,b in choose(lines,2))

assert not any(L<=pairs for L in lines)

def allows_center(w, u):
    """Test necessary conditions if a quadratic covector kills u."""
    # For every second supported point v, test the whole line uv.
    # Its intersection with the configuration may have size two or three.
    for v in V:
        if v==u or not w[v]:
            continue
        L = next((g for g in lines if u in g and v in g), {u,v})
        pencil = [p for p in planes if u in p and v in p]
        # In some plane through L the off-line weight would exceed two.
        assert any(sum(w[z] for z in p-L)>2 for p in pencil), (w,u,v)
    # If only u is killed, all cubic weights must occur there.
    # The combined weight at other points on each line through u is at most two.
    return (all(w[z]<=2 for z in V if z!=u) and
            all(sum(w[z] for z in L if z!=u)<=2 for L in lines if u in L))

assert len(words)==964 and len(minimal)==14
counts, omitted, residual, covered = Counter(), Counter(), Counter(), Counter()
assert minimal<=words
classified = []
cases = Counter()
for word in sorted(words):
    w = dict(zip(V, map(int,word)))
    heavy = {v for v in V if w[v]>=2}
    light = {v for v in V if w[v]==1}
    k = len(heavy)
    if k<7:
        assert word not in minimal
        continue
    assert max(w.values())<=3 and sum(w.values())==18
    assert not any(len(p&heavy)>=5 for p in planes)
    counts[k]+=1
    if word in minimal:
        assert k==8 and heavy<=pairs and word.count("3")<=1
        # The three alternatives in (18), including the outside condition.
        singles = sorted(light - pairs)
        cubics = [u for u in heavy if w[u]==3]
        if light & pairs:
            cases[1] += 1
        elif cubics:
            u, = cubics
            i, = singles
            assert i not in u
            cases[2] += 1
        else:
            assert len(singles)==2 and w["".join(singles)]==0
            cases[3] += 1
    for I in choose(sorted(heavy),6):
        other = heavy-set(I)
        omitted[k]+=1
        bound = 1
        test = "multiple_omissions"
        residual_degree = "-"
        if k==9:
            assert heavy<=pairs
            assert other not in lines
            assert all(w[t]==2 for t in other)
        elif k==8:
            assert any(w[t]==2 for t in other)
            assert not any(other<L and L<=heavy for L in lines)
            assert any(other<=p and len(p&heavy)==4 for p in planes)
        else:
            u, = other
            possible = allows_center(w,u)
            covered[w[u], possible, len(light)]+=1
            test = "kernel_possible" if possible else "kernel_excluded"
            bound = 1+int(possible)
            if w[u]==3:
                free = min(6-sum(w[s] for s in p&set(I)) for p in planes
                           if u in p and any(
                               all(w[t]==2 or {u,t,v} not in lines for t in p&set(I))
                               for v in p&light))
                residual[free]+=1
                assert free==len(light)-1
                residual_degree = str(free)
                assert free==bound
        classified.append((word,k,",".join(I),",".join(sorted(other)),len(light),
                           test,residual_degree,bound,int(word in minimal)))
assert counts=={7:168,8:27,9:1} and omitted=={7:1176,8:756,9:84}
assert covered=={(2,False,2):45,(2,False,3):528,(2,False,4):351,
                 (2,True,4):146,
                 (3,False,2):18,(3,True,3):88}, covered
assert residual=={1:18,2:88}
print("Profiles with 7, 8, 9 heavy splits:", *map(counts.get,(7,8,9)))
print("Six-record choices:", *map(omitted.get,(7,8,9)), "total",sum(omitted.values()))
print("Seven heavy splits: weight, passes necessary kernel tests, lights, count")
for a,b,c in sorted(covered):
    print(a, int(b), c, covered[a,b,c])
print("Cubic omission, residual degree 1 or 2:", residual[1], residual[2])
print("Eight and nine heavy splits: all 840 choices pass.")
unique = omitted[8]+omitted[9]+sum(n for (a,b,c),n in covered.items() if not b)
assert unique==1782 and sum(omitted.values())-unique==234
print("Uniqueness bound for 1782 choices, bound of two for 234.")
assert cases == {1:9, 2:3, 3:2}
print("Cases in (18):", *map(cases.get,(1,2,3)), "choices", 28*sum(cases.values()))
assert Counter(row[7] for row in classified)=={1:1782,2:234}
assert sum(row[8] for row in classified)==392
assert all(row[7]==1 for row in classified if row[8])
header = ("profile","heavy_count","observed","unobserved_heavy","light_count",
          "test","residual_degree_16","upper_bound","in_minimum163")
tsv = "".join("\t".join(map(str,row))+"\n" for row in [header]+classified)
assert tsv.encode("ascii") == (data.parent / "results/choices165.tsv").read_bytes()
print("All 2016 rows of choices165.tsv reproduced.")
