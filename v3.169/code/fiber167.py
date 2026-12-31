"""The six-record table and the incidence calculation for the 18 cubic omissions."""
import limit
from collections import Counter
from csv import DictReader
from itertools import combinations
from math import gcd
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1]/"results"
LABELS = list("12345") + ["".join(p) for p in combinations("12345", 2)]
FIELDS = ("profile", "observed", "old_bound", "projected_points", "max_collinear",
          "negative_signs", "reason", "new_bound", "unobserved_heavy",
          "light_a", "light_b", "light_c", "collinear_triples")


def project(s, u):
    """Plane coordinates from the three labels outside u and the two in u."""
    a, b, c = sorted(set("12345") - set(u))
    i, j = u
    def delta(x, y):
        return int(x in s) - int(y in s)
    v = delta(a,c), delta(b,c), delta(i,j)
    g = gcd(*v)
    assert g > 0
    if next(t for t in v if t) < 0:
        g = -g
    return tuple(t//g for t in v)


def cross(x, y):
    return tuple(x[i-2]*y[i-1] - x[i-1]*y[i-2] for i in range(3))


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def incidence(w, obs, u):
    """Recover the eight points, the two coincident light labels and all triples."""
    assert len(u)==2 and w[u]==3 and all(w[s]==2 for s in obs)
    lights = {s for s in w if w[s]==1}
    assert len(lights)==3
    points = {s:project(s,u) for s in lights|obs}
    grid = {project(s,u) for s in LABELS if len(s)==2 and s!=u}
    pts = set(points.values())
    assert len(grid)==9 and len(pts)==8 and pts < grid
    assert len({points[s] for s in obs})==6
    assert not ({points[s] for s in obs} & {points[s] for s in lights})
    (a,b), = [(a,b) for a,b in combinations(sorted(lights),2) if points[a]==points[b]]
    c, = lights-{a,b}
    assert points[c]!=points[a]
    lines = {frozenset(p for p in pts if dot(cross(x,y),p)==0)
             for x,y in combinations(pts,2)}
    assert max(map(len,lines))==3
    triples = [line for line in lines if len(line)==3]
    assert set().union(*triples)==pts
    return a,b,c,str(len(triples))


def regenerate():
    lines = ["\t".join(FIELDS)]
    seen = set()
    totals = Counter()
    profiles = {7:set(),8:set(),9:set()}
    singles = set()
    triple_counts = Counter()
    ranks = 0
    with (RESULTS/"choices166.tsv").open(encoding="ascii",newline="") as h:
        for r in DictReader(h,delimiter="\t"):
            profile, recorded = r["profile"], r["observed"]
            w = dict(zip(LABELS,map(int,profile),strict=True))
            assert sum(w.values())==18
            obs = set(recorded.split(","))
            heavy = {s for s in w if w[s]>=2}
            m = len(heavy)
            assert len(obs)==6 and obs<heavy and m in profiles
            key = profile,tuple(sorted(obs))
            assert key not in seen
            seen.add(key)
            profiles[m].add(profile)
            unobserved = ",".join(sorted(heavy-obs))
            old = r["new_bound"]
            reason = r["reason"]
            extra = ("-",)*4
            if reason=="all_negative_open":
                assert old=="2" and r["negative_signs"]=="3"
                assert m==7 and w[unobserved]==2
                reason = "full_column_rank"
                new = "1"
                ranks += 1
            elif reason=="eight_points_open":
                assert m==7 and old=="2"
                assert r["projected_points"]=="8" and r["max_collinear"]=="3"
                extra = incidence(w,obs,unobserved)
                assert profile not in singles
                singles.add(profile)
                triple_counts[int(extra[-1])] += 1
                new = "2"
            else:
                assert old=="1"
                new = "1"
            totals[m,int(new)] += 1
            lines.append("\t".join((profile,recorded,old,r["projected_points"],
                          r["max_collinear"],r["negative_signs"],reason,new,unobserved,*extra)))
    assert len(seen)==2016 and ranks==51
    assert totals=={(7,1):1158,(7,2):18,(8,1):756,(9,1):84}
    assert len(singles)==18
    assert [len(profiles[m]) for m in (7,8,9)]==[168,27,1]
    assert len(set().union(*profiles.values()) - singles)==178
    print("Heavy splits, profiles, choices, bound one, bound two")
    for m in (7,8,9):
        print(m,len(profiles[m]),totals[m,1]+totals[m,2],totals[m,1],totals[m,2])
    print("Counts for the 196 profiles: 2016 choices, 1998 bound one, 18 bound two.")
    print("All choices have bound one in 178 profiles. New quadratic exclusions:",ranks)
    print("Cubic omissions: 18 distinct profiles, eight points each, all on triples.")
    print("Collinear triples per configuration, choices:",sorted(triple_counts.items()))
    return ("\n".join(lines)+"\n").encode("ascii")


if __name__ == "__main__":
    assert regenerate()==(RESULTS/"choices167.tsv").read_bytes()
    print("All 2016 rows of choices167.tsv reproduced.")
