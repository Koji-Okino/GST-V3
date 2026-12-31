"""Exact checks for (26)-(41). Use --write to regenerate the two tables.
The real cycle and the inherited profiles come from v3.184, Theorem 3
and (55). This test does not reprove that enumeration.
"""
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
root = here.parent
from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from hashlib import sha256
from io import StringIO
from itertools import combinations, permutations
import sympy as s

args = ArgumentParser(allow_abbrev=False)
args.add_argument("--write", action="store_true")
options = args.parse_args()

labels = "12345"
cycle = "D35 S5 B13 S4 Z S2 D24 T345 B23 S5 B35 S3 B45 S1 D14 Z".split()
assert cycle[6:8] == ["D24", "T345"] and cycle[-3:] == ["S1", "D14", "Z"]
assert [i for i in cycle if i in ("D35", "S4", "S2", "D24", "T345", "S1", "D14")] == (
    "D35 S4 S2 D24 T345 S1 D14".split())
assert cycle[-1] == "Z"

# Exhaust all orders consistent with each short arc, allowing a change
# of sign of all values when crossing between local frames.
central = middle = 0
for p in permutations(labels):
    ends = [set(p[:2]), set(p[-2:])]
    if set("24") in ends:
        where = sorted(p.index(i) for i in "345")
        if where[2] - where[0] == 2:
            assert where == [1, 2, 3]
            assert set([p[0], p[-1]]) == set("12")
            central += 1
    if "1" in (p[0], p[-1]) and set("14") in ends:
        # Pair 14 keeps its order and the complementary triple reverses.
        q = p[:2] + p[2:][::-1] if p[0] == "1" else p[:3][::-1] + p[3:]
        for order in (q, q[::-1]):
            assert (order.index("4") - order.index("1")) * (
                order.index("4") - order.index("2")) < 0
        middle += 1
assert (central, middle) == (4, 12)
print("Orders at T and the last Z:", central, middle)

# Check frame covariance, the difference formula and the collision formula.
y, w, a, b1, c, u, A, B, DA, DB, x = s.symbols("y w a b1 c u A B DA DB x")
F = a + b1*y + c*y**2 + u*y**3
lam = s.diff(F, y)
transformed = (A*F + DA*y + DB).subs(y, (w-B)/A)
assert s.cancel(s.diff(transformed, w).subs(w, A*y+B) - lam - DA/A) == 0
assert s.expand(lam - lam.subs(y, w) - (y-w)*(2*c+3*u*(y+w))) == 0
assert s.cancel(lam - (F-F.subs(y, w))/(y-w) - (y-w)*(c+u*(2*y+w))) == 0
assert s.expand(F.subs({a:0, c:-b1-u}) - y*(y-1)*(u*y-b1)) == 0
lead = lam.subs({b1:1, c:-1-x, u:x})
assert s.expand(lead.subs(y, 1)) == x-1
assert s.cancel(lead.subs(y, 1/x) - 1/x + 1) == 0
print("Frame change, collision formula and normalized residues verified.")

# Residues at S1, S2, S4, T, D24, D14. Entries in the other columns
# vanish after subtracting the common residue.
p, q, r = s.symbols("p q r")
M = s.Matrix([[p-2, 0, 0, x-2, 0, 1], [0, q-2, 0, 1/x-2, 1, 0],
              [0, 0, r-2, 0, 1, 1]])
sol = s.solve([sum(M.row(i))-(15-33-1) for i in range(3)], [p, q, r], dict=True)[0]
assert all(s.cancel(sol[v]-z) == 0 for v, z in zip((p,q,r), (-16-x,-16-1/x,-19)))
M = M.subs(sol)
b, h, d, g, t = s.symbols("b h d g t")
L = [(18+x)/(g-t)+(2-x)/(d-t), (18+1/x)/(h-t)+(2-1/x)/(d-t)-1/(1-t),
     21/(b-t)-1/(1-t)]
for i, j in combinations(range(3), 2):
    R = M.row(i)-M.row(j)
    assert s.cancel(sum(R)) == 0
    finite = sum(R[k]/(t-point) for k, point in enumerate((g, h, b, d, 1)))
    assert s.cancel(finite - L[i] + L[j]) == 0

# The two weights from each row are 2-p_i and 2-x_i.
# Each is positive for p_i < -1 and x_i < 0.
bound = 20/(b-t)
for i, pos, xi, pi in [(0, g, x, p), (1, h, 1/x, q)]:
    assert s.cancel((2-sol[pi]) + (2-xi) - 20) == 0
    diff = (2-sol[pi])*(pos-b)/((b-t)*(pos-t)) + (2-xi)*(d-b)/((b-t)*(d-t))
    assert s.cancel(bound - L[i] - diff - i/(1-t)) == 0
assert s.cancel(L[2] - bound - (1-b)/((b-t)*(1-t))) == 0
print("Row sums, all three differences and strict comparison identities verified.")

def load(name, digest):
    raw = (root / "data" / (name+"184.tsv")).read_bytes()
    assert sha256(raw).hexdigest() == digest
    return list(DictReader(StringIO(raw.decode("ascii")), delimiter="\t"))

rows = load("gap", "36d8f1edf38a4e26e4bc8084557e8300c99364e341d3716bd2160e6d26ed4516")
front = load("boundary", "817416f4bc8ea3aad26ddc885b559d31ef901b9a42da4376a03c94137b11a056")
assert len(rows) == len({(r["n"], r["profile"]) for r in rows}) == 445
assert len(front) == 58 and front == [
    r for r in rows if (r["n"], r["E"]) in (("12","8"), ("15","6"))]

# Local pole and zero orders. A normalized difference within a block gives
# a logarithmic derivative with limiting row (1,0) at zero or (-1,1) at one.
norm = (F-F.subs(y,w)).subs({c:-b1-u})/(y-w)
linear = s.cancel(norm)
assert linear.subs({w:0,y:0}) == b1
assert linear.subs({w:1,y:1}) == -b1+u
types = [(1,1),(2,2),(2,1),(3,1),(3,2)]
for k, l in types:
    assert k >= l and k-1 >= k-l
    for h1, h2 in [(k, l), (l, k)]:
        # Pair and triple residues at normalized values one and zero.
        assert s.expand(lam.subs({c:-2*h2-h1, b1:h2, u:h1+h2, y:1})) == h1
        assert s.expand(lam.subs({c:-2*h2-h1, b1:h2, u:h1+h2, y:0})) == h2
# Case of a double mark on 5. Any difference on the remaining four
# has order 2 and cancels cubic coefficients of pole order at most 2.
U0, U1, Y0, Y1 = s.symbols("U0 U1 Y0 Y1", nonzero=True)
double_u = U0/t**2 + U1/t
double_y = Y0*t**2 + Y1*t**3
double_b = double_u*double_y - s.diff(double_y,t)/(double_y*(double_y-1))
assert s.limit(t*double_b, t, 0) == 2
double_c = -double_b - double_u
assert s.limit(double_y*(2*double_c + 3*double_u*double_y), t, 0) == -2*U0*Y0
assert s.limit(t**2*(2*double_c + 3*double_u), t, 0) == U0

# Verify the projected order rules using all five labels and every
# admissible incoming order. Global reversal preserves both invariants.
def project(o):
    reduced = o.replace("5","")
    circle = frozenset("".join(sorted(pair))
                       for pair in zip(reduced, reduced[1:]+reduced[:1]))
    cut = "".join(sorted(reduced[0]+reduced[-1]))
    return circle, cut

tests = 0
for order in permutations(labels):
    o = "".join(order)
    circle, cut = project(o)
    assert project(o[::-1]) == (circle,cut)
    for end in (0, -1):
        i = o[end]
        after = o[0]+o[:0:-1] if end == 0 else o[-2::-1]+o[-1]
        nc, ncutt = project(after)
        assert nc == circle
        if i == "5":
            assert ncutt == cut
        else:
            assert set(ncutt) & set(cut) == {i} and ncutt != cut
        tests += 1
        pair = "".join(sorted(o[:2] if end==0 else o[-2:]))
        if pair not in ("15", "23", "45"):
            continue
        after = (o[:2][::-1]+o[2:][::-1] if end==0 else o[:3][::-1]+o[3:][::-1])
        nc, ncutt = project(after)
        assert nc == circle
        if pair == "23":
            assert {"14","23"} <= circle and set(ncutt).isdisjoint(cut)
        else:
            assert set(ncutt) & set(cut) == {pair[0]} and ncutt != cut
        tests += 1
assert tests == 312

# The circle is 1234 after relabelling. At the two cuts normalize the
# isolated label to one. It must therefore be greatest among the four.
forward = "1234"
orders = [x[i:]+x[:i] for x in (forward,forward[::-1]) for i in range(4)]
def before(edge, isolated):
    (o,) = [o for o in orders if project(o)[1]==edge and o[-1]==isolated]
    return o
assert before("12","2") == "1432" and before("23","3") == "2143"
assert "1432".index("4") < "1432".index("3")
assert "2143".index("4") > "2143".index("2")

# Start just after B23 in either direction. The two occurrences of vertex
# 1 and of vertex 4 need not be distinguished. Check every cut path.
trails = Counter()
for start, finish in (("12","34"), ("34","12")):
    for vertices in sorted(set(permutations("112344"))):
        route = [start]
        for v in vertices:
            if v not in route[-1]:
                break
            (nxt,) = [k for k in ("12","23","34","14") if v in k and k != route[-1]]
            route.append(nxt)
        else:
            if route[-1] != finish:
                continue
            assert route.count("23") == 1
            j = route.index("23")
            arc = route[j-1:j+2]
            assert arc in (["12","23","34"],["34","23","12"])
            trails[arc[0]] += 1
assert trails == {"12":4, "34":4}
print("Projected transitions:", tests, "closed cut paths:", sum(trails.values()),
      "oriented singleton orders 1432 and 2143.")
# The sign estimates in (36)-(40) require positive weights and the
# real and imaginary parts of a reciprocal complex difference.
r1, i1, weight = s.symbols("r1 i1 weight", real=True)
assert s.cancel(weight/(r1+s.I*i1) - weight*(r1-s.I*i1)/(r1*r1+i1*i1)) == 0
assert s.diff(weight/(t-b),t) == -weight/(t-b)**2
# At an ordinary simple singleton, verify the incoming comparison from
# the leading terms of the label difference for p=-18.
assert s.limit((Y0*t - Y1*t)*(2*17/t - 54*(Y0*t + Y1*t)/t),t,0) == 34*(Y0-Y1)
# A conjugate pair of residues with sum -16 has negative reciprocal sum.
assert s.cancel(1/(-8+s.I*i1)+1/(-8-s.I*i1)+16/(64+i1**2)) == 0
for extra in (1,2):
    assert [n for n in range(3,8) if 2*(n+extra)<=n+3+2*extra] == [3]

# Recompute all residual graphs and check the four cases at n=15, E=6.
pairs = ["".join(p) for p in combinations(labels, 2)]
four = {}
for row in rows:
    n = int(row["n"])
    w = dict(zip(list(labels)+pairs, map(int, row["profile"]), strict=True))
    assert 7*n-3*sum(w.values()) == 6 and sum(w[i] for i in labels) == int(row["A"])
    edges = {e:n-sum(v for k,v in w.items() if len(set(k)&set(e)) != 1) for e in pairs}
    assert min(edges.values()) >= 0 and sum(edges.values()) == int(row["E"])
    assert ",".join(map(str,edges.values())) == row["edges"]
    if n == 15 and row["E"] == "6":
        assert row["profile"].startswith("11112")
        four[row["profile"]] = {e:v for e,v in edges.items() if v}
assert four == {"111121242242433":{"34":2,"45":4},
                "111122232243432":{"23":2,"45":4},
                "111122241342423":{"24":2,"34":2,"45":2},
                "111122332332423":{"14":1,"24":1,"34":1,"35":2,"45":1}}
for name, edges in four.items():
    if edges["45"] != 4:
        continue
    shared = sum(v for k,v in edges.items() if len(set(k) & set("45"))==1)
    away = sum(v for k,v in edges.items() if not set(k) & set("45"))
    poles = 3+shared
    zeros = edges["45"]-away
    assert zeros > poles-2
    print(name,"poles at most",poles,"zeros at least",zeros)
star = "111122241342423"
w = dict(zip(list(labels)+pairs, map(int, star)))
assert [e for e in pairs if w[e]%2] == ["15","23","45"]
assert [15-33+2*w[i]-sum(v for k,v in four[star].items() if i in k)
        for i in labels] == [-16,-18,-18,-22,-16]
print("Star residues, odd splits, reciprocal and sign counts verified.")
kept = [r for r in rows if r["profile"] not in four or r["n"]!="15"]
counts = Counter((r["n"], r["E"]) for r in kept)
assert counts == {("12","8"):54, ("12","10"):57, ("12","12"):80,
                  ("15","8"):37, ("15","10"):165, ("15","12"):48}
boundary = [r for r in kept if r["E"]=="8"]
assert len(boundary)==91
print("Removed four profiles. Both boundary degrees now have E=8.")
for name, data in (("gap", kept), ("boundary", boundary)):
    fields = list(data[0])
    lines = [fields] + [[row[k] for k in fields] for row in data]
    raw = "".join("\t".join(line)+"\n" for line in lines).encode("ascii")
    out = root / "results" / (name+"185.tsv")
    if options.write:
        out.write_bytes(raw)
    assert out.read_bytes() == raw
    print(out.name, len(data), "rows verified.")
