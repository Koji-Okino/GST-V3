"""Independent profile, residue and four-graph checks for gap six."""
from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from csv import DictReader
from itertools import combinations, product, permutations
import sympy as s

root = Path(__file__).resolve().parents[1]


def check_residues():
    # Under a time-dependent affine change y=a*x+b the derivative of
    # the new vector field acquires the logarithmic derivative of a.
    x, y, a, b, da, db, c0, c1, c2, c3 = s.symbols("x y a b da db c0:4")
    f = c0 + c1*x + c2*x**2 + c3*x**3
    g = (a*f + da*x + db).subs(x, (y-b)/a)
    assert s.cancel(s.diff(g, y).subs(y, a*x+b)-s.diff(f, x)-da/a) == 0

    # Normalize the two distinguished values to zero and one.
    # lambda = b1*(1-2*x) + u*x*(3*x-2).
    l, k, m, p = s.symbols("l k m p")

    def simple(b1, u, values, expected):
        for v, e in zip(values, expected, strict=True):
            assert s.cancel(b1*(1-2*v)+u*v*(3*v-2)-e) == 0

    simple(l, k+l, (0, 0, 0, 1, 1), (l, l, l, k, k))
    simple(1, p, (0, 0, 0, 1, 1/p), (1, 1, 1, p-1, 1/p-1))
    simple(l, l+k, (0, 0, 1, 1, l/(l+k)), (l, l, k, k, -l*k/(l+k)))
    # At a singleton the four entries tending to zero satisfy
    # res(u*x^2)=0. In the 3+1 case only the outlier has res(u*x)=1.
    for extra in (0, 1):
        b1 = m+extra
        residues = [b1-2*j for j in (0, 0, 0, extra)] + [p-b1]
        assert residues == [m+extra]*3 + [m-extra, p-m-extra]
    print("Affine transformation and local label residues OK.")


def read(name, fields):
    with (root/name).open(encoding="ascii", newline="") as stream:
        reader = DictReader(stream, delimiter="\t")
        assert reader.fieldnames == fields.split()
        rows = {}
        for row in reader:
            key = int(row["n"]), row["profile"]
            assert key not in rows and None not in row and None not in row.values()
            rows[key] = row
        return rows


vertices = range(1, 6)
edges = tuple(combinations(vertices, 2))
triangles = tuple(combinations(vertices, 3))


def degrees(n, profile):
    assert len(profile) == 15
    singleton = dict(zip(vertices, map(int, profile[:5]), strict=True))
    weight = dict(zip(edges, map(int, profile[5:]), strict=True))
    total = sum(singleton.values())
    d = total + sum(weight.values())
    assert 7*n-3*d == 6
    # Obtain residual degrees by subtracting weighted vertex stars,
    # independently of any test for internal differences.
    star = {i: singleton[i]+sum(weight[e] for e in edges if i in e)
            for i in vertices}
    residual = {(i, j): n-d+star[i]+star[j]-2*weight[i, j] for i, j in edges}
    assert min(residual.values()) >= 0
    assert sum(residual.values()) == 10*n-6*total-4*sum(weight.values())
    return singleton, weight, residual


def certificates(missing, weight, residual):
    # Assign all triangles simultaneously, including repetitions.
    # Only afterwards choose the least eligible unused edge for D.
    if 3*len(missing)+1 > sum(residual.values()):
        return []
    choices = [[t for t in triangles if i not in t] for i in missing]
    solutions = []
    for assigned in product(*choices):
        used = Counter(e for t in assigned for e in combinations(t, 2))
        if any(used[e] > residual[e] for e in edges):
            continue
        reserve = [e for e in edges if weight[e] and residual[e] > used[e]]
        if reserve:
            solutions.append((min(reserve), assigned))
    return solutions


def graphs(weight, pq):
    # Order colors ij, ik, jk. Number vertices by the two-bit group,
    # so the opposite pair for color c joins vertices with XOR c.
    shared = sorted(set(vertices)-set(pq))
    colors = tuple(combinations(shared, 2))
    counts = tuple(weight[e] for e in colors)
    lifts = []
    for endpoint in pq:
        match = {weight[e]+weight[tuple(sorted(({endpoint} | set(shared))-set(e)))]
                 for e in colors}
        assert len(match) == 1
        size = match.pop()
        assert size > 0 and size % 2 == 0
        lifts.append(size//2)
    M = sum(lifts)
    triples = set()
    parities = set()
    for split in product(*(range(c+1) for c in counts)):
        degree = tuple(sum(left if v in (0, color) else full-left
                           for color, (left, full) in enumerate(zip(split, counts), 1))
                       for v in range(4))
        parities.add(sum(val % 2 for val in degree))
        # Every balanced mark of weight m contributes 2m to one vertex.
        # The remaining two contributions are 3,3 or 3,5.
        for second in (3, 5):
            units = weight[pq]-1-(second-1)//2
            if units < 0:
                continue
            for i, j in product(range(4), repeat=2):
                rest = [M-d for d in degree]
                rest[i] -= 3
                rest[j] -= second
                if min(rest) >= 0 and all(v % 2 == 0 for v in rest):
                    assert sum(rest) == 2*units
                    triples.add((degree, split, second))
    if pq == (1, 2):
        assert (lifts, counts) == ([2, 2], (1, 1, 1))
        assert parities == {0, 4} and not triples
        return "parity"
    assert pq == (3, 5) and (lifts, counts) == ([3, 2], (3, 2, 2))
    assert triples == {((2, 2, 5, 5), (0, 1, 1), 3),
                       ((5, 5, 2, 2), (3, 1, 1), 3)}
    return "elimination"


def direct_coverage():
    """Recover (10) without using the inherited list or its filters."""
    found = set()
    for h in (4,5):
        # Use labels 1,2 for the endpoints and 3,4,5 for the outside labels.
        # Enumerate all positive singleton weights of sum h+3.
        for cuts in combinations(range(1,h+3),4):
            c = (0,)+cuts+(h+3,)
            a = {i:c[i]-c[i-1] for i in vertices}
            w = {(i,j): h+1-a[i]-a[j]-int(i>2) for i,j in edges}
            if min(w.values())<0 or w[1,2]<2:
                continue
            if any((w[i,3]+w[4,5])%2 for i in (1,2)):
                continue
            for k in (3,4,5):
                cost=a[k]+sum(w[i,j] for i in (1,2) for j in (3,4,5) if j!=k)
                assert cost==2*h-2+3*a[k]
                if cost>3*h:
                    break
            else:
                # Canonicalize with a full permutation of the five labels.
                def code(perm):
                    v=dict(zip(vertices,perm,strict=True))
                    return ''.join(map(str,[a[i] for i in perm]+[
                        w[tuple(sorted((v[i],v[j])))] for i,j in edges]))
                found.add((3*h,min(map(code,permutations(vertices)))))
    assert found=={(15,"112224333333111"),(15,"111233422422321")}
    print("Direct coverage at E=2: zero profiles in degree 12 and two in degree 15 before the graph tests.")


def check_table():
    old = read("data/collisions174.tsv", "n profile status witness")
    new = read("results/gap175.tsv", "n A E profile status triangles")
    assert Counter(r["status"] for r in old.values()) == {
        "pass": 199, "outside": 404, "fail": 12}
    assert set(new) == {k for k, row in old.items() if row["status"] != "fail"}
    assert len(new) == 603
    totals = Counter()
    exceptional = {}
    for key, row in new.items():
        n, profile = key
        single, w, q = degrees(n, profile)
        A, E = sum(single.values()), sum(q.values())
        assert row["A"] == str(A) and row["E"] == str(E)
        assert old[key]["status"] == ("outside" if A < 5 else "pass")
        if E == 2:
            pair, = (e for e in edges if q[e])
            assert q[pair] == 2
            exceptional[key] = pair
        witness = "-"
        if A < 5:
            status = "outside"
        else:
            missing = [i for i in vertices if not single[i]]
            solutions = certificates(missing, w, q)
            if not solutions:
                status = "residue"
            elif E == 2:
                status = graphs(w, pair)
            else:
                status = "retained"
                _, chosen = min(solutions)
                witness = " ".join("".join(map(str, t)) for t in chosen) or "-"
        assert (status, witness) == (row["status"], row["triangles"]), key
        totals[n, status] += 1
    assert exceptional == {(12, "012224333112011"): (1, 5),
                           (15, "012235333332111"): (2, 5),
                           (15, "112224333333111"): (1, 2),
                           (15, "111233422422321"): (3, 5)}
    order = ("outside", "residue", "parity", "elimination", "retained")
    assert {n: tuple(totals[n, k] for k in order) for n in (12, 15)} == {
        12: (191, 35, 0, 0, 11), 15: (213, 88, 1, 1, 63)}
    print("All 603 profiles and triangle certificates OK.")
    print("Four residual pairs, matching degrees and graph patterns OK.")
    print("Retained including outside range: 202 in degree 12, 276 in degree 15.")


if __name__ == "__main__":
    check_residues()
    direct_coverage()
    check_table()
