"""Reconstruct the indicator lists by matrix inversion modulo constants."""

from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from csv import DictReader
from itertools import combinations
import sympy as S

root = Path(__file__).resolve().parents[1]
labels = list("12345") + ["".join(t) for t in combinations("12345", 2)]


def read(file):
    return list(DictReader((root / file).read_text("ascii").splitlines(), delimiter="\t"))


def vector(s):
    return S.Matrix([int(i in s) for i in "12345"])


def lists(row):
    weights = dict(zip(labels, map(int, row["profile"]), strict=True))
    obs = row["observed"].split(",")
    a, b = (s for s in labels if weights[s] == 2 and s not in obs)
    assert (a, b) == (row["a"], row["b"])
    p, q = sorted(set("12345") - set(a + b))
    (k,) = (s for s in obs if (p in s) == (q in s))
    simples = [s for s in labels if weights[s] == 1 and (p in s) == (q in s)]
    assert k == row["k"] and simples == row["simple"].split(",")
    others = [s for s in obs if s != k]
    basis = S.Matrix.hstack(
        vector(k), vector(others[-1]), vector(b), vector(a), S.ones(5, 1)
    )
    z, t, r, w, _ = basis.inv() * vector(simples[0])
    assert t == 0 and z * r * w
    basis[:, 2] *= r / z
    basis[:, 3] *= w / z
    inv = basis.inv()
    slopes = []
    for s in simples:
        z, t, r, w, _ = inv * vector(s)
        assert not t and z * r and r == w
        slopes.append(r / z)
    c, d = slopes
    assert c == 1 and d != 1
    table = []
    for s in others:
        z, t, r, w, _ = inv * vector(s)
        assert t
        table.append(
            [
                2 * (r - c * z) / t,
                2 * (w - d * z) / t,
                2 * (w - c * z) / t,
                2 * (r - d * z) / t,
            ]
        )
    assert table[-1] == [0] * 4
    return S.Matrix(table), others, simples


def contains(M, indices):
    v = S.Matrix([int(i in indices) for i in "1234"])
    return M.row_join(v).rank() == M.rank()


records = read("data/seven182.tsv")
changed = {int(r["id"]): r for r in read("results/improvements183.tsv")}
seen = {}
groups = [
    ([17, 18, 20], "13", "13"),
    ([19, 21, 22], "13", "14"),
    ([23, 24, 25], "24", "23"),
    ([26, 27, 28], "23", "23"),
    ([34], "23", "23"),
]
for row in records:
    if row["case"] != "paired":
        continue
    M, order, simple = lists(row)
    n = int(row["id"])
    if n in changed:
        a = changed[n]
        i = simple.index(a["simple"])
        H = M[:, [0, 2] if i == 0 else [3, 1]] / 2
        T = H[[order.index(s) for s in a["order"].split(",")], :]
        assert T[0, :] == T[2, :] and T[1, :] == T[3, :]
        r, w = T[0, :] - T[1, :]
        assert r * w * (r - w) and (str(r), str(w)) == (a["r"], a["w"])
        print("ID", n, "two pairs", (r, w))
        continue
    group, x, y = next(g for g in groups if n in g[0])
    for ids, V in [(x, M[:, :2]), (y, M[:, 2:])]:
        L = V.row_join(S.ones(4, 1))
        assert all(contains(L, I) for I in ([ids] if x == y else ids))
    seen[n] = M
assert len(seen) == 13
tex = (root / "paper.tex").read_text()
for ids, x, y in groups:
    M = seen[ids[0]]
    assert all(seen[n] == M for n in ids)
    line = ",".join(map(str, ids)) + "".join(
        "&(" + ",".join(map(str, M[:3, j])) + ")" for j in range(4)
    )
    assert line in tex
    print(line)
print("All 13 list tests and all 3 two-pair patterns verified.")

m, l, r, w, R, U, Q, L, N, D, B, A, J, c, P, V = S.symbols(
    "m l r w R U Q L N D B A J c P V"
)


def check(v):
    assert S.expand(v) == 0


H, G = S.symbols("H G")
check(
    m * (D * H - r * U * B)
    - l * (D * G - w * U * A)
    - D * (m * H - l * G - U * R)
    + U * (r * m * B - w * l * A - D * R)
)
check(D * Q * J * l - Q * V * l - Q * l * (D * J - V))
m1, m2, l1, l2, c1, c2, p1, p2, E, f, z, t = S.symbols("m1 m2 l1 l2 c1 c2 p1 p2 E f z t")


def expr(m, c, p, H, f):
    return E * m * (H - c * f * B) - p * U * B


check(
    m2 * expr(m1, c1, p1, H, f)
    - m1 * expr(m2, c2, p2, H, f)
    - B * ((c2 - c1) * E * m1 * m2 * f + (m1 * p2 - m2 * p1) * U)
)
check(
    expr(m1, c1, p1 - E * t * m1 * (r - c1 * z), H - r * B * t * U, f - z * t * U)
    - expr(m1, c1, p1, H, f)
)
check(
    S.Matrix([[-c1 * E * m1, -p1], [-c2 * E * m2, -p2]]).det()
    - E * (c1 * m1 * p2 - c2 * m2 * p1)
)
check(S.Matrix([[m2, -m1], [l2, -l1]]).det() - (m1 * l2 - m2 * l1))
a, b, c, d = S.symbols("a b c d")
check(
    S.Matrix([[a, b, 0, 0], [0, 0, c, d], [1, 0, 1, 0], [0, 1, 0, 1]]).det() + a * d - b * c
)
print("Subtraction, graph, wedge and change of basis identities verified.")
