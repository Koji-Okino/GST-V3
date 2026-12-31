"""Independent coordinate and moment checks for the outside rank test."""

from csv import DictReader
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
root = here.parent
import sympy as s


def rows(name):
    with (root / name).open(encoding="ascii", newline="") as stream:
        return list(DictReader(stream, delimiter="\t"))


def vector(label):
    return s.Matrix([int(i in label) - int("5" in label) for i in "1234"])


def columns(r):
    outer = [k for k in r["observed"].split(",") if k != r["k"]]
    basis = s.Matrix.hstack(*map(vector, [r["k"], outer[-1], r["b"], r["a"]]))
    data = basis.inv()
    first, second = r["simple"].split(",")
    x, y, a, b = data * vector(first)
    assert y == 0 and x*a*b
    data = s.diag(1,1,x/a,x/b)*data
    h, y, p, q = data * vector(second)
    assert y == 0 and h*p and p == q and p != h
    k = p/h
    values = []
    for label in outer:
        z, y, r, w = data * vector(label)
        assert y
        values.append([2*(r-z)/y, 2*(w-k*z)/y, 2*(w-z)/y, 2*(r-k*z)/y])
    assert values.pop() == [0]*4
    return s.Matrix(values)


previous = rows("data/seven183.tsv")
directions = {r["id"]: columns(r) for r in previous if r["case"] == "paired"}
changed = set()
counts = Counter()
for index, M in directions.items():
    assert M[:,0] - M[:,3] == M[:,2] - M[:,1]
    ranks = [M[:,list(J)].rank() for J in combinations(range(4), 3)]
    assert len(set(ranks)) == 1
    if ranks[0] < 3:
        changed.add(index)
    counts[ranks[0]] += 1
assert counts == {2:7,3:6}
print("Any-three list ranks:",sorted(counts.items()))
table = rows("results/outside184.tsv")
assert len(table) == 13 and set(r["id"] for r in table) == set(directions)
for r in table:
    assert bool(int(r["determinant"])) == (r["id"] not in changed)
assert [r for r in previous if r["id"] not in changed] == rows("results/seven184.tsv")
five = rows("data/five183.tsv")
for old, new in zip(five, rows("results/five184.tsv"), strict=True):
    for key in ["profile","observed","id178","bound183"]:
        assert old[key] == new[key]
    assert int(new["bound184"]) == int(old["bound183"]) - (old["id178"] in changed)
print("All 5166 assignments and both high-bound tables checked.")
a, b, c, d, e, t = s.symbols("a b c d e t")
assert s.Matrix([[1,a,a*a],[1,b,b*b],[1,c,c*c]]).det().expand() == (
    (b-a)*(c-a)*(c-b)).expand()
assert s.Matrix([[1,a,a*a],[1,b,b*b],[0,0,1]]).det() == b-a
# Remainder test with arbitrary seventh and sixth coefficients.
assert s.expand(t*(a*t**7+b*t**6+d*t**5)-a*(t**8+c*t**7+e)).coeff(t,7) == b-a*c
print("Evaluation determinants, including infinity, and remainder identity verified.")
