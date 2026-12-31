"""Rebuild (13), (14) and (18) over Z using FLINT.

Share the basic tests from cubic135.start, simple137.start and long137.build.
The column products, square terms and six weighted sums are computed here.
The two selected fourth-weight tests are also derived directly from (17).
"""
import json
import sys
from itertools import combinations_with_replacement as multisets
from math import prod
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "code"))
import limit
import cubic135
import simple137
import long137
from flint import fmpz_mpoly_ctx

labels = [*range(1, 15), *range(30, 36), *range(40, 44), *range(50, 54), *range(60, 64)]
ring = fmpz_mpoly_ctx.get(tuple(f"x{i}" for i in labels))
x = dict(zip(labels, ring.gens(), strict=True))
zero = ring.constant(0)
wt = {i: 1 + (i >= 30) + (i >= 50) + (i >= 60) for i in labels}


def read(name):
    return json.loads((root / "data" / (name + ".json")).read_text("ascii"))


def monomial(ids):
    return prod((x[i] for i in ids), start=ring.constant(1))


def convert(group):
    return [sum((a * monomial(m) for m, a in f.items()), zero) for f in group]


def distinct(group):
    return list({tuple(f.terms()): f for f in group}.values())


def cubic(record):
    _, word, double, k, pairs, weights = record
    generator = cubic135 if word[k].upper() == double else simple137
    tests, n, h = generator.start(word, double, k)
    assert h == 6 and n in (11, 14)
    A1, B1, A2, B2, A3, B3 = map(convert, tests)
    M1 = [x[i] for i in range(1, n + 1)]
    M2 = [f*g for f, g in multisets(M1, 2)] + [x[i] for i in labels if wt[i] == 2]
    S = distinct(A3 + [f*g for f in A1 for g in A2] + [f*g*h for f, g, h in multisets(A1, 3)])
    E = distinct(B3 + [f*g for f in B1 for g in M2] + [f*g for f in B2 for g in M1])

    def linear(vector):
        assert all(type(a) is int for a in vector)
        return sum((a*t for a, t in zip(vector, M1, strict=True)), zero)

    squares = []
    for left, right in pairs:
        f, L = linear(left), linear(right)
        assert f in A1 and L != zero
        squares.append(f * L**2)
    columns = S + E + squares
    counts = [0, 0, 0]
    total = zero
    assert [i for i, _ in weights] == sorted({i for i, _ in weights})
    for i, a in weights:
        assert type(i) is int and 0 <= i < len(columns) and columns[i] != zero
        group = int(i >= len(S)) + int(i >= len(S) + len(E))
        assert type(a) is int and a != 0 and (group == 1 or a > 0)
        counts[group] += 1
        total = total + a * columns[i]
    assert counts[0] > 0 and counts[2] == len(pairs) and total == zero
    print(word, "strict, equality, square", *counts, "sum 0")
    return counts


def row61(A4):
    # At I, the finite divisor is F K O. X_G and X_K have labels 1 and 2.
    T = x[5] + x[2] + x[10]
    E = x[30] + x[35] + x[5]*x[10] + x[2]*(x[5] + x[10])
    U, V, Y = (x[j] - x[j+1] + x[j+3] for j in (40, 50, 60))
    a3 = V - T*U
    a4 = Y - T*V + (T**2 - E)*U
    assert A4[32] == a4 and A4[33] == U*x[1]**2 - a3*x[1] + a4


def quartic():
    data = read("quartic137")
    assert data["word"] == "AGkbMi"
    tests, n, h = cubic135.start(data["word"], "I", 5)
    assert (n, h) == (11, 6)
    tests = list(map(convert, tests + list(long137.build())))
    A, B = tests[::2], tests[1::2]
    row61(A[3])
    selected = []
    total = zero
    for factors, a in data["positive"]:
        assert type(a) is int and a > 0 and sum(j for j, i in factors) == 4
        assert all(1 <= j <= 4 and 0 <= i < len(A[j-1]) for j, i in factors)
        selected.extend(i for j, i in factors if j == 4)
        total = total + a * prod(A[j-1][i] for j, i in factors)
    assert sorted(selected) == [32, 33]
    for j, i, ids, a in data["equations"]:
        assert type(a) is int and a != 0 and j + sum(wt[t] for t in ids) == 4
        assert 1 <= j <= 4 and 0 <= i < len(B[j-1])
        total = total + a * monomial(ids) * B[j-1][i]
    counts = [len(data["positive"]), len(data["equations"])]
    assert counts == [322, 1421] and total == zero
    print(data["word"], "strict, equality", *counts, "sum 0")
    print("Row 61 at A and G matches the explicit tests in (17).")
    return counts


if __name__ == "__main__":
    counts = [cubic(record) for record in read("cubic137")]
    assert len(counts) == 5 and list(map(sum, zip(*counts))) == [897, 2255, 58]
    assert sum(map(sum, counts)) + sum(quartic()) == 4953
    print("FLINT verified all six integer sums and 4953 nonzero weights.")
