"""Reconstruct the orbits, compare every sparse and dense test, and perturb the certificates.

All data written by the mutation tests are in a temporary directory.
"""

from contextlib import redirect_stdout
from io import StringIO
from tempfile import TemporaryDirectory
from math import gcd
from collections import Counter
from itertools import permutations, product
from pathlib import Path
import json, sys

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "code"))
import bilinear133 as b, second133 as s

base = root / "data"
seeds = [ln.split() for ln in (base / "orbits119.tsv").read_text().splitlines()[1:]]
d0 = {
    "A": (1,),
    "B": (2,),
    "F": (1, 2),
    "G": (1, 3),
    "H": (1, 4),
    "I": (1, 5),
    "J": (2, 3),
    "K": (2, 4),
    "L": (2, 5),
    "M": (3, 4),
    "N": (3, 5),
    "O": (4, 5),
}
rd = {tuple(sorted(v)): k for k, v in d0.items()}


def permute(k, r):
    return rd.get(tuple(sorted(r[i - 1] for i in d0[k])), "")


sym = [
    r
    for r in permutations(range(1, 6))
    if all(permute(k, r) and ((permute(k, r) in "ABGKM") == (k in "ABGKM")) for k in d0)
]
assert sym == [(1, 2, 3, 4, 5), (2, 1, 4, 3, 5)]


def transport(w, reverse=1, apply=1):
    n = len(w)
    station = w.upper().index("B" if apply else "A")
    word2 = w + w.swapcase()

    def at(i):
        let = word2[i % (n * 2)]
        result = permute(let.upper(), sym[apply])
        return result.lower() if let.islower() else result

    result = "".join(at(station + (-1 if reverse else 1) * k) for k in range(n))
    return result if result[0] == "A" else result.swapcase()


def orbit(w):
    return frozenset(transport(w, i, j) for i, j in product((0, 1), repeat=2))


odd = set()
for k, deg, w, card, idx in seeds:
    orb = orbit(w)
    assert len(orb) == int(card) == len(idx.split(","))
    assert not (odd & orb)
    odd.update(orb)
assert len(odd) == 48 and all("F" not in w.upper() for w in odd)
print("odd orders", len(odd))


def data(t):
    return json.loads((base / (t + ".json")).read_text())


for t in ("orders132", "orders133"):
    L = data(t)
    W = {w for _, w, _ in L}
    assert len(W) == len(L)
    for i, w, d in L:
        assert transport(transport(w)) == w
        assert "".join(c for c in w if c.upper() != d) in odd
        cnt = Counter(w.upper())
        assert all(cnt[l] == 1 for l in "ABGKM")
        assert cnt[d] == 1 and all(cnt[l] in (0, 2) for l in "FHIJLNO" if l != d)
    pairs = {tuple(sorted([w, transport(w)])) for w in W if transport(w) in W}
    assert all(x != y for x, y in pairs)
    classes = len(set(orbit(w) for w in W))
    assert (len(W), len(pairs), classes) == dict(
        orders132=(73, 13, 60), orders133=(52, 6, 46)
    )[t]
    print(t, "words", len(W), "internal pairs", len(pairs), "classes", classes)
    if t == "orders133":
        assert Counter(d for _, w, d in L if len(w) == 10) == {"L": 2, "N": 2}
    print("paired words", len(pairs) * 2, "outside partners", len(W) - 2 * len(pairs))


# Compare every generated test exactly with its counterpart in the other implementation
def labels(w, d, p, j):
    n = len(w)
    keys = [(j, (p + r) % n) for r in range(1, n)]
    keys.extend([(j, n + "FHIJLNO".index(h)) for h in "FHIJLNO" if h not in w.upper()])
    keys.extend([(j, 20 + k) for k in range(1 if w[p].upper() == d else 4)])
    assert len(set(keys)) == len(keys)
    return keys


tot = Counter()
loops = Counter()
peak = 0
for r, w, d, p, q, cert in data("bilinear133"):
    A = b.build(w, d, p, q)
    B = s.matrices(w, d, p, q)
    x = labels(w, d, p, 0)
    y = labels(w, d, q, 1)
    slot = [(xx, yy) for xx in x for yy in y]
    offsets = []
    for k, (a, e) in enumerate(zip(A, B)):
        assert len(a) == len(e)
        offsets.extend([k] * len(a))
        for g, h in zip(a, e):
            assert len(h) == len(slot)
            assert {t: u for t, u in zip(slot, h) if u} == g
        loops[k] += len(a)
    vals = [0] * len(slot)
    tests = B[0] + B[1] + B[2]
    assert any(offsets[i] == 0 and val > 0 for i, val in cert)
    assert all(offsets[i] == 1 or val > 0 for i, val in cert)
    for i, val in cert:
        tot[offsets[i]] += 1
        peak = max(peak, abs(val))
        for a, n in enumerate(tests[i]):
            vals[a] += val * n
    assert not any(vals)
assert loops == {0: 8383, 1: 3210, 2: 155}
assert tot == {0: 2039, 1: 2474, 2: 5} and peak == 19412516628927963471592663029767492
print(
    "all matched tests", sum(loops.values()), "by kind", *(loops[j] for j in range(3))
)
print("terms", sum(tot.values()), "by kind", *(tot[j] for j in range(3)), "peak", peak)


def reject(check, *args):
    try:
        check(*args)
    except AssertionError:
        return
    raise AssertionError("An altered certificate was accepted")


def dense_run(folder, row):
    (folder / "bilinear133.json").write_text(json.dumps([row]), encoding="ascii")
    with redirect_stdout(StringIO()):
        s.run(folder)


# Test one record at a time. Keep indices, signs, counts and gcd intact,
# so rejection must detect a changed bilinear identity.
with TemporaryDirectory() as temp:
    folder = Path(temp)
    (folder / "orders132.json").write_bytes((base / "orders132.json").read_bytes())
    records = data("bilinear133")
    assert len(records) == 21
    for row in records:
        _, w, d, p, q, cert = row
        forms = b.build(w, d, p, q)
        b.verify(*forms, cert)
        dense_run(folder, row)
        j, h = cert[0]
        assert h > 0 and forms[0][j]
        cert[0][1] = h + 1
        assert gcd(*(x for _, x in cert)) == 1
        reject(b.verify, *forms, cert)
        reject(dense_run, folder, row)
print("Original accepted and changed weight rejected, sparse 21/21, dense 21/21")
