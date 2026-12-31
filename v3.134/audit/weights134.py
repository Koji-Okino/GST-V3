"""Test each nonzero weight separately and compare the two expansions.

The coefficient identity has residual zero. Increasing just one weight
by 1 adds exactly the corresponding column. Check this in a sparse
basis by resumming all terms and in a dense basis by an integer matrix.
No gcd or sign test is used to infer a nonzero residual.
"""
from collections import Counter
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import simple134 as sparse
import second134 as dense
from flint import fmpz_mat


def verify(w, d, k, vectors, weights):
    S, E, dim = sparse.coefficients(w, d, k)
    S2, E2, keys, dim2, square = dense.dense(w, d, k)
    assert dim == dim2
    extra = [sparse.sq(dict(enumerate(a, 1))) for a in vectors]
    extra2 = [square(a) for a in vectors]
    for left, right in [(S,S2), (E,E2), (extra,extra2)]:
        for original, expanded in zip(left, right, strict=True):
            assert {j:t for j,t in zip(keys,expanded,strict=True) if t} == original
    rows = S + E + extra
    rows2 = S2 + E2 + extra2
    ids, values = zip(*weights)
    assert len(set(ids)) == len(ids)
    assert any(i < len(S) and a > 0 for i,a in weights)
    assert all(a > 0 or len(S) <= i < len(S)+len(E) for i,a in weights)
    M = fmpz_mat([list(rows2[i]) for i in ids])
    assert (fmpz_mat([list(values)])*M).is_zero()
    # Row j in modified contains the full residual for increment j.
    modified = fmpz_mat([[a+int(j==k) for k,a in enumerate(values)]
                         for j in range(len(values))])*M
    for j, idx in enumerate(ids):
        total = Counter()
        for i, a in weights:
            for key, c in rows[i].items():
                total[key] += (a + int(i==idx))*c
        changed = {key:c for key,c in total.items() if c}
        assert changed and changed == rows[idx]
        assert changed == {key:int(modified[j,h]) for h,key in enumerate(keys)
                           if modified[j,h]}
    return len(S),len(E),len(extra),len(keys),len(weights)


def main():
    data = json.loads((ROOT/"data"/"simple134.json").read_text("ascii"))
    assert len(data)==17
    counts = [verify(*row[1:]) for row in data]
    totals = [sum(group) for group in zip(*counts)]
    assert totals == [5027,1141,19,2253,2184]
    print("Matched strict tests, equalities, extra squares:", *totals[:3])
    print("Original dense coefficient residuals all zero:", totals[3])
    print("Individual +1 changes with nonzero matching residuals:", totals[4])


if __name__ == "__main__":
    main()
