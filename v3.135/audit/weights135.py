"""Perturb every used entry of the eleven cubic certificates in turn.

The sparse computation sums all terms again for each single change.
The dense computation forms all perturbed weight vectors at once.
Both calculations use the original signed integer multipliers.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import cubic135 as sparse
from dense135 import dense
from flint import fmpz_mat


def audit(w, d, extra, weights):
    S, E, aux = sparse.build(w, d, w.upper().index(d))
    keys, left, right, _, _ = dense(w, d)
    assert not extra and not aux and len(keys) == len(set(keys)) == 476
    for rows, vectors in ((S, left), (E, right)):
        for row, item in zip(rows, vectors, strict=True):
            assert row == {m: a for m, a in zip(keys, item.vector, strict=True) if a}
    ids, values = zip(*weights)
    assert list(ids) == sorted(set(ids)) and all(values)
    assert all(0 <= i < len(S) + len(E) for i in ids)
    assert any(i < len(S) for i in ids)
    assert all(a > 0 for i, a in weights if i < len(S))
    strict = sum(i < len(S) for i in ids)
    all_rows, all_vectors = S + E, left + right
    basis = fmpz_mat([list(all_vectors[i].vector) for i in ids])
    assert (fmpz_mat([list(values)]) * basis).is_zero()
    # Row j increases the j-th multiplier by one, even if it becomes zero.
    perturb = fmpz_mat([[a + (j == k) for k, a in enumerate(values)]
                        for j in range(len(ids))])
    changed = perturb * basis
    positions = {key: j for j, key in enumerate(keys)}
    index = [[(positions[m], c) for m, c in all_rows[i].items()] for i in ids]
    original = [0] * len(keys)
    for a, row in zip(values, index, strict=True):
        for k, c in row:
            original[k] += a * c
    assert not any(original)
    for j, idx in enumerate(ids):
        residual = [0] * len(keys)
        for i, row in enumerate(index):
            a = values[i] + (i == j)
            for k, c in row:
                residual[k] += a * c
        assert any(residual)
        assert {keys[h]: x for h, x in enumerate(residual) if x} == all_rows[idx]
        assert all(changed[j, h] == x for h, x in enumerate(residual))
    return len(S), len(E), len(keys), strict, len(ids) - strict


if __name__ == "__main__":
    records = sparse.data("cubic135")
    assert len(records) == 11
    print("Order, strict rows, equations, coefficients, changes to strict and equality weights")
    stats = []
    for _, w, d, extra, weights in records:
        counts = audit(w, d, extra, weights)
        stats.append(counts)
        print(w, *counts, flush=True)
    totals = list(map(sum, zip(*stats)))
    assert totals == [11266, 3768, 5236, 2025, 3199]
    print("Totals", *totals)
    print("All 5224 separate increments give identical nonzero residuals in both bases.")
