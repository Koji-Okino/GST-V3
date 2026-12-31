"""Test each nonzero weight of the twelve certificates in (3) separately.

Recompute the sparse sum after each unit increase. Independently multiply
the full matrix of perturbed weights by the dense coefficient matrix.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import cubic135
import dense135
import series136
import simple136
from square136 import data, indices
from flint import fmpz_mat


def audit(word, double, pole, pairs, weights):
    if pole == double:
        k = word.upper().index(double)
        strict, equations, aux = cubic135.build(word, double, k)
        (positive, *_), n, _ = cubic135.start(word, double, k)
        keys, lhs, rhs, _, variables = dense135.dense(word, double)
        assert not aux and len(keys) == 476 and len(variables) == n == 12
        cubes = {f.vector for f in lhs}

        def linear(values):
            assert len(values) == n and all(type(v) is int for v in values)
            assert any(values)
            vector = sum((a*x for a, x in zip(values, variables)), 0*variables[0])
            return {(i,): v for i, v in enumerate(values, 1) if v}, vector

        extra = []
        for u, v in pairs:
            f, F = linear(u)
            ell, L = linear(v)
            assert f in positive and (F*F*F).vector in cubes
            aux.append(cubic135.mul(f, ell, ell))
            extra.append((L*L)*F)
    else:
        assert (word, double, pole) == ('AlGkImBi', 'L', 'G') and not pairs
        strict, equations = simple136.build(word, double, word.index(pole))
        keys, lhs, rhs = series136.dense(word, double)
        assert len(keys) == 819
        aux, extra = [], []

    sizes = len(strict), len(equations), len(aux)
    counts = indices(weights, *sizes)
    all_rows = strict + equations + aux
    vectors = lhs + rhs + extra
    for row, form in zip(all_rows, vectors, strict=True):
        assert row == {m: a for m, a in zip(keys, form.vector, strict=True) if a}
    ids, values = zip(*weights)
    assert all(all_rows[i] for i in ids)
    basis = fmpz_mat([list(vectors[i].vector) for i in ids])
    assert (fmpz_mat([list(values)]) * basis).is_zero()

    # Each row of the input matrix increments just one original entry.
    changed = fmpz_mat([[a + (j == k) for k, a in enumerate(values)]
                        for j in range(len(ids))]) * basis
    assert changed == basis
    positions = {m: i for i, m in enumerate(keys)}
    assert len(positions) == len(keys)
    support = [[(positions[m], c) for m, c in all_rows[i].items()] for i in ids]

    # The unperturbed vector is included as row index -1.
    for j in range(-1, len(ids)):
        residual = [0] * len(keys)
        for i, row in enumerate(support):
            a = values[i] + (i == j)
            for k, c in row:
                residual[k] += a * c
        if j == -1:
            assert not any(residual)
        else:
            assert any(residual)
            assert all(changed[j, h] == x for h, x in enumerate(residual))
    return (*sizes, len(keys), *counts)


if __name__ == "__main__":
    rows = [(w, d, d, pairs, weights)
            for _, w, d, pairs, weights in data("square136")]
    seed, w, d, k, weights = data("simple136")
    assert (seed, w, d, k) == (5, "AlGkImBi", "L", 2)
    rows.append((w, d, w[k], [], weights))
    assert {w for w, *_ in rows} == {w for _, w, _ in data("orders135") if len(w) == 8}
    assert len(rows) == 12
    print("Word, pole, strict tests, equations, squares, coefficients, changes in each group")
    stats = []
    for w, d, pole, pairs, weights in rows:
        row = audit(w, d, pole, pairs, weights)
        print(w, pole, *row, flush=True)
        stats.append(row)
    totals = list(map(sum, zip(*stats)))
    assert totals == [14268, 4523, 365, 6055, 1832, 3795, 365]
    assert sum(totals[-3:]) == 5992
    print("Totals", *totals)
    print("All 5992 separate increments yield matching nonzero residuals.")
