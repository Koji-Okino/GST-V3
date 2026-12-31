"""Additional simple-pole verification in a dense coefficient basis.

Use rational projective test lifts solely to determine order, signs
and gaps. Compare every test with the sparse implementation, then
sum the certificates in the dense basis independently. Python 3.10+.
"""

import limit
import json
from fractions import Fraction
from itertools import product, combinations, combinations_with_replacement
from math import gcd, prod
from pathlib import Path
import simple134


def sgn(y):
    return (y > 0) - (y < 0)


def case(c):
    return 1 if c.isupper() else -1


def rows():
    for a, b, c, d in product(range(-2, 3), repeat=4):
        f = -a - b - c - d
        v = (a, b, c, d, f)
        if abs(f) > 2 or gcd(*v) != 1 or next(y for y in v if y) < 0:
            continue
        values = (
            a,
            b,
            a + b,
            a + c,
            a + d,
            a + f,
            b + c,
            b + d,
            b + f,
            c + d,
            c + f,
            d + f,
        )
        labels = dict(zip("ABFGHIJKLMNO", values, strict=True))
        yield (
            v[:4],
            labels,
            9
            - sum(1 if k in "ABGKM" else 2 for k, value in labels.items() if not value),
        )


def scale(k, v):
    return tuple(k * t for t in v)


def plus(v, w):
    return tuple(a + b for a, b in zip(v, w, strict=True))


def minus(v, w):
    return tuple(a - b for a, b in zip(v, w, strict=True))


def dense(w, d, k):
    n = len(w)
    names = w.upper()
    assert names[k] != d
    q = (k + 1) % n
    # Affine coordinate num/den, with positive derivative.
    num = [sgn(k - q) * (j - q) for j in range(n)]
    den = [k - j for j in range(n)]
    value = {j: Fraction(num[j], den[j]) for j in range(n) if j != k}
    order = sorted(value, key=value.get)
    assert order[0] == q and value[q] == 0
    leading = case(w[k]) * sgn(num[k])
    hidden = [g for g in "FHIJLNO" if g not in names]
    mult = [1 + int(g == d) for g in names]
    dimension = n - 2 + len(hidden) + 4
    zero = (0,) * dimension
    units = [tuple(int(i == j) for j in range(dimension)) for i in range(dimension)]
    x = dict(zip(order + hidden, [zero] + units[:-4], strict=True))
    pairs = list(combinations_with_replacement(range(dimension), 2))
    keys = (
        [(i + 1, j + 1) for i, j in pairs]
        + [("p", g) for g in hidden]
        + [("a", i) for i in range(4)]
    )
    width = len(keys)

    def dot(v, w):
        return tuple(v[i] * w[j] + (i != j) * v[j] * w[i] for i, j in pairs) + (0,) * (
            len(hidden) + 4
        )

    def sq(v):
        return dot(v, v)

    def total(vectors):
        result = zero
        for y in vectors:
            result = plus(result, y)
        return result

    def extra(i):
        return tuple(int(j == i) for j in range(width))

    pair_product = {g: extra(len(pairs) + j) for j, g in enumerate(hidden)}
    strict = [minus(x[b], x[a]) for a, b in zip(order, order[1:])]
    equal = []
    S = [minus(scale(4, pair_product[g]), sq(x[g])) for g in hidden]
    E = []
    for v, labels, e in rows():
        h = labels[names[k]]
        visible = [i for i in order if labels[names[i]]]
        invisible = [i for i in order if i not in visible]
        hid = [g for g in hidden if not labels[g]]
        roots = [x[i] for i in invisible for _ in range(mult[i])]
        T = total(roots + [x[g] for g in hid])
        W = (0,) * (dimension - 4) + v
        U = (0,) * (width - 4) + v
        # Read signs from (1,j) after dividing the transformed form by
        # den[j]^9 and D. At infinity use num[k]^9 instead.
        signs = []
        for i in visible:
            raw = case(w[i]) * sgn(den[i]) * sgn(labels[names[i]]) * leading
            divisor = prod(sgn(value[i] - value[j]) ** mult[j] for j in invisible)
            signs.append(raw * divisor)
        V = minus(U, dot(W, T))
        if h == 0:
            changes = [
                (x[visible[i]], x[visible[i + 1]])
                for i in range(len(signs) - 1)
                if signs[i] != signs[i + 1]
            ]
            left = total(a for a, b in changes)
            right = total(b for a, b in changes)
            s = signs[-1]
            if e == 0:
                E.append(V)
            if e == 1:
                S.extend(
                    scale(sigma, minus(V, dot(W, x[i])))
                    for sigma, i in zip(signs, visible, strict=True)
                )
            if len(changes) == e:
                strict.append(scale(-s, W))
                if e > 0:
                    S.append(scale(s, minus(dot(W, left), V)))
                    S.append(scale(s, minus(V, dot(W, right))))
            elif len(changes) == e - 1:
                S.append(scale(s, minus(V, dot(W, plus(x[visible[0]], right)))))
                S.append(scale(s, minus(V, dot(W, plus(x[visible[-1]], left)))))
            continue
        # Obtain the second elementary sum via a power sum.
        power2 = (0,) * width
        for t in roots:
            power2 = plus(power2, sq(t))
        for g in hid:
            power2 = plus(power2, minus(sq(x[g]), scale(2, pair_product[g])))
        twice = minus(sq(T), power2)
        assert all(t % 2 == 0 for t in twice)
        elem = tuple(t // 2 for t in twice)
        b = abs(h)
        z = scale(sgn(h), minus(W, scale(h, T)))
        P = plus(scale(sgn(h), V), scale(b, minus(sq(T), elem)))
        values = [(-1) ** e] + [sgn(h) * t for t in signs] + [1]
        indices = [k] + visible + [k]
        gaps = [
            (indices[i], indices[i + 1])
            for i in range(len(values) - 1)
            if values[i] != values[i + 1]
        ]
        if not e:
            equal.append(z)
        if e < 2:
            E.append(P)
        if e == 2:
            for i, t in zip(visible, values[1:-1], strict=True):
                S.append(scale(t, plus(P, minus(scale(b, sq(x[i])), dot(z, x[i])))))
        if e != len(gaps) or e == 0:
            continue
        if e >= 2:
            variance = minus(scale(e - 1, sq(z)), scale(2 * e * b, P))
            S.append(variance)
        for side in (0, 1):
            endpoints = [p[side] for p in gaps]
            if k in endpoints:
                continue
            a = [x[i] for i in endpoints]
            diff = minus(z, scale(b, total(a)))
            strict.append(scale((-1) ** side, diff))
            if e >= 2:
                # e2 of the endpoints plus the sum excluding the anchor
                # times the change of the first elementary sum.
                result = P
                for a1, a2 in combinations(a, 2):
                    result = minus(result, scale(b, dot(a1, a2)))
                for y in a[1:] if side else a[:-1]:
                    result = minus(result, dot(y, diff))
                S.append(result)
        if e >= 2:
            for (left, right), (i, j) in combinations(gaps, 2):
                variance = minus(variance, sq(scale(b, minus(x[i], x[right]))))
            S.append(variance)
    S.extend(
        dot(t, u) for t, u in combinations_with_replacement(dict.fromkeys(strict), 2)
    )
    E.extend(dot(t, u) for t in dict.fromkeys(equal) for u in units)
    return list(dict.fromkeys(S)), list(dict.fromkeys(E)), keys, dimension, sq


def check(w, d, k, squares, cert):
    S, E, keys, dim, sq = dense(w, d, k)
    strict, equal, size = simple134.coefficients(w, d, k)
    assert dim == size and len(keys) == len(set(keys))
    for dense_forms, sparse_forms in ((S, strict), (E, equal)):
        for full, sparse in zip(dense_forms, sparse_forms, strict=True):
            assert {key: t for key, t in zip(keys, full, strict=True) if t} == sparse
    assert all(len(u) == dim and all(type(t) == int for t in u) for u in squares)
    weak = [sq(u) for u in squares]
    forms = S + E + weak
    assert [i for i, c in cert] == sorted(set(i for i, c in cert))
    assert gcd(*(c for i, c in cert)) == 1
    count = [0, 0, 0]
    result = (0,) * len(keys)
    for i, c in cert:
        assert type(i) == type(c) == int and 0 <= i < len(forms) and c
        kind = 0 if i < len(S) else 1 if i < len(S) + len(E) else 2
        assert kind == 1 or c > 0
        count[kind] += 1
        result = plus(result, scale(c, forms[i]))
    assert count[0] and not any(result)
    return len(S), len(E), len(weak), len(keys), len(cert)


def run(folder):
    records = json.loads((folder / "simple134.json").read_text("ascii"))
    totals = [0] * 5
    for r, w, d, k, squares, cert in records:
        stats = check(w, d, k, squares, cert)
        totals = [x + y for x, y in zip(totals, stats, strict=True)]
        print(w, k, *stats)
    print(
        "Dense checks",
        len(records),
        "strict, equalities, squares, coefficients, weights",
        *totals,
    )


if __name__ == "__main__":
    run(Path(__file__).resolve().parents[1] / "data")
