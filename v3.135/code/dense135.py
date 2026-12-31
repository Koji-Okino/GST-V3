"""Dense check of the double-pole certificates.

Only the final comparison reads build() from the sparse program. The
chart order and signs come from projective test lifts. The inverse of
the reversed invisible product is expanded through degree three. Every
operation in the homogeneous coefficient spaces uses Python integers.
"""

import limit
from fractions import Fraction
from itertools import combinations, combinations_with_replacement as multisets, product
from math import gcd, prod
from pathlib import Path
import json


def sgn(t):
    return (t > 0) - (t < 0)


def rows():
    for a, b, c, d in product(range(-2, 3), repeat=4):
        f = -a - b - c - d
        v = (a, b, c, d, f)
        if abs(f) > 2 or gcd(*v) != 1 or next(q for q in v if q) < 0:
            continue
        blocks = (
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
        values = dict(zip("ABFGHIJKLMNO", blocks, strict=True))
        e = 9 - sum(1 if t in "ABGKM" else 2 for t, q in values.items() if q == 0)
        yield v[:4], values, e


def spaces(count, nh):
    # Ordered bases in weights 1, 2 and 3. The indices 30,40,50 are
    # used only to match the sparse verifier's external monomial names.
    labels = list(range(1, count + 1))
    second = list(range(30, 30 + nh)) + list(range(40, 44))
    keys = {
        1: [(j,) for j in labels],
        2: list(multisets(labels, 2)) + [(j,) for j in second],
        3: list(multisets(labels, 3))
        + list(product(labels, second))
        + [(j,) for j in range(50, 54)],
    }
    widths = {d: len(x) for d, x in keys.items()}
    idx = {k: i for ks in keys.values() for i, k in enumerate(ks)}
    products = {
        d: [[idx[tuple(sorted(k + l))] for l in keys[d]] for k in keys[1]]
        for d in (1, 2)
    }

    class Form:
        __slots__ = ("weight", "vector")

        def __init__(self, d, x):
            self.weight = d
            self.vector = tuple(x)
            assert len(self.vector) == widths[d]

        def __add__(self, y):
            assert self.weight == y.weight
            return Form(self.weight, (a + b for a, b in zip(self.vector, y.vector)))

        def __sub__(self, y):
            assert self.weight == y.weight
            return Form(self.weight, (a - b for a, b in zip(self.vector, y.vector)))

        def __rmul__(self, a):
            assert type(a) is int
            return Form(self.weight, (a * q for q in self.vector))

        def __mul__(self, y):
            if y.weight < self.weight:
                return y * self
            assert self.weight == 1 and y.weight <= 2
            x = [0] * widths[1 + y.weight]
            for c, slots in zip(self.vector, products[y.weight]):
                if c:
                    for i, v in zip(slots, y.vector):
                        x[i] += c * v
            return Form(1 + y.weight, x)

        def primitive(self):
            g = gcd(*self.vector)
            return self if g <= 1 else Form(self.weight, (v // g for v in self.vector))

    def variables(d):
        return [
            Form(d, (int(i == j) for i in range(widths[d]))) for j in range(widths[d])
        ]

    return keys[3], variables(1), variables(2), variables(3)[-4:]


def unique(forms):
    return list({f.vector: f for f in forms}.values())


def dense(w, d):
    letters = w.upper()
    assert letters.count(d) == 1 and d in "FHIJLNO"
    hidden = [c for c in "FHIJLNO" if c not in letters]
    n = len(w) - 1
    k = letters.index(d)
    q = (k + 1) % len(w)
    # Take lifts (1,j), with coordinate X=num/den increasing after
    # each pole. These rational values encode order and signs only.
    num = [sgn(k - q) * (j - q) for j in range(len(w))]
    den = [k - j for j in range(len(w))]
    value = {j: Fraction(num[j], den[j]) for j in range(len(w)) if j != k}
    order = sorted(value, key=value.get)
    assert order[0] == q and value[q] == 0
    case = [1 if c.isupper() else -1 for c in w]
    lead = case[k] * sgn(num[k])
    keys, x1, x2, x3 = spaces(n + len(hidden), len(hidden))
    zero = 0 * x1[0]
    x = dict(zip(order + hidden, [zero] + x1[:-1], strict=True))
    W = x1[-1]
    p = dict(zip(hidden, x2[-len(hidden) - 4 : -4], strict=True))
    gaps = [x[j] - x[i] for i, j in zip(order, order[1:])]
    strict = [list(gaps), [4 * p[c] - x[c] * x[c] for c in hidden], []]
    equal = [[], [], []]

    def put(f, eq=False):
        (equal if eq else strict)[f.weight - 1].append(f.primitive())

    def total(xs):
        return sum(xs, zero)

    contrasts = list(rows())
    assert len(contrasts) == 165
    for v, blocks, e in contrasts:
        b = blocks[d]
        visible = [i for i in order if blocks[letters[i]]]
        invisible = [i for i in order if not blocks[letters[i]]]
        pairs = [c for c in hidden if not blocks[c]]
        assert e + len(invisible) + 2 * len(pairs) + (0 if b else 2) == 9
        assert visible
        signs = []
        for i in visible:
            divisor = prod(sgn(value[i] - value[j]) for j in invisible)
            signs.append(lead * case[i] * sgn(den[i] * blocks[letters[i]]) * divisor)
        if b:
            signs = [(-1) ** e] + [sgn(b) * a for a in signs] + [1]
            visible = [None] + visible + [None]
        intervals = [
            (visible[j], visible[j + 1])
            for j in range(len(signs) - 1)
            if signs[j] * signs[j + 1] < 0
        ]
        g = len(intervals)
        assert g <= e
        if (b and e > 3 and g < e) or (not b and e > 2 and g < e - 1):
            continue

        # (1-s*y+p*y^2)^(-1) acting on a series by the recursion
        # new_i = old_i + s*new_(i-1) - p*new_(i-2).
        I, J, K = zero, 0 * x2[0], 0 * x3[0]
        for j in invisible + pairs:
            s = x[j]
            P = p.get(j, 0 * x2[0])
            I = I + s
            J = J + s * I - P
            K = K + s * J - P * I
        U = sum((a * y for a, y in zip(v, x2[-4:])), 0 * x2[0])
        V = sum((a * y for a, y in zip(v, x3)), 0 * x3[0])
        if not b:
            # With the pole invisible the first two terms are
            # U*X^e + (I*U - V)*X^(e-1).
            lower = I * U - V
            if e == 0:
                put(-1 * lower, True)
            if e == 1:
                for i, a in zip(visible, signs):
                    put(a * (x[i] * U + lower))
            s = signs[-1]
            left = total(x[i] for i, j in intervals)
            right = total(x[j] for i, j in intervals)
            if g == e:
                put(s * U)
                if e > 0:
                    put(-s * (lower + left * U))
                    put(s * (lower + right * U))
            elif g == e - 1:
                put(s * (lower + (right + x[visible[0]]) * U))
                put(s * (lower + (left + x[visible[-1]]) * U))
            continue

        a = abs(b)
        z = a * (W - I)
        P = sgn(b) * U + a * (J - I * W)
        R = sgn(b) * (V - I * U) + a * (J * W - K)
        for degree, coeff in enumerate([z, P, R], 1):
            if degree > e:
                put(coeff, True)
        if e in (2, 3):
            for i, s in zip(visible[1:-1], signs[1:-1]):
                poly = a * (x[i] * x[i]) - z * x[i] + P
                put(s * poly if e == 2 else s * (poly * x[i] - R))
        if g != e or e == 0:
            continue
        if e >= 2:
            spread = (e - 1) * (z * z) - (2 * e * a) * P
            put(spread)
            for (_, i), (j, _) in combinations(intervals, 2):
                distance = a * (x[j] - x[i])
                spread = spread - distance * distance
            put(spread)
        for side in (0, 1):
            labels = [ij[side] for ij in intervals]
            if None in labels:
                continue
            ends = [x[i] for i in labels]
            shift = z - a * total(ends)
            put((-1) ** side * shift)
            if e >= 2:
                residual = P
                for f, y in combinations(ends, 2):
                    residual = residual - a * (f * y)
                for f in ends[:-1] if side == 0 else ends[1:]:
                    residual = residual - f * shift
                put(residual)

    S, Q, D = map(unique, strict)
    L, E, F = map(unique, equal)
    D.extend(f * g for f in S for g in Q)
    D.extend((f * g) * h for f, g, h in multisets(S, 3))
    F.extend(f * g for f in L for g in x2)
    F.extend(f * g for f in E for g in x1)
    return keys, unique(D), unique(F), gaps + [x[order[-1]]], x1


def check(w, d, extra, cert):
    import cubic135

    keys, S, E, gaps, x1 = dense(w, d)
    left, right, other = cubic135.build(w, d, w.upper().index(d))
    assert not other
    for group, sparse in ((S, left), (E, right)):
        for dense_row, sparse_row in zip(group, sparse, strict=True):
            assert {j: a for j, a in zip(keys, dense_row.vector) if a} == sparse_row
    weak = []
    for indices, vector in extra:
        if type(indices) is int:
            indices = [indices]
        assert indices and all(type(j) is int and 1 <= j <= len(gaps) for j in indices)
        assert len(vector) == len(x1) and any(vector)
        assert all(type(c) is int for c in vector)
        mult = sum((gaps[j - 1] for j in indices), 0 * x1[0])
        lin = sum((c * f for c, f in zip(vector, x1)), 0 * x1[0])
        weak.append(mult * (lin * lin))
    forms = S + E + weak
    assert [i for i, c in cert] == sorted(set(i for i, c in cert))
    assert gcd(*(c for i, c in cert)) == 1
    counts = [0, 0, 0]
    residual = [0] * len(keys)
    for i, c in cert:
        assert type(i) is type(c) is int and 0 <= i < len(forms) and c
        group = int(i >= len(S)) + int(i >= len(S) + len(E))
        assert group == 1 or c > 0
        counts[group] += 1
        for j, a in enumerate(forms[i].vector):
            residual[j] += c * a
    assert counts[0] and not any(residual)
    # A unit weight change adds the corresponding dense vector.
    assert all(any(forms[i].vector) for i, c in cert)
    return (len(S), len(E), len(weak), len(keys), *counts)


def run(path):
    data = json.loads(path.read_text("utf-8"))
    stats = []
    for seed, w, d, extra, cert in data:
        values = check(w, d, extra, cert)
        stats.append(values)
        print(seed, w, d, *values, flush=True)
    print("Double-pole certificates", len(stats))
    print("Rows S E extra, dense coefficients, weights S E extra")
    print(*map(sum, zip(*stats)))


if __name__ == "__main__":
    run(Path(__file__).resolve().parents[1] / "data" / "cubic135.json")
