"""Additional exact check of (22)-(28) by homogeneous Lagrange interpolation.

Input is the table of choices, not the projection enumerator. Use all ten
value rows and seven trace rows, adjoining one derivative at a time. The
ten value and first six trace rows determine M and T once L is given.
Their evaluation determinants are Vandermonde products Dm, Dt, up to sign.
After clearing D = Dm*Dt in the two remaining rows on L, the two-by-two
determinant is D times the corresponding full minor, up to sign. Remove
its norm exactly. No modular reduction or sampling in k is used.
"""

import limit
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json
from flint import fmpz_mpoly_ctx, fmpz_poly

ctx = fmpz_mpoly_ctx.get(("R", "S", "k"))
R, S, k = ctx.gens()
one = ctx.constant(1)
zero = ctx.constant(0)
relR, relS = R**2 - k**2 - 8, S**2 - 8 * k**2 - 1


def red(f):
    return f % relR % relS


def prod(terms):
    acc = one
    for a in terms:
        acc = red(acc * a)
    return acc


def norm(a):
    b = red(a * a.compose(-R, S, k))
    c = red(b * b.compose(R, -S, k))
    p = fmpz_poly()
    for (i, j, h), coeff in c.terms():
        assert i == j == 0
        p[h] = coeff
    return p


def residual(p):
    assert p
    x = fmpz_poly([0, 1])
    nonzero = x * (1 - x * x) * (x * x + 8) * (8 * x * x + 1)
    while (g := p.gcd(nonzero)).degree() > 0:
        p, rem = divmod(p, g)
        assert not rem
    return p.degree()


def det(P, Q):
    return red(P[0] * Q[1] - P[1] * Q[0])


P = [
    (one, 3 + R),
    (one, 3 - R),
    (one, -3 * k + S),
    (one, -3 * k - S),
    (zero, one),
    (one, zero),
    (one, k - 1),
    (one, -k - 1),
    (one, k + 1),
    (one, 1 - k),
]
dP = [(one, zero) if i == 4 else (zero, one) for i in range(10)]
all10 = tuple(range(10))


@lru_cache(None)
def vand(I):
    return prod(det(P[i], P[j]) for i, j in combinations(I, 2))


@lru_cache(None)
def weights(I, i, deriv):
    """Vandermonde-scaled evaluation or local derivative at P[i]."""
    row = []
    for m, j in enumerate(I):
        J = tuple(h for h in I if h != j)
        b, db = one, zero
        for h in J:
            a = det(P[h], P[i])
            db = red(db * a + b * det(P[h], dP[i]))
            b = red(b * a)
        row.append(red((-1) ** (len(J) - m) * vand(J) * (db if deriv else b)))
    return row


def inputs(rec):
    marks = {tuple(q): (m, n0, n1, p) for q, m, n0, n1, p in rec["marks"]}
    (e,) = [-q[2] for q in marks if q[:2] == (1, 1) and marks[q][0] == 2]
    Q = [(1, 0, 0)] * 2 + [(0, 1, 0)] * 2 + [(1, 1, -e)] * 2
    Q += [(0, 0, 1), (0, 1, e), (1, 0, e), (1, 1, e)]
    assert set(Q) == set(marks) and e in (-1, 1)
    H = []
    for q in dict.fromkeys(Q):
        m, n0, n1, sums = marks[q]
        pairs = [((j // 2), (j + 1) // 2) for j in sums]
        for h, n in enumerate((n0, n1)):
            extra = n - sum(pair.count(h) for pair in pairs)
            assert extra >= 0
            pairs += [(h,)] * extra
        assert len(pairs) == Q.count(q) == m
        H.extend(pairs)
    h = (1 - e) // 2
    assert H[4:6] == [(h, h), (h,)]
    Z = []
    for (x, y), q in zip(P, Q):
        u = red(k * ((1 - k * k) * x * x + y * y - 6 * x * y))
        v = red((1 - k * k) * x * x - y * y - 6 * k * x * y)
        w = 8 * k * x * y
        assert not red((2 * u + w) * (u + w) - k * k * (2 * v + w) * (v + w))
        A = [red(v * (w + u)), red(u * (w + v)), red(-e * u * v)]
        z = A[q.index(1)]
        assert A == [b * z for b in q] and residual(norm(z)) == 0
        Z.append(z)
    return e, H, Z


def dot(row, values):
    return red(sum(a * b for a, b in zip(row, values, strict=True)))


def check(rec):
    e, H, Z = inputs(rec)
    pairs = tuple(i for i in all10 if len(H[i]) == 2)
    assert len(pairs) == 7
    deriv = [i for i in pairs if H[i][0] == H[i][1]]
    I = pairs[:6]
    last = pairs[-1]
    Dm, Dt = vand(all10), vand(I)
    D = red(Dm * Dt)
    nd = norm(D)
    assert residual(nd) == 0
    cols = []
    for c in (0, 1):
        L = [p[c] for p in P]
        T = [red(sum(H[i]) * Z[i] * L[i]) for i in pairs]
        # Values of Dt*T at all ten places and resulting values of Dt*M
        TV = [dot(weights(I, i, False), T[:6]) for i in all10]
        MV = [red(H[i][0] * Z[i] * (TV[i] - Z[i] * L[i] * Dt)) for i in all10]
        col = [red(Dm * (TV[last] - Dt * T[-1]))]
        for i in deriv:
            hz = H[i][0] * Z[i]
            mp = dot(weights(all10, i, True), MV)
            tp = dot(weights(I, i, True), T[:6])
            col.append(red(mp - hz * Dm * tp + hz * hz * D * dP[i][c]))
        cols.append(col)
    rows = list(zip(*cols))
    g = fmpz_poly()
    for row in rows[1:]:
        full, rem = divmod(norm(det(rows[0], row)), nd)
        assert not rem
        g = g.gcd(full)
    assert residual(g) == 0, (rec["profile"], e, H, g.factor())
    return e, 17 + len(deriv)


def main():
    path = Path(__file__).resolve().parents[1] / "data" / "choices149.jsonl"
    choices = [
        obj
        for obj in map(json.loads, path.read_text(encoding="ascii").splitlines())
        if len(obj["center"]) == 2
    ]
    assert len(choices) == 70 and min(len(r["marks"]) for r in choices) == 7
    assert residual(norm(vand(all10))) == 0
    counts = Counter(check(r) for r in choices if len(r["marks"]) == 7)
    assert counts == {(-1, 20): 2, (-1, 21): 4, (1, 19): 1, (1, 20): 1, (1, 21): 4}
    assert sum((n - 17) * m for (e, n), m in counts.items()) == 43
    print("43 norms from 12 choices, with nonvanishing interpolation determinants.")
    print(
        "Interpolation over Q(k,R,S), reduced norm gcds of degree zero:",
        sorted(counts.items()),
    )


if __name__ == "__main__":
    main()
