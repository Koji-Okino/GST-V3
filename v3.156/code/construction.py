"""Direct construction from the three printed coefficient rows."""

import limit
from pathlib import Path
from functools import reduce
from itertools import combinations
import sympy as S
from sympy.polys.rings import ring

X = S.Symbol("X")
base = Path(__file__).resolve().parents[1]
labels = list("12345") + ["".join(i) for i in combinations("12345", 2)]


def parameters():
    lines = (base / "data/coefficients.txt").read_text().splitlines()
    rows = [list(map(int, line.split(","))) for line in lines]
    assert list(map(len, rows)) == [17, 9, 9]
    return [S.Poly.from_list(row, X, domain=S.ZZ) for row in rows]


def value(poly, root):
    return reduce(lambda v, a: v * root + int(a), poly.all_coeffs(), root * 0)


def common(fs):
    return reduce(lambda a, b: a.gcd(b), fs).monic()


def signs_in(m, discs, l, r):
    lo, hi = S.Rational(l, 100), S.Rational(r, 100)
    assert m.count_roots(lo, hi) == 1 and m.eval(lo) * m.eval(hi) < 0
    lo, hi = m.refine_root(lo, hi, eps=S.Rational(1, 10**48))
    out = ""
    for disc in discs:
        a = b = S.Integer(0)
        for coef in disc.to_list():
            c = S.QQ.to_sympy(coef)
            row = (a * lo, b * lo, a * hi, b * hi)
            a, b = min(row) + c, max(row) + c
        assert a * b > 0
        out += "+" if a > 0 else "-"
    return out


def verify(word, F, factors, infinity, m, order, intervals):
    assert len(F) == 5 and any(not f for f in F) and common(F).degree() == 0
    assert set(factors) | {infinity} == {l for l, w in zip(labels, word) if int(w)}
    assert word[labels.index(infinity)] == "1"
    for name, g in factors.items():
        assert g.degree() == int(word[labels.index(name)])
        for i, j in combinations(range(5), 2):
            df = F[i] - F[j]
            if (str(i + 1) in name) == (str(j + 1) in name):
                assert not df % g
            else:
                assert df.gcd(g).degree() == 0
    assert [i + 1 for i, f in enumerate(F) if f.degree() == 9] == list(
        map(int, infinity)
    )
    assert len({f.LC for f in F if f.degree() == 9}) == 1
    V = [(a - b) * (b - c) * (c - a) for a, b, c in combinations(F, 3)]
    assert len(V) == 10 and all(V) and max(a.degree() for a in V) == 26
    G = common(V)
    assert G.degree() == 17 and G == S.prod(factors.values()).monic()
    assert G.gcd(G.diff(G.ring.gens[0])).degree() == 0
    print(word, "primitive, 10 nonzero products, max 26, squarefree gcd 17 + 1")
    bits = [l for l, w in zip(labels, word) if int(w) >= 2]
    assert sorted(order) == sorted(bits)
    assert m.count_roots(-S.oo, S.oo) == len(intervals) and m.is_irreducible
    print("discriminant order", order, "bits", bits)
    discs = [factors[j].discriminant() for j in order]
    for l, r, expect, mask in intervals:
        sig = signs_in(m, discs, l, r)
        assert sig == expect
        assert mask == sum(
            1 << bits.index(label) for s, label in zip(sig, order) if s == "-"
        )
        print(
            "interval /100",
            l,
            r,
            "signs",
            sig,
            "mask",
            mask,
            "rho",
            18 - 2 * mask.bit_count(),
        )


def sixteen():
    m, n, l = parameters()
    seq = m.sturm()
    assert len(seq) == 17 and m.primitive()[0] == 1
    endpoints = (
        [-S.oo]
        + [S.Rational(i, 100) for i in (63, 64, 186, 187, 207, 208, 465, 466)]
        + [S.oo]
    )
    changes = []
    for t in endpoints:
        signs = [
            (
                S.sign(g.LC()) * S.sign(t) ** g.degree()
                if t.is_infinite
                else S.sign(g.eval(t))
            )
            for g in seq
        ]
        assert 0 not in signs
        changes.append(sum(a != b for a, b in zip(signs, signs[1:])))
    assert changes == [10, 10, 9, 9, 8, 8, 7, 7, 6, 6]
    print("Sturm variations", changes)
    K = S.QQ.alg_field_from_poly(m, alias="x")
    x = K.unit
    V, s = ring("s", K)
    w = value(n, x) / value(l, x)
    k = (x / w - x + 2) / 3
    h = k * x * w
    assert w and k and h and x != K.one
    P, Q, d, f = s + x, s, s + 1, s + w
    J = s + x + 1 - 3 * k
    N = -3 * s - x / k
    R = d**2 - P * k
    a = -(J * Q * d + P * R).exquo(V(4))
    c = -(d * N + P**2).exquo(V(4))
    L = d * P**2 + (P * (2 * k) - d**2) * N
    T = L.exquo(4 * f)
    A, C = a * P, c * R
    B = A + d * T * h
    b = B.exquo(Q)
    assert C == A + f * d * T and not (A + B) % f
    X1, Y, Z = C * (A + B), B * (A + C), A * (B + C)
    H = -4 * a * b * c * d
    assert H - J * Y == b * P * R * T * f
    assert (X1 - Z) * (X1 + Z - Y) * h == f * (Y - Z) * (Y + Z - X1)
    assert J and (X1 - Z) * (X1 + Z - Y)
    factors = {
        "1": T,
        "2": J,
        "12": d,
        "13": P,
        "14": R,
        "15": Q,
        "25": f,
        "34": b,
        "35": c,
        "45": a,
    }
    verify(
        "210001121011323",
        [V.zero, H, J * Z, J * X1, J * Y],
        factors,
        "24",
        m,
        ["45", "34", "35", "14", "1"],
        [
            (63, 64, "-++--", 19),
            (186, 187, "+++++", 0),
            (207, 208, "+-+++", 4),
            (465, 466, "+-+++", 4),
        ],
    )


def three():
    m = S.Poly(X**3 - X**2 - X + 3, X)
    assert m.discriminant() == -172
    K = S.QQ.alg_field_from_poly(m, alias="u")
    u = K.unit
    V, t = ring("t", K)
    z = (u**2 - 2 * u + 3) / 2
    L = 3 * t - u**2
    c = t - u
    p = c**2 - t * L
    q = t - z
    J = (t - 1).exquo(V(2))
    w = -K.one / 2 * (1 - z / u**2)
    r = -J * L - p * (t.exquo(V(2)) + w)
    a = (r - t * J * q).exquo(c)
    b = (-2 * t * r - (t - 1) * J * p).exquo(c)
    D = (J * p * q + r * L).exquo(c)
    A, B, C = a * p, b * q, c * r
    assert B - A == D and C - A == t * D
    X1, Y, Z = C * (A + B), B * (A + C), A * (B + C)
    H = a * b * c * D
    assert (X1 - Z) * (X1 + Z - Y) == t * (Y - Z) * (Y + Z - X1)
    factors = {
        "1": J,
        "14": D,
        "15": t,
        "23": b,
        "24": p,
        "25": c,
        "34": r,
        "35": a,
        "45": q,
    }
    verify(
        "100000131321321",
        [H, J * Z, J * X1, V.zero, J * Y],
        factors,
        "13",
        m,
        ["35", "24", "23", "14", "34"],
        [(-200, -100, "++++-", 8)],
    )


if __name__ == "__main__":
    sixteen()
    three()
