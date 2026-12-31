"""Eight- and nine-mark choices from v3.149. All identities are over characteristic zero."""

import limit
from collections import Counter
from pathlib import Path
import json
import itertools
from flint import fmpz_mpoly_ctx
from flint import fmpz_poly as Z
import sympy as s

k, t = s.symbols("k t")
one, zero = Z([1]), Z()
words = {
    1: ["11", "0", "11", "0", "11", "00"],
    2: ["01", "00", "11", "00", "0", "0"],
    3: ["1", "0", "1", "00", "11", "00"],
}
signs = {1: [1, -1, 1, -1, 1, -1], 2: [-1, -2, 1, -1, -1, -2]}
signs[3] = signs[1]


def check_table():
    path = Path(__file__).resolve().parents[1] / "data" / "choices149.jsonl"
    rows = [
        r
        for r in map(json.loads, path.read_text().splitlines())
        if len(r["center"]) == 2 and r["result"] == "open"
    ]
    keys = lambda R: {(r["profile"], tuple(r["center"])) for r in R}
    assert Counter(len(r["marks"]) for r in rows) == {8: 4, 9: 47, 10: 7}
    assert (
        len(keys(rows)) == 54
        and len(keys([r for r in rows if len(r["marks"]) > 8])) == 50
    )
    cases = sorted(
        (r for r in rows if len(r["marks"]) == 8), key=lambda r: r["profile"]
    )
    assert [(r["profile"], r["center"], r["reflection"]) for r in cases] == [
        ("210000221221221", [4, 5], False),
        ("210001122232101", [4, 5], True),
        ("220000122121212", [3, 5], False),
        ("221100112101222", [2, 5], False),
    ]
    for i, r in enumerate(cases, 1):
        if i < 4:
            H = {
                (1, 0, 0): ["01", "01"],
                (0, 1, 0): [["01", "1"], ["11", "1"], ["01", "01"]][i - 1],
            }
            for (x, y), u, h in zip(
                [(0, 1)] * 2 + [(1, 0)] * 2 + [(1, 1)] * 2,
                signs[i],
                words[i],
                strict=True,
            ):
                H[x, y, u] = [h]
        else:
            H = {
                (0, 0, 1): ["11"],
                (0, 1, 0): ["01"],
                (0, 1, 1): ["1"],
                (1, 0, -1): ["00"],
                (1, 1, 0): ["01"],
                (1, 1, 1): ["11"],
                (0, 1, -1): ["00"],
                (1, 0, 0): ["01", "01"],
            }
        assert len(H) == len(r["marks"])
        for (x, y, w), m, u, v, pairs in r["marks"]:
            hs = H.pop((x, y, w - y if i == 2 else w))
            assert (
                len(hs) == m
                and "".join(hs).count("0") == u
                and "".join(hs).count("1") == v
            )
            assert sorted(sum(map(int, h)) for h in hs if len(h) == 2) == pairs
        assert not H


def z(p):
    return Z([int(v) for v in reversed(s.Poly(p, k, domain=s.ZZ).all_coeffs())])


def q(p):
    a, b = s.fraction(s.cancel(p))
    return z(a), z(b)


def coeffs(g, n):
    return [z(g.coeff(t, i)) for i in range(n + 1)]


def evaluate(h, a, b):
    return sum(u * a**i * b ** (4 - i) for i, u in enumerate(coeffs(h, 4)))


def setup(r):
    if r == 2:
        c = k * (k + 1) / (k * k - 3)
        d = 1 + (k + 1) / (k * k - 3)
        D = (k + 3) * (k * k - 3) ** 2
        forbidden = k * (k - 1) * (k + 1) * (k + 2) * (k + 3) * (k * k - 3)
    else:
        d = k
        c = k * k - k + 1
        D = (k - 1) ** 3
        forbidden = k * (k - 1) * (k + 1) * c
    f = s.cancel(c * d / (c + d - 1))
    Q = (t - c) * (t - d)
    if r == 2:
        A = -Q - t * (t - 1)
        B = -t + 2 * c * (t - d) * (t - 1) / ((c - d) * (c - 1))
    else:
        A = -t * t + (2 - c - d) * t + c * d
        B = t - 2 * d * (t - c) * (t - 1) / ((d - c) * (d - 1))
        assert s.cancel((4 * B + A).subs(k, -1)) == 0
    A, B, X, Y, Z1 = [s.cancel(g * D) for g in [A, B, A * t, B * Q, A * B]]
    pts = [(zero, one), (one, zero), q(c), q(d), (one, one), q(f)]
    for i, (a, b) in enumerate(pts):
        x, y, w = [evaluate(h, a, b) for h in [X, Y, Z1]]
        u = y if i <= 1 else x
        assert u and w == signs[r][i] * u
        if i < 2:
            assert not x
        if i in (2, 3):
            assert not y
        if i > 3:
            assert x == y
    return pts, X, Y, coeffs(A, 2), coeffs(B, 2), z(forbidden)


def conv(p, q):
    a = [zero] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            a[i + j] += x * y
    return a


def mat(r):
    pts, X, Y, A, B, no = setup(r)
    cols = [(i, j, n) for i, n in enumerate((9, 5, 1)) for j in range(n + 1)]
    out = []

    def cong(F, u, kind):
        # M, T-uL, M-uT+u^2 L, respectively. Each remainder has two entries.
        Yc = coeffs(u, 4)
        rows = [[], []]
        m = (
            [[one], [], []]
            if kind == 0
            else (
                [[], [one], [-g for g in Yc]]
                if kind == 1
                else [[one], [-g for g in Yc], conv(Yc, Yc)]
            )
        )
        for i, j, n in cols:
            h = 9 if kind != 1 else 5
            a = [zero] * j + m[i]
            a += [zero] * (h + 1 - len(a))
            for v in range(h, 1, -1):
                b = a.pop()
                a = [g * F[2] for g in a]
                a[-1] -= b * F[1]
                a[-2] -= b * F[0]
            rows[0].append(a[0])
            rows[1].append(a[1])
        out.extend(rows)

    for h in [0, 1]:
        cong(B, X, h)
    if r == 3:
        for h in [0, 1]:
            cong(A, Y, h)
    else:
        cong(A, Y, 2)
    for i, ((a, b), W) in enumerate(zip(pts, words[r], strict=True)):
        v = evaluate(Y if i < 2 else X, a, b)
        h = int(W[0])
        V = [one, -h * v, h * h * v * v]
        out.append([V[g] * a**j * b ** (n - j) for g, j, n in cols])
        if len(W) == 2:
            J = [zero, one, -sum(map(int, W)) * v]
            out.append([J[g] * a**j * b ** (n - j) for g, j, n in cols])
            if W[0] == W[1]:
                dep = lambda j, n: (
                    (j * a ** (j - 1) * b ** (n - j) if j else zero)
                    if b
                    else (one if j == n - 1 else zero)
                )
                out.append([V[g] * dep(j, n) for g, j, n in cols])
    return out, no


def div(a, b):
    q, w = divmod(a, b)
    assert not w
    return q


def minors(M):
    """Bareiss elimination on the first 17 columns, in order."""
    prev = one
    for i in range(17):
        k = next(j for j, row in enumerate(M) if row[i])
        p = M.pop(k)
        M = [
            [zero] * (i + 1)
            + [div(row[j] * p[i] - row[i] * p[j], prev) for j in range(i + 1, 18)]
            for row in M
        ]
        prev = p[i]
    return [m[-1] for m in M]


def fourth():
    c, d = s.symbols("c d")
    fac = s.factor

    def ev(g, r):
        return fac(g.subs(t, r))

    K = (1 + c + c / d - d) / 2
    a = c / K
    b = 1 + c - K
    p = t * (t - b)
    q = K * t - c
    x = t * (t - 1) * (t - d)
    assert fac(ev(p + q, d)) == fac(ev(p - q, 1)) == fac(ev(p - q, c)) == 0
    A = 0
    for i, j, h, v in [(a, b, c, -p), (b, c, a, q), (c, a, b, q)]:
        A += ev(x / v, i) * (t - j) * (t - h) / ((i - j) * (i - h))
    A = fac(A)
    F = t * (t - d) * (t - a) * A
    l0 = fac(ev(-F / x, b) - b)
    l0p = fac(ev(-F / x, c) - c)
    assert fac(l0 - l0p - (c - d) * (d + 1) * (2 * c - d + 1) / (2 * d * K)) == 0
    a, b, c, A, p, q, L = [
        fac(h.subs(c, (d - 1) / 2)) for h in (a, b, c, A, p, q, t + l0)
    ]
    z = A * p
    y = A * q
    T = fac(L * (x + y + z) + t * (t - d) * (t - a) * A)
    R = t * (t - b) * (t - a) ** 2 * (t - d) ** 2 * A

    def cg(f, n):
        u, v = s.fraction(s.together(f))
        assert not v.has(t)
        return fac(u.expand().coeff(t, n) / v)

    W1 = fac(cg(z, 4) ** 2 / cg(R, 8))
    W0 = fac(
        (cg(z, 4) * cg(T, 4) - cg(z, 4) ** 2 * cg(L, 0) - cg(R, 7) * W1) / cg(R, 8)
    )
    M = R * (W1 * t + W0)
    h = d * d - 12 * d - 1
    j = 7 * d**4 - 30 * d**3 - 20 * d**2 + 102 * d + 5
    assert fac(ev(M - x * x * L, c) - (d - 3) * (d - 1) * (d + 1) ** 3 * h / 64) == 0
    assert (
        fac(ev(M.diff(t) - x * T.diff(t) + x * x * L.diff(t), c) - (d + 1) * j / 16)
        == 0
    )
    assert s.gcd(h, j) == 1
    print(
        "Case 4: trace identity, interpolation at infinity and coprime residual factors."
    )


def eight_marks():
    check_table()
    for r in (1, 2, 3):
        M, no = mat(r)
        count = len(M)
        h = zero
        for y in minors(M):
            h = h.gcd(y)
        assert (count, h.degree()) == [(20, 164), (19, 342), (20, 180)][r - 1]
        print("Case", r, "rows", count, "gcd degree", h.degree())
        while (g := h.gcd(no)).degree() > 0:
            h = div(h, g)
        assert h.degree() == 0
    fourth()
    print("Eight marks: 4/4 excluded. Pair choices 58 to 54 and centers 54 to 50.")


# Nine-mark cases I, II, III and IV.
k, t, a, r = s.symbols("k t a r")
ctx = fmpz_mpoly_ctx.get(("a", "r"), ordering="deglex")
P = [
    (0, 0, 1),
    (0, 1, 0),
    (0, 1, 1),
    (1, 0, -1),
    (1, 1, 0),
    (1, 1, 1),
    (0, 1, -1),
    (1, 1, -1),
]
Q = [
    (0, 1, 0),
    (0, 1, 1),
    (0, 1, -1),
    (1, 0, 1),
    (1, 0, -1),
    (1, 1, 0),
    (1, 1, 1),
    (1, 1, -1),
]
labels = {
    1: P,
    2: P[:3] + [(1, 0, 2)] + P[4:7] + [(1, 1, 2)],
    3: Q,
    4: Q[:3] + [(1, 0, -1), (1, 0, -2), (1, 1, 0), (1, 1, -1), (1, 1, -2)],
}


def choices():
    path = Path(__file__).resolve().parents[1] / "data" / "choices149.jsonl"
    for obj in map(json.loads, path.read_text().splitlines()):
        if len(obj["center"]) != 2 or len(obj["marks"]) != 9:
            continue
        assert obj["result"] == "open"
        (mark,) = [p for p, m, *_ in obj["marks"] if m == 2]
        i = 1 + int(bool(mark[2])) + 2 * int(obj["marks"][0][0] != [0, 0, 1])
        E = -1 if i == 1 and [*mark[:2], -1] not in [p for p, *_ in obj["marks"]] else 1
        H = {}
        for (x, y, z), m, j, h, p in obj["marks"]:
            if not mark[0]:
                x, y = y, x
            elif mark[1]:
                y = x - y
            if i == 1:
                z = E * z
            if i == 2:
                z = z + x
            if i == 4:
                z = mark[2] * z - x
            d = x or y or z
            assert abs(d) == 1
            L = [("00", "01", "11")[v] for v in p]
            L += ["0"] * (j - sum(v.count("0") for v in L))
            L += ["1"] * (h - sum(v.count("1") for v in L))
            assert len(L) == m
            H[x * d, y * d, z * d] = (L, d)
        assert set(H) == set(labels[i] + [(1, 0, 0)])
        assert H[1, 0, 0][1] == 1
        yield i, [H[p][0][0] for p in labels[i]], H[1, 0, 0][0], [
            H[p][1] for p in labels[i]
        ]


def ev(g, b):
    return s.factor(g.subs(t, b))


def axial(i):
    c, d = s.symbols("c d")
    K = (1 + c + c / d - d) / 2
    u = c / K
    b = 1 + c - K
    p = t * (t - b)
    q = K * t - c
    x = t * (t - 1) * (t - d)
    A = 0
    for pt, j, h, v in [(u, b, c, -p if i == 1 else p / 2), (b, c, u, q), (c, u, b, q)]:
        A += ev(x / v, pt) * (t - j) * (t - h) / ((pt - j) * (pt - h))
    A = s.factor(A)
    if i == 1:
        e = -c / d
        assert (
            s.factor(
                ev(x - A * q, e)
                - 2 * c * (c + d) * (c * d - 2 * c - d) / (d * (c - d) ** 2)
            )
            == 0
        )
        sub = {c: k / (k - 2), d: k}
    else:
        rem = s.cancel((x - A * q) / (t - b) / (t - c))
        assert s.degree(s.fraction(rem)[0], t) == 1
        (e,) = s.solve(rem, t)
        J = (
            5 * c**2 * d**2
            + 4 * c**2 * d
            - c**2
            - 6 * c * d**3
            + 2 * c * d**2
            + d**4
            - 2 * d**3
            + d**2
        )
        assert s.factor(e - 4 * c * d**2 * (2 * c - d) / J) == 0
        assert (
            s.factor(
                ev(p - 2 * q, e) * J**2
                + 2
                * c
                * (c - d)
                * (c + d)
                * (d - 1) ** 2
                * (d + 1)
                * (5 * c * c * d - c * c - c * d * d + d * d)
            )
            == 0
        )
        C = (1 - k * k) / (k * (5 - k))
        sub = {c: C, d: k * C}
    return (
        [s.factor(g.subs(sub)) for g in (A, x, p, q)],
        [None, 0, 1] + [s.factor(g.subs(sub)) for g in (u, b, c, d, e)],
        None,
    )


def grid(i, branch):
    h = s.Symbol("h")
    b = 2 + a * h - a - h
    e = a * h / (a + h - b)
    p = t * (t - b)
    q = -(t - a) * (t - h)
    c = a * h / 2 if i == 3 else r
    R = (t - b) * (t - e) * (t - c)

    def build(W):
        x = (
            t
            * (t - 1)
            * (
                ev(W * R / (t * (t - 1)), a) * (t - h) / (a - h)
                + ev(W * R / (t * (t - 1)), h) * (t - a) / (h - a)
            )
        )
        return x, s.cancel((x - W * R) / q)

    x, A = build(s.Integer(1))
    y, B = build(t)
    if i == 3:
        v1, v2 = ev(x - A * p, a), ev(y - B * p, a)
        w1, w2 = ev(x + A * p, h), ev(y + B * p, h)
        g = (
            2 * a * a * h * h
            - 3 * a * a * h
            - a * h * h
            - 8 * a * h
            + 12 * a
            - 4 * h * h
            + 20 * h
            - 16
        )
        det = (
            a
            * a
            * h
            * h
            * (a - 2)
            * (a - 1) ** 2
            * (h - 2)
            * (h - 1) ** 2
            * (a * h - 4 * h + 4)
            * g
            / (4 * (a * h - 2 * a - 2 * h + 2) ** 2)
        )
        assert s.factor(v1 * w2 - v2 * w1 - det) == 0
        L1 = (h - 1) * (a * h + 2 * h - 8)
        L2 = 3 * a * h**2 - 4 * a * h - 8 * h + 8
        assert s.factor(v1 * L2 - v2 * L1) == 0
        assert s.factor(s.discriminant(g, a)) == 3 * (h - 2) ** 2 * (
            11 * h * h - 20 * h + 12
        )
        sub = (
            {a: 4 - 4 / k, h: k}
            if branch == 1
            else {
                a: 4 * (k + 6) * (k + 9) / (3 * (k + 5) * (k + 7)),
                h: -12 * (k + 5) / (k * k - 33),
            }
        )
        assert s.factor(det.subs(sub)) == 0
        pts = [0, 1, None, a, h, b, c, e]
        G = None
    else:
        H = r * (r - 3 * a + 2) / ((3 - a) * r - 2 * a)
        sub = {h: H}
        assert s.factor(ev(p + 2 * q, r).subs(sub)) == 0
        v1, v2, w1, w2 = [
            s.factor(g.subs(sub))
            for g in (
                ev(x + A * p, a),
                ev(y + B * p, a),
                ev(2 * x + A * p, h),
                ev(2 * y + B * p, h),
            )
        ]
        L1 = r * (-2 * a * r + 5 * a + r * r - 2 * r - 2)
        L2 = (r - 2 * a) * (a * r - 4 * a + r * r - 2 * r + 4)
        assert s.factor(v1 * L2 - v2 * L1) == 0
        J = a * r + 2 * a - 3 * r
        K = -a * a * r + 4 * a * a + a * r * r - 4 * a - 2 * r * r + 2 * r
        f = (
            -a
            * a
            * r
            * r
            * (r - 2 * a) ** 2
            * (r - a)
            * (a - 2)
            * (a - 1) ** 2
            * (r - 4)
            * (r - 1) ** 2
            * (r - 3 * a + 2)
        )
        G = s.cancel((v1 * w2 - v2 * w1) * J**5 * K**2 / f)
        assert s.Poly(G, a, r, domain=s.ZZ).degree_list() == (5, 6)
        pts = [0, 1, None, a, h, b, e, r]
    x, A = (s.factor(f.subs(sub)) for f in (x * L2 - y * L1, A * L2 - B * L1))
    return (
        (A, x, s.factor(p.subs(sub)), s.factor(q.subs(sub))),
        [s.cancel(n.subs(sub)) if hasattr(n, "subs") else n for n in pts],
        G,
    )


def parameters(i, branch):
    (A, x, p, q), pts, G = axial(i) if i <= 2 else grid(i, branch)

    def poly(f):
        if i == 4:
            return ctx.from_dict(
                {m: int(v) for m, v in s.Poly(f, a, r, domain=s.ZZ).terms()}
            )
        return Z([int(v) for v in reversed(s.Poly(f, k, domain=s.ZZ).all_coeffs())])

    D = s.lcm([s.denom(s.cancel(g)) for g in (A, x, A * q, A * p)])

    def cf(f, n):
        f = s.cancel(f * D)
        return [poly(f.coeff(t, j)) for j in range(n + 1)]

    F, X, Y, W = cf(A, 2), cf(x, 4), cf(A * q, 4), cf(A * p, 4)
    if G is not None:
        G = poly(G)
    pts = [
        (poly(1), poly(0)) if f is None else tuple(map(poly, s.fraction(s.cancel(f))))
        for f in pts
    ]
    no = poly(D) * F[2]
    U = []
    for j, (l, m) in enumerate(pts):
        val = lambda g: sum(w * l**s0 * m ** (4 - s0) for s0, w in enumerate(g))
        x, y, z = [val(g) for g in (X, Y, W)]
        u = x or y or z
        for w, h in zip((x, y, z), labels[i][j]):
            diff = w - u * h
            assert not (diff % G if G is not None else diff)
        U.append(u)
        no *= u
        for n, v in pts[:j]:
            no *= n * m - l * v
    assert no
    return pts, U, X, F, no, G


def nine_conv(p, q):
    zero = p[0] - p[0]
    a = [zero] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            a[i + j] += x * y
    return a


def nine_mat(E, H, S, params):
    pts, U, X, F, no, G = params
    zero, one = no**0 - no**0, no**0
    out = []
    cols = [(i, j, n) for i, n in enumerate((9, 5, 1)) for j in range(n + 1)]
    for i, ((a, b), W) in enumerate(zip(pts, H)):
        v = U[i] * E[i]
        h = int(W[0])
        V = [one, -h * v, h * h * v * v]
        out.append([V[g] * a**j * b ** (n - j) for g, j, n in cols])
        if len(W) == 2:
            J = [zero, one, -sum(map(int, W)) * v]
            out.append([J[g] * a**j * b ** (n - j) for g, j, n in cols])
            if W[0] == W[1]:
                out.append(
                    [
                        (
                            V[g] * (j * a ** (j - 1) * b ** (n - j) if j else zero)
                            if b
                            else V[g] * (n - j) if j == n - 1 else zero
                        )
                        for g, j, n in cols
                    ]
                )

    def cong(kind):
        rows = [[], []]
        m = (
            [[one], [], []]
            if kind == 0
            else (
                [[], [one], [-g if kind == 1 else zero for g in X]]
                if kind in (1, 3)
                else [[one], [-g for g in X], nine_conv(X, X)]
            )
        )
        for i, j, n in cols:
            h = 5 if kind in (1, 3) else 9
            a = [zero] * j + m[i]
            a += [zero] * (h + 1 - len(a))
            for v in range(h, 1, -1):
                b = a.pop()
                a = [g * F[2] for g in a]
                a[-1] -= b * F[1]
                a[-2] -= b * F[0]
            rows[0].append(a[0])
            rows[1].append(a[1])
        return rows

    # Kinds 0,1,2,3 give M, T-xL, N_x and T.
    full, part = {
        ("01", "01"): ([0, 1], []),
        ("01", "11"): ([2], [1]),
        ("01", "1"): ([2], [1]),
        ("01", "0"): ([0], [1]),
        ("0", "1"): ([], [0]),
        ("00", "1"): ([], [0, 2]),
        ("00", "0"): ([0], [3]),
        ("0", "0"): ([0], []),
        ("1", "1"): ([2], []),
        ("11", "1"): ([2], []),
    }[tuple(S)]
    return out + sum((cong(j) for j in full + part), []), len(part)


def univar(M, count, params):
    F, no = params[3:5]
    one = Z([1])
    prev = one
    for i in range(17):
        j = next(j for j, row in enumerate(M[: len(M) - 2 * count]) if row[i])
        p = M.pop(j)

        def div(x, y):
            u, v = divmod(x, y)
            assert not v
            return u

        M = [
            [Z()] * (i + 1)
            + [div(row[j] * p[i] - row[i] * p[j], prev) for j in range(i + 1, 18)]
            for row in M
        ]
        prev = p[i]
    yy = [m[-1] for m in M]
    for j in range(count):
        b = yy.pop()
        a = yy.pop()
        yy.insert(0, F[2] * a * a - F[1] * a * b + F[0] * b * b)
    g = Z()
    for v in yy:
        g = g.gcd(v)
    assert g
    while (h := g.gcd(no)).degree() > 0:
        g = div(g, h)
    if g.degree() > 0:
        for f, e in g.factor()[1]:
            assert f == Z([4, -5, 2]) and e <= 2
    return g.degree()


def strip(v, no):
    assert no
    while v and not (g := v.gcd(no)).is_constant():
        v = v / g
    return v


def clean(row, no):
    if not any(row):
        return row
    g = next(x for x in row if x)
    for x in row:
        if x:
            g = g.gcd(x)
    while not (d := g.gcd(no)).is_constant():
        row = [x / d for x in row]
        g = g / d
    return row


def specialize(f, p, q):
    n = f.degrees()[1]
    ans = Z()
    for (i, j), c in f.terms():
        ans[i] += c * p**j * q ** (n - j)
    return ans


def bivar(M, count, params):
    no, G = params[4:]
    assert count == 0
    M = [clean(row, no) for row in M]
    for i in range(16):
        candidates = [
            (row[i].total_degree(), j)
            for j, row in enumerate(M[:-2])
            if row[i] and strip(row[i], no).is_constant()
        ]
        p = M.pop(min(candidates)[1])
        M = [
            clean([p[i] * u - m[i] * v for u, v in zip(m, p)], no) if m[i] else m
            for m in M
        ]
    g = ctx.constant(0)
    V = []
    for m, n in itertools.combinations(M, 2):
        v = strip(m[16] * n[17] - m[17] * n[16], no)
        if v:
            V.append(v)
            g = g.gcd(G.resultant(v, 0))
    assert g and not g.degrees()[0]
    for f, e in g.factor()[1]:
        h = Z([int(f.to_dict().get((0, j), 0)) for j in range(f.degrees()[1] + 1)])
        if h.degree() == 2:
            assert h[1] ** 2 < 4 * h[0] * h[2]
            continue
        assert h.degree() == 1
        p, q = -int(h[0]), int(h[1])
        if p in [0, q, 4 * q]:
            continue
        assert (p, q) in [(2, 1), (3, 1), (-2, 1), (4, 3)]
        u = specialize(G, p, q)
        for v in V:
            u = u.gcd(specialize(v, p, q))
        n = specialize(no, p, q)
        assert n and u
        while (d := u.gcd(n)).degree() > 0:
            u = u // d
        assert u.degree() == 0
    return g.degrees()[1]


def nine_marks():
    data = list(choices())
    assert Counter(i for i, *_ in data) == {1: 33, 2: 1, 3: 8, 4: 5}
    for i, branch in [(1, 1), (2, 1), (3, 1), (3, 2), (4, 1)]:
        params = parameters(i, branch)
        test = bivar if i == 4 else univar
        degrees = [
            test(*nine_mat(E, H, S, params), params) for j, H, S, E in data if i == j
        ]
        print("Nine marks:", i, branch, "gcd degrees", sorted(Counter(degrees).items()))
    print("Nine marks: 47/47 excluded, leaving seven ten-mark choices.")


def main():
    eight_marks()
    nine_marks()


if __name__ == "__main__":
    main()
