"""Six marks at a singleton center. The variable w is integral quadratic over u,v."""

import limit
from pathlib import Path
from itertools import permutations
from collections import Counter
import json

ls = [
    x
    for x in map(
        json.loads,
        (Path(__file__).resolve().parents[1] / "data" / "choices149.jsonl")
        .read_text("utf-8")
        .splitlines(),
    )
    if x["result"] == "open" and len(x["center"]) == 1
]


def canon(rec):
    keys = []
    for pi in permutations(range(4)):
        d = {}
        for q, m, n0, n1, p in rec["marks"]:
            X, Y, Z, T = [(q + [0])[i] for i in pi]
            n = 4 * X + 2 * Y + Z
            if T:
                n, n0, n1, p = 7 - n, n1, n0, [2 - j for j in p]
            vals = (
                [["00", "01", "11"][j] for j in p]
                + ["0"] * (n0 - sum(2 - j for j in p))
                + ["1"] * (n1 - sum(p))
            )
            assert len(vals) == m
            d[n] = tuple(sorted(vals))
        if 7 not in d:
            keys.append(tuple(d[i] for i in (4, 2, 1, 3, 5, 6)))
    return min(keys)


c = Counter(map(canon, ls))


def e(q):
    return sum(x in ("00", "11") for x in sum(q, ()))


from itertools import combinations
from flint import fmpz_mpoly_ctx
from functools import reduce, lru_cache

ctx = fmpz_mpoly_ctx.get(("w", "u", "v"))
w, u, v = ctx.gens()
O = ctx.constant(0)
I = O + 1
D = u - v
A = u * v * (2 - u - v)
B = (u - 1) * (u + v) * (v - 1)
H = D - A + B
W = w * w - H * w - A * D
zsimple = [-2 * (A * D) ** 2, -2 * (B * D) ** 2, -2 * I]
roots = [(D * u, -v * (2 - u - v)), (D * v, u * (2 - u - v)), (w, H - w)]
cases = sorted(c, key=lambda q: (e(q), q))


def turn(q):
    def rating(a):
        if a == ("01", "01"):
            return 0
        if "01" in a and any(len(x) == 1 for x in a):
            return 1
        return 2 if "01" in a else 3

    J = sorted(range(3), key=lambda i: rating(q[i + 3]), reverse=True)
    return tuple(q[i] for i in J) + tuple(q[i + 3] for i in J)


def gcd(a, b):
    return a.gcd(b)


def exact(x, y):
    a, b = divmod(x, y)
    assert not b
    return a


def strip(f):
    if not f:
        return f
    while True:
        t = gcd(f, units)
        if t.is_constant():
            return f // f.content()
        f = exact(f, t)


def red(x):
    return (x % W) if x.degrees()[0] >= 2 else x


def conjugate(x):
    return x.compose(H - w, u, v)


def fieldnorm(x):
    y = red(x * conjugate(x))
    assert y.degrees()[0] <= 0
    return y


def rowsat(t, z, dz, h, kind, dr=False):
    out = []
    for deg, f, df in (
        [(5, I, O), (9, O, O), (1, -h * z, -h * dz)]
        if kind == "t"
        else [(5, -h * z, -h * dz), (9, I, O), (1, h * h * z * z, 2 * h * h * z * dz)]
    ):
        for k in range(deg + 1):
            T, idx = (O, deg - k) if t is None else (t, k)
            y = (
                f * T**idx
                if not dr
                else df * T**idx + (idx * f * T ** (idx - 1) if idx else O)
            )
            out.append(red(y))
    return out


@lru_cache(None)
def at(i, h, kind, dr=False):
    if i < 3:
        # z' drops out of the full derivative by R_{2h}=0, only here.
        return rowsat([O, D, None][i], zsimple[i], O, h, kind, dr)
    m = (i - 3) // 2
    t = roots[m][(i - 3) % 2]
    a = t * (t - D)
    b = A * (D - t)
    d = B * t
    P = [a - b + d, a + b - d, -a + b + d]
    G = [2 * t - D + A + B, 2 * t - D - A - B, -2 * t + D - A + B]
    assert red(P[m]) == 0
    j = int(m == 0)
    k = 3 - m - j
    z = red(P[j] * (P[m] + P[k]))
    dz = red(G[j] * (P[m] + P[k]) + P[j] * (G[m] + G[k]))
    return rowsat(t, z, dz, h, kind, dr)


def dd(f, g, d):
    return [exact(x - y, d) for x, y in zip(f, g)]


def split(f):
    b = [x.derivative(0) for x in f]
    return [[x - y * w for x, y in zip(f, b)], b]


def rows(q):
    # Build polynomial divided differences before any specialization.
    global units
    units = D * A * B
    R = []
    M = []
    E = []

    def insert(i, s):
        h = int(s[0])
        M.append(at(i, h, "m"))
        if len(s) == 2:
            R.append(at(i, sum(map(int, s)), "t"))
            if s[0] == s[1]:
                E.append(at(i, h, "m", True))

    for i, (s,) in enumerate(q[:3]):
        insert(i, s)
    for h, (s, t) in enumerate(q[3:5]):
        i = 3 + 2 * h
        j = i + 1
        delta = roots[h][0] - roots[h][1]
        if s == t:
            assert s == "01"
            insert(i, s)
            M.append(dd(at(i, 0, "m"), at(j, 0, "m"), delta))
            R.append(dd(at(i, 1, "t"), at(j, 1, "t"), delta))
        elif len(s) + len(t) == 3 and (s in t or t in s):
            if len(t) == 1:
                i, j, s, t, delta = j, i, t, s, -delta
            l = int(s)
            R.append(at(j, sum(map(int, t)), "t"))
            M.append(at(j, l, "m"))
            f = dd(at(i, l, "m"), at(j, l, "m"), delta)
            if t == "01":
                M.append(f)
            else:
                g = at(j, l, "m", True)
                M.append(g)
                E.append(dd(f, g, delta))
        else:
            units *= delta
            insert(i, s)
            insert(j, t)
    s, t = q[5]
    if s == t:
        assert s == "01"
        R = split(at(7, 1, "t")) + R
        M = split(at(7, 0, "m")) + M
    elif "01" in (s, t):
        h = int((t if s == "01" else s)[0])
        M = split(at(7, h, "m")) + M
        for j, z in enumerate((s, t)):
            if len(z) == 2:
                R.append(at(7 + j, sum(map(int, z)), "t"))
                if z[0] == z[1]:
                    E.append(at(7 + j, h, "m", True))
                    units *= H**2 + 4 * A * D
    else:
        raise Exception(q)
    assert len(R) == 8 and len(M) == 9 and len(E) == e(q)
    assert all(x.degrees()[0] <= 0 for r in R[:6] + M + E[:1] for x in r), q
    return R[:6] + M + E[:1] + R[6:] + E[1:]


def reduce_rows(data):
    # Eliminate T and M using only invertible pivots. Never divide by w.
    data = [r[:] for r in data]
    for i in range(16):
        j = next(j for j, r in enumerate(data) if r[0])
        P = data.pop(j)
        assert strip(P[0]).is_constant(), (i, P[0].factor())
        for j, R in enumerate(data):
            if not R[0]:
                data[j] = R[1:]
                continue
            h = gcd(R[0], P[0])
            x, y = exact(P[0], h), exact(R[0], h)
            out = [x * b - y * a for a, b in zip(P[1:], R[1:])]
            g = reduce(gcd, out)
            if g:
                t = exact(g, strip(g))
                out = [exact(r, t) for r in out]
            data[j] = out
    return data


def eqs(q):
    r = reduce_rows(rows(q))
    F = [strip(red(a * d - b * c)) for (a, b), (c, d) in combinations(r, 2)]
    return F


def project(F):
    L = []
    E = []
    for f in F:
        if f.degrees()[0] <= 0:
            L.append(f)
        else:
            b = f.derivative(0)
            a = f - w * b
            E.append((a, b))
    for (a, b), (c, d) in combinations(E, 2):
        L.append(strip(a * d - b * c))
    for a, b in E:
        L.append(strip(fieldnorm(a + b * w)))
    return sorted([f for f in L if f], key=lambda f: (f.total_degree(), len(f)))


def elim(F, i):
    g = O
    for f, h in combinations(F[:5], 2):
        if f.is_constant():
            return I
        R = f.resultant(h, i) if f.degrees()[i] or h.degrees()[i] else gcd(f, h)
        if not R:
            continue
        g = strip(gcd(g, R))
        if g.is_constant():
            break
    return g


def finite(verbose=False):
    assert len(c) == 103 and len(ls) == 115 and len(set(r["profile"] for r in ls)) == 65
    assert Counter(e(q) for q in c) == {1: 1, 2: 8, 3: 30, 4: 64}
    assert Counter(e(canon(r)) for r in ls) == {1: 1, 2: 8, 3: 34, 4: 72}
    assert turn(cases[0]) == (
        ("01",),
        ("01",),
        ("11",),
        ("0", "01"),
        ("01", "01"),
        ("01", "01"),
    )
    assert project(eqs(turn(cases[0])))[0] in [
        3 * u * v - u + 3 * v**2 - 5 * v,
        -3 * u * v + u - 3 * v**2 + 5 * v,
    ]
    # Check the one-parameter reduction symbolically.
    r = 3 * u * v - u + 3 * v**2 - 5 * v
    assert not (3 * A + u * D) % r and not (3 * B - 2 * (1 - u) * D) % r
    constant = small = nf = 0
    extra_rejections = []
    for i, case in enumerate(cases[1:], 1):
        q = turn(case)
        F = eqs(q)
        G = project(F)
        a = elim(G, 1)
        if a and a.is_constant():
            constant += 1
            continue
        b = elim(G, 2)
        if b and b.is_constant():
            constant += 1
            continue
        assert (
            a
            and b
            and a.degrees()[:2] == (0, 0)
            and b.degrees()[0] == b.degrees()[2] == 0
        )
        small += 1
        # Compare (61) with a second selection, keeping the original
        # G(v) and H_0(u) for all subsequent number-field calculations.
        if verbose and len(G) >= 8:
            assert G[0].degrees()[1] or G[7].degrees()[1]
            extra = G[0].resultant(G[7], 1)
            if gcd(a, extra).is_constant():
                extra_rejections.append(i)
        factors = sorted([z for z, k in b.factor()[1]], key=str)
        nf += len(factors)
        if verbose:
            print(
                i,
                " ".join("/".join(t) for t in q),
                "degrees v,u",
                a.total_degree(),
                b.total_degree(),
                "u factors",
                len(factors),
            )
        for f in factors:
            yield i, q, F, G, a, f
    assert (constant, small, nf) == (83, 19, 24), (constant, small, nf)
    if verbose:
        print(
            "115 choices, 65 centers, 103 lists. One family, 83 constants, 19 finite lists, 24 factor occurrences."
        )
        assert extra_rejections == [69, 70]
        print("Adding Res_u of entries 1 and 8 to the gcd for G rejects lists 69 and 70 earlier.")
        print("Alternative split: 85 constants, 17 finite lists. The field tests use the original 19.")


if __name__ == "__main__":
    list(finite(True))
