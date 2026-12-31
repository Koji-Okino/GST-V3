"""Seven marks at a singleton center. Exact interpolation and elimination.
Run as a script for the complete enumeration and all final counts.
"""

import limit
import itertools
from collections import Counter
from pathlib import Path
import json
from hashlib import sha256
from flint import fmpz_mat, nmod_mat, nmod_poly, fmpz
from projection148 import choices as prior_choices, profiles
from pair149 import excluded as pair_excluded
from families149 import family


def string(q, h, p):
    return tuple(sorted(["00", "01", "11"][r] for r in p[q])) + tuple(
        str(i)
        for i in (0, 1)
        for j in range(h[q][i] - sum((2 if t == 2 * i else int(t == 1)) for t in p[q]))
    )


Q = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (1, 1, 0), (0, 1, 1), (1, 0, 1)]


def relabel(m, h, p):
    for pi in itertools.permutations(range(4)):
        d = {}
        for q in m:
            a = q + (0,)
            r = tuple(a[i] ^ a[pi[3]] for i in pi[:3])
            b = string(q, h, p)
            if a[pi[3]]:
                b = tuple(
                    sorted(s.translate(str.maketrans("01", "10"))[::-1] for s in b)
                )
            d[r] = tuple(sorted(b))
        if len(d[Q[4]]) == 1:
            yield tuple(d[v] for v in Q if v in d)


from flint import fmpz_mpoly_ctx
from functools import lru_cache, reduce
from itertools import combinations

ctx = fmpz_mpoly_ctx.get(("u", "v"))
u, v = ctx.gens()
one = ctx.constant(1)
zero = ctx.constant(0)
D = 2 * (1 - u - v)
w = 1 - 2 * u * u - 2 * v * v
a, b = 2 * v * (w - D * v), 2 * u * (w - D * u)
assert a + b + D == 2 * w
nodes = [zero, D, a, b, None, D * u, w - D * u, D * v, w - D * v]


def factors(f):
    return [x for x, e in f.factor()[1]]


def prod(arr):
    return reduce(lambda x, y: x * y, arr, one)


def gcd(arr):
    return reduce(lambda x, y: x.gcd(y), arr, zero)


def exact(x, y):
    q, r = divmod(x, y)
    assert not r
    return q


bad = []
for i, j in combinations(range(9), 2):
    if 4 in (i, j) or (i, j) in [(5, 6), (7, 8)]:
        continue
    bad.extend(factors(nodes[i] - nodes[j]))


def strip(g):
    if not g:
        return g
    while True:
        c = g.gcd(forbidden)
        if not c.total_degree():
            return g // g.content()
        g = exact(g, c)


def column(j, k):
    if nodes[j] is None:
        P = Q0 = R = S = one
    else:
        x = nodes[j]
        P, Q0, R, S = x, x - D, x - a, x - b
    return (
        Q0 * R * (P * R + Q0 * S),
        P * R * (Q0 * R + P * S),
        P * Q0 * (R**2 - S**2),
    )[k]


z = []
for i, q in enumerate(Q[:5] + [Q[5]] * 2 + [Q[6]] * 2):
    Z = column(i, q.index(1))
    assert Z and all(column(i, k) == Z * q[k] for k in range(3))
    z.append(Z)
    bad.extend(factors(Z))
forbidden = prod({str(x): x for x in bad}.values())


def powers(t, d):
    if t is None:
        return [zero] * d + [one]
    return [t**i for i in range(d + 1)]


@lru_cache(None)
def trace(j, h):
    return (
        powers(nodes[j], 5) + [zero] * 10 + [-h * z[j] * x for x in powers(nodes[j], 1)]
    )


@lru_cache(None)
def norm(j, h):
    return (
        [-h * z[j] * x for x in powers(nodes[j], 5)]
        + powers(nodes[j], 9)
        + [h * h * z[j] ** 2 * x for x in powers(nodes[j], 1)]
    )


@lru_cache(None)
def der(j, h):
    def dx(d):
        if nodes[j] is None:
            return [zero] * (d - 1) + [one, zero]
        return [zero] + [i * nodes[j] ** (i - 1) for i in range(1, d + 1)]

    return (
        [-h * z[j] * x for x in dx(5)] + dx(9) + [h * h * z[j] ** 2 * x for x in dx(1)]
    )


initial = forbidden


def divided(row1, row2, diff):
    return [exact(x - y, diff) for x, y in zip(row1, row2)]


# Column order T, M, L. Rows at repeated preimages are divided differences.
def mat(q):
    global forbidden
    forbidden = initial
    ts = []
    ms = []
    es = []
    for i, label in enumerate(sum(q, ())[:5]):
        h = int(label[0])
        if len(label) == 2:
            ts.append(trace(i, sum(map(int, label))))
            if label[0] == label[1]:
                es.append(der(i, h))
        ms.append(norm(i, h))
    for idx, (s, t) in zip((5, 7), q[-2:]):
        j = idx + 1
        d = nodes[idx] - nodes[j]
        if len(s) == len(t) == 2:
            if s != t:
                forbidden *= d
            ts.append(trace(idx, sum(map(int, s))))
            ms.append(norm(idx, int(s[0])))
            if s == t:
                assert s == "01"
                ts.append(divided(trace(idx, 1), trace(j, 1), d))
                ms.append(divided(norm(idx, 0), norm(j, 0), d))
            else:
                ts.append(trace(j, sum(map(int, t))))
                ms.append(norm(j, int(t[0])))
            for i, k in ((idx, s), (j, t)):
                if k[0] == k[1]:
                    es.append(der(i, int(k[0])))
        else:
            if len(t) == 1:
                s, t = t, s
                idx, j = j, idx
                d = -d
            assert len(s) == 1 and len(t) == 2
            h = int(s)
            ts.append(trace(j, sum(map(int, t))))
            if s not in t:
                forbidden *= d
                ms.extend((norm(idx, h), norm(j, int(t[0]))))
                es.append(der(j, int(t[0])))
            elif t == "01":
                ms.extend((norm(j, h), divided(norm(idx, h), norm(j, h), d)))
            else:
                # Full first derivative of the norm polynomial at the paired node.
                x = nodes[j]
                P, Q0, R, S = x, x - D, x - a, x - b
                zp = (
                    (P + R) * (Q0 * R + P * S) + P * R * (Q0 + R + P + S)
                    if j < 7
                    else (Q0 + R) * (P * R + Q0 * S) + Q0 * R * (P + R + Q0 + S)
                )
                nd = [r - h * zp * f for r, f in zip(der(j, h), trace(j, 2 * h))]
                ms.extend((norm(j, h), nd))
                es.append(divided(divided(norm(idx, h), norm(j, h), d), nd, d))
    assert len(ts) == 8 and len(ms) == 9
    return ts[:6] + ms + es[:1] + ts[6:] + es[1:]


# Each pivot and each cancelled factor is checked to be a unit on the open set.
def reduce_rows(rows, N=16):
    rows = [list(r) for r in rows]
    for i in range(N):
        j = next(j for j, r in enumerate(rows) if r[0])
        P = rows.pop(j)
        assert strip(P[0]).total_degree() == 0
        for j, R in enumerate(rows):
            if not R[0]:
                rows[j] = R[1:]
                continue
            h = R[0].gcd(P[0])
            x, y = exact(P[0], h), exact(R[0], h)
            out = [x * ri - y * pi for pi, ri in zip(P[1:], R[1:])]
            c = gcd(out)
            if c:
                rem = strip(c)
                c = exact(c, rem)
                out = [exact(f, c) for f in out]
            rows[j] = out
    return rows


def eqs(q):
    rows = reduce_rows(mat(q))
    return [strip(A * D - B * C) for (A, B), (C, D) in combinations(rows, 2)]


# Each nonzero output is a necessary univariate equation.
def eliminate(F, variable):
    fs = sorted((f for f in F if f), key=lambda f: (f.total_degree(), len(f)))
    if not fs:
        return zero
    if fs[0].is_constant():
        return one
    g = zero
    for i, j in combinations(fs, 2):
        if not i.degrees()[variable] and not j.degrees()[variable]:
            z = i.gcd(j)
        else:
            z = i.resultant(j, variable)
        g = strip(g.gcd(z))
        if g and g.is_constant():
            return one
    return g


def poly(f, p):
    assert f.degrees()[0] <= 0
    return nmod_poly([int(f[(0, i)]) % p for i in range(f.degrees()[1] + 1)], p)


def evaluate(f, U, p):
    cs = [0] * (f.degrees()[1] + 1)
    for (i, j), c in f.terms():
        cs[j] = (cs[j] + int(c) * pow(U, i, p)) % p
    return nmod_poly(cs, p)


def rankcheck(rows, x, y, p):
    m = nmod_mat([[int(f(x, y)) % p for f in r] for r in rows], p)
    K, n = m.nullspace()
    if n == 0:
        return "full"
    if n != 1:
        return "low"
    L, T, M = [
        nmod_poly([int(K[j, 0]) for j in indices], p)
        for indices in [range(16, 18), range(6), range(6, 16)]
    ]
    B = T * T - 4 * L * M
    d = B.degree()
    if d < 0:
        return "zero"
    # Include a multiple root at infinity in the degree of the common factor.
    score = B.gcd(B.derivative()).degree() + max(0, 9 - d)
    return "grad" if score < 4 else "lowgrad"


def bad(F, f, G):
    g = prod(factors(G))
    m, n = f.degrees()[0], g.degrees()[1]

    # Use denominator-cleared reductions of multiples using pseudo-division.
    def red(h, t, j):
        k = t.degrees()[j]
        c = t.leading_coefficient()
        x = (u, v)[j]
        while h.degrees()[j] >= k:
            l = h.degrees()[j]
            high = ctx.from_dict({e: a for e, a in h.terms() if e[j] == l})
            h = c * h - exact(high, x**k) * t
        return h

    def row(h):
        h = red(red(h, f, 0), g, 1)
        return [h[(i, j)] for i in range(m) for j in range(n)]

    A = [row(t * u**i * v**j) for t in F for i in range(m) for j in range(n)]
    a = fmpz_mat(A).rank()
    b = fmpz_mat(A + [row(forbidden)]).rank()

    return a == b


def residual(rows, F, G, H, coordinates):
    for f in factors(H):
        # Choose a prime where all the possible second coordinates split.
        for p in range(1009, 3000, 2):
            if not fmpz(p).is_prime():
                continue
            g = poly(G, p)
            if g.degree() != G.degrees()[1] or not int(f.leading_coefficient()) % p:
                continue
            roots = evaluate(f.compose(v, u), 0, p).roots()
            if not roots:
                continue
            U = min(int(r[0]) for r in roots)
            for z0 in F:
                g = g.gcd(evaluate(z0, U, p))
            vals = g.roots()
            if len(vals) != g.degree():
                continue
            outcomes = [rankcheck(rows, U, int(V), p) for V, n in vals]
            if all(x == "grad" for x in outcomes):
                coordinates.extend((p, U, int(V)) for V, n in vals)
                yield "split" if outcomes else "empty", len(outcomes)
                break
        else:
            assert bad(F, f, G)
            yield "boundary", 0


def record(word, center, m, h, pairs, reflection):
    """Serialize one projection choice, with paper labels numbered from one."""
    info = dict(
        profile=word,
        center=list(center),
        reflection=reflection,
        result="excluded" if len(m) == 7 else "open",
        marks=[
            [list(q), m[q], h[q].get(0, 0), h[q].get(1, 0), sorted(pairs[q])]
            for q in sorted(m)
        ],
    )
    return json.dumps(info, separators=(",", ":"))


def compare(data):
    assert len(data) == len(set(data)) == 361
    path = Path(__file__).resolve().parents[1] / "data" / "choices149.jsonl"
    assert sorted(data) == path.read_text(encoding="ascii").splitlines()
    print("All 361 choice records match.")


def main():
    data = []
    cases = Counter()
    left = Counter()
    before = Counter()
    ecount = Counter()
    for w0, c, m, h, p, status in prior_choices():
        if len(c) == 1 and sum(m.values()) == 10:
            continue
        data.append(record(w0, [i + 1 for i in c], m, h, p, status == "linear"))
        before[w0, c] += 1
        if len(c) == 2 and pair_excluded(c, m):
            continue
        if len(c) == 1 and len(m) == 7:
            assert sum(m.values()) == 9 and set(m) == set(Q)
            assert all(m[z] == 1 for z in Q[:4])
            assert all(m[z] in [1, 2] for z in Q[4:])
            for z0 in m:
                assert len(string(z0, h, p)) == m[z0]
                for i in (0, 1):
                    assert sum(l.count(str(i)) for l in string(z0, h, p)) == h[z0][i]
            q = min(relabel(m, h, p))
            assert list(map(len, q)) == [1] * 5 + [2, 2]
            assert sum(map(len, sum(q, ()))) == 17
            cases[q] += 1
        else:
            assert len(m) == 6 if len(c) == 1 else len(m) >= 8
            left[w0, c] += 1
    assert len(before) == 249 and sum(before.values()) == 361
    assert len(cases) == 143 and sum(cases.values()) == 176
    print(
        "Singleton choices with seven marks:",
        sum(cases.values()),
        "canonical lists:",
        len(cases),
        flush=True,
    )
    tests = Counter()
    kinds = Counter()
    points = 0
    labelled = []
    dig = sha256()
    nminors = 0
    for q, k0 in sorted(cases.items()):
        e = sum(x in ("00", "11") for x in sum(q, ()))
        ecount[e] += k0
        rows = mat(q)
        assert len(rows) == 17 + e
        if not e:
            traces = [r for r in rows if not any(r[6:16])]
            assert len(traces) == 8
            (A, B), (C, E) = [r[-2:] for r in reduce_rows(traces, 6)]
            assert strip(A * E - B * C).total_degree() == 0
            tests["trace"] += 1
            continue
        F = eqs(q)
        if e == 1:
            assert len(F) == 1 and F[0]
            if q == (
                ("01",),
                ("1",),
                ("01",),
                ("00",),
                ("01",),
                ("01", "01"),
                ("01", "01"),
            ):
                i = 1
                f = 3 * b - 2 * a
            else:
                assert q == (
                    ("01",),
                    ("01",),
                    ("01",),
                    ("00",),
                    ("01",),
                    ("01", "01"),
                    ("01", "1"),
                )
                i = 2
                f = 4 * v * D - 4 * a + b
            assert F[0] * f.leading_coefficient() == f * F[0].leading_coefficient()
            assert family(q, i) == 2 * (i - 1)
            tests["family"] += 1
            continue
        G, H = [eliminate(F, k) for k in (0, 1)]
        # Serialize the two-column minors and the two eliminants up to sign.
        dig.update(repr(q).encode("ascii"))
        nminors += len(F)
        for poly0 in F + [G, H]:
            sign = -1 if poly0.leading_coefficient() < 0 else 1
            terms = sorted(
                (int(i), int(j), sign * int(c)) for (i, j), c in poly0.terms()
            )
            dig.update(repr(terms).encode("ascii"))
        if (G and G.is_constant()) or (H and H.is_constant()):
            tests["constant"] += 1
            continue
        assert G and H
        tests["finite"] += 1
        coordinates = []
        for label, n in residual(rows, F, G, H, coordinates):
            kinds[label] += 1
            points += n
        key = ";".join(",".join(ss) for ss in q)
        labelled.extend((key, p, x, y) for p, x, y in coordinates)
    compare(data)
    assert tests == {"constant": 122, "family": 2, "finite": 18, "trace": 1}
    assert ecount == {0: 1, 1: 3, 2: 23, 3: 52, 4: 97}
    assert kinds == {"boundary": 3, "empty": 2, "split": 23} and points == 34
    assert nminors == 1105
    assert (
        dig.hexdigest()
        == "b6db2709602f1c55bedcfc187682096078f262b6967f9ebaf271b074e8dfd613"
    )
    assert len(labelled) == len(set(labelled)) == 34
    assert len({(p, x, y) for _, p, x, y in labelled}) == 33
    raw = "".join(f"{key} {p} {x} {y}\n" for key, p, x, y in sorted(labelled))
    residue_sha = sha256(raw.encode("ascii")).hexdigest()
    assert (
        residue_sha
        == "b89da3eb5bb0dc15c75b6d7d8e5477bc271137c983c712ccbc66f12bdfb0585a"
    )
    print("Choices by equal pairs", sorted(ecount.items()))
    print("1,105 minors and 280 eliminants, SHA-256:", dig.hexdigest())
    print(
        "34 residues counted by list, 33 coordinate triples. Labelled SHA-256:",
        residue_sha,
    )
    print("Family 2 at t=1/3: selected rows rank 10, full gradient rank 12.")
    print("Canonical tests", sorted(tests.items()))
    print("Finite factors", sorted(kinds.items()), "residue points", points)
    assert len(left) == 119 and sum(left.values()) == 173
    assert Counter(map(lambda x: len(x[1]), left)) == {1: 65, 2: 54}
    count = Counter(w for w, c in left)
    dist = Counter(count[w] for w in profiles)
    assert dist == {0: 855, 1: 101, 2: 6, 3: 2}
    print(
        "Open choices 173, centers 119 (65 singleton, 54 pair), birational",
        10940 - len(left),
    )
    print("Profiles by number of open centers", sorted(dist.items()))


if __name__ == "__main__":
    main()
