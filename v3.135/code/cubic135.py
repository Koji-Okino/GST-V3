"""Verify weighted cubic identities in the double-pole chart.

The zero mark is the empty dictionary. Indices from 1 encode the other
marks, then the hidden sums and the common sum. Products of conjugates
start at 30, the four U at 40 and four V at 50. A sorted tuple denotes
a monomial. All calculation uses integers.
"""

from functools import reduce
import limit
from pathlib import Path
import json
from collections import Counter
from itertools import product, pairwise, combinations, combinations_with_replacement
from math import gcd

quadratic = "FHIJLNO"
blocks = dict(zip("ABFGHIJKLMNO", "1 2 12 13 14 15 23 24 25 34 35 45".split()))
rows = []
for v in product(range(-2, 3), repeat=5):
    if sum(v) or gcd(*v) != 1 or v < tuple(-x for x in v):
        continue
    b = {a: sum(v[int(p) - 1] for p in m) for a, m in blocks.items()}
    e = 9 - sum(1 + (a in quadratic) for a in b if not b[a])
    rows.append((v, b, e))
assert len(rows) == 165


def add(*args):
    z = Counter()
    for x in args:
        z.update(x)
    return {k: v for k, v in z.items() if v}


def scl(m, u):
    return {k: v * m for k, v in u.items() if v * m}


def sub(a, b):
    return add(a, scl(-1, b))


def uniq(forms):
    return [
        dict(a)
        for a in dict.fromkeys(
            tuple(sorted(row.items(), key=lambda p: str(p[0]))) for row in forms
        )
    ]


def sgn(x):
    return (x > 0) - (x < 0)


def reflect(w):
    """Read backwards from B, with the relabelling (12)(34)."""
    labels = str.maketrans("12345", "21435")
    by_block = {v: k for k, v in blocks.items()}
    swap = {
        k: by_block["".join(sorted(v.translate(labels)))] for k, v in blocks.items()
    }
    p = w.upper().index("B")
    u = w[: p + 1][::-1] + w[p + 1 :][::-1].swapcase()
    if u[0].islower():
        u = u.swapcase()
    return "".join(swap[x] if x.isupper() else swap[x.upper()].lower() for x in u)


def mul(*fs):
    def m(f, g):
        ans = Counter()
        for a, b in f.items():
            for c, d in g.items():
                ans[tuple(sorted(a + c))] += b * d
        return {k: v for k, v in ans.items() if v}

    return reduce(m, fs)


def unit(i):
    return {(i,): 1}


def sq(a):
    return mul(a, a)


def normalize(F):
    g = reduce(gcd, F.values(), 0)
    if not g:
        return F
    return {a: b // g for a, b in F.items()}


def start(w, d, k):
    pole = w[k].upper()
    seq = w[k + 1 :] + w[:k].swapcase()
    n = len(seq)
    hidden = [a for a in quadratic if a not in w.upper()]
    assert pole == d and w.upper().count(d) == 1
    m = n + len(hidden)
    cnt = m
    x = [{}] + [unit(i) for i in range(1, cnt + 1)]
    p = {c: unit(30 + i) for i, c in enumerate(hidden)}
    st = [sub(x[j], x[j - 1]) for j in range(1, n)]
    eq = []
    Q = [sub(scl(4, p[c]), sq(x[n + i])) for i, c in enumerate(hidden)]
    E = []
    D = []
    F = []

    def put(arr, poly):
        arr.append(normalize(poly))

    for v, b, e in rows:
        h = b[pole]
        a = abs(h)
        l = sgn(h)
        VS = [i for i, c in enumerate(seq.upper()) if b[c]]
        IV = [i for i, c in enumerate(seq.upper()) if not b[c]]
        IH = [n + i for i, c in enumerate(hidden) if not b[c]]
        sign = {
            i: sgn(b[seq[i].upper()])
            * (-1) ** (seq[i].islower() + sum(j > i for j in IV) + w[k].isupper())
            for i in VS
        }
        assert len(IV) + 2 * len(IH) == 9 - e - int(not h) * 2
        if h:
            sign = {i: l * v for i, v in sign.items()}
            sign[-1] = (-1) ** e
            sign[n] = 1
        ids = [-1] + VS + [n] if h else VS
        gg = [(i, j) for i, j in pairwise(ids) if sign[i] != sign[j]]
        assert len(gg) <= e
        if h and e > 3 and len(gg) < e:
            continue
        if not h and e > 2 and len(gg) < e - 1:
            continue
        T = add(*(x[j] for j in IV + IH))
        H2 = add(
            *(mul(x[i], x[j]) for i, j in combinations(IV + IH, 2)),
            *(p[hidden[i - n]] for i in IH),
        )
        U = add(*(scl(c, unit(40 + i)) for i, c in enumerate(v[:4])))
        V = add(*(scl(c, unit(50 + i)) for i, c in enumerate(v[:4])))
        W = scl(h, x[m])
        if not h:
            # Leading pair of the quotient: L, -Z. No division by L.
            L = U
            Z = sub(V, mul(T, U))
            if not e:
                put(F, Z)
            if e == 1:
                for i in VS:
                    put(D, scl(sign[i], sub(mul(L, x[i]), Z)))
            last = sign[VS[-1]]
            if len(gg) == e:
                put(Q, scl(last, L))
                for j in (0, 1):
                    S = add(*(x[t[j]] for t in gg))
                    if e:
                        put(D, scl(last * (-1) ** j, sub(Z, mul(L, S))))
            if len(gg) == e - 1:
                for j, t in [(1, VS[0]), (0, VS[-1])]:
                    put(D, scl(last, sub(mul(L, add(x[t], *(x[u[j]] for u in gg))), Z)))
            continue
        # z, P and R are the first three residual sums scaled by |h|.
        z = sub(scl(l, W), scl(a, T))
        P = sub(scl(l, U), add(scl(a, H2), mul(T, z)))
        H3 = add(
            *(mul(x[i], x[j], x[t]) for i, j, t in combinations(IV + IH, 3)),
            *(mul(p[hidden[i - n]], sub(T, x[i])) for i in IH),
        )
        R = sub(scl(l, V), add(scl(a, H3), mul(H2, z), mul(T, P)))
        if not e:
            put(eq, z)
        if e < 2:
            put(E, P)
        if e < 3:
            put(F, R)
        if e == 2:
            for i in VS:
                put(Q, scl(sign[i], add(mul(x[i], sub(scl(a, x[i]), z)), P)))
        if e == 3:
            for i in VS:
                put(
                    D,
                    scl(
                        sign[i],
                        sub(mul(x[i], add(mul(x[i], sub(scl(a, x[i]), z)), P)), R),
                    ),
                )
        if len(gg) != e or not e:
            continue
        if e >= 2:
            var = sub(scl(e - 1, sq(z)), scl(2 * e * a, P))
            put(Q, var)
            put(
                Q,
                sub(
                    var,
                    scl(
                        a * a,
                        add(
                            *(
                                sq(sub(x[j], x[i]))
                                for (_, i), (j, _) in combinations(gg, 2)
                            )
                        ),
                    ),
                ),
            )
        for j in (0, 1):
            if any(not 0 <= q[j] < n for q in gg):
                continue
            ends = [x[q[j]] for q in gg]
            S = add(*ends)
            put(st, scl((-1) ** j, sub(z, scl(a, S))))
            if e >= 2:
                E2 = add(*(mul(f, g) for f, g in combinations(ends, 2)))
                put(
                    Q,
                    sub(
                        sub(P, scl(a, E2)),
                        mul(sub(S, ends[-1 if not j else 0]), sub(z, scl(a, S))),
                    ),
                )
    return [uniq(Z) for Z in (st, eq, Q, E, D, F)], cnt, len(hidden)


def build(w, d, k):
    (st, eq, Q, E, D, F), cnt, h = start(w, d, k)
    x = [unit(i) for i in range(1, cnt + 1)]
    x2 = [mul(f, g) for f, g in combinations_with_replacement(x, 2)] + [
        unit(i) for i in (*range(30, 30 + h), *range(40, 44))
    ]
    D.extend(mul(f, g) for f in st for g in Q)
    D.extend(mul(f, g, h) for f, g, h in combinations_with_replacement(st, 3))
    F.extend(mul(f, g) for f in eq for g in x2)
    F.extend(mul(f, g) for f in E for g in x)
    return uniq(D), uniq(F), []


root = Path(__file__).resolve().parents[1]


def data(s):
    return json.loads((root / "data" / (s + ".json")).read_text("ascii"))


def check(w, d, extra, cert):
    assert not extra
    S, E, _ = build(w, d, w.upper().index(d))
    assert all(S) and all(E)
    forms = S + E
    assert [i for i, a in cert] == sorted(set(i for i, a in cert))
    assert gcd(*(v for i, v in cert)) == 1
    ns = sum(i < len(S) for i, v in cert)
    assert ns > 0
    total = Counter()
    for i, v in cert:
        assert type(i) is type(v) is int and 0 <= i < len(forms) and v
        if i < len(S):
            assert v > 0
        total.update(scl(v, forms[i]))
    assert not any(total.values())
    return len(S), len(E), ns, len(cert) - ns


if __name__ == "__main__":
    certs = data("cubic135")
    stats = []
    for r, w, d, extra, cert in certs:
        result = check(w, d, extra, cert)
        stats.append(result)
        print(r, w, d, *result)
    print("Strict rows, equalities, nonzero strict and equality weights")
    print(*map(sum, zip(*stats)))
    print("Maximum absolute weight", max(abs(v) for *_, cert in certs for _, v in cert))
