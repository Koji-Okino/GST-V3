"""Verify integer certificates from simple poles using Python 3.10+.

Use assertions. No third-party packages are needed.
Each row of simple134.json is [seed, word, double, pole, squares, weights].
Word positions and weight indices start at zero. All products are formal.
"""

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


def mul(a, b):
    z = Counter()
    for i, v in a.items():
        for j, w in b.items():
            z[min(i, j), max(i, j)] += v * w
    return {k: v for k, v in z.items() if v}


def sq(a):
    return mul(a, a)


def uniq(forms):
    return [
        dict(a)
        for a in dict.fromkeys(
            tuple(sorted(row.items(), key=lambda p: str(p[0]))) for row in forms
        )
    ]


def sgn(x):
    return (x > 0) - (x < 0)


def coefficients(w, d, k):
    """Return strict tests, equalities and the number of linear variables.

    Place a simple pole at slot k and the next mark at zero. The variables
    are the other finite marks in chart order, followed by hidden sums in
    FHIJLNO order and W_1,...,W_4. Pairs of indices denote their products.
    ('p',h) denotes the product of a hidden pair and ('a',i) the coefficient
    of degree seven in the difference of forms i+1 and 5 divided by c9.
    Use d='-' if there is no double.
    """
    assert 0 <= k < len(w) and w[k].upper() != d

    c = w[k].upper()
    seq = w[k + 1 :] + w[:k].swapcase()
    n = len(seq)
    hidden = [s for s in quadratic if s not in w.upper()]
    m = n + len(hidden)
    cnt = m + 3
    x = [{i: 1} if i else {} for i in range(cnt + 1)]
    st = [sub(x[j], x[i]) for i, j in pairwise(range(n))]
    eq = []
    Q = []
    E = []
    for j, h in enumerate(hidden):
        Q.append(sub({("p", h): 4}, sq(x[n + j])))
    for r, (v, b, e) in enumerate(rows):
        VS = [i for i, g in enumerate(seq.upper()) if b[g]]
        IV = [
            i
            for i, g in enumerate(seq.upper())
            if not b[g]
            for _ in range(1 + (g == d))
        ]
        IH = [n + j for j, g in enumerate(hidden) if not b[g]]
        T = add(*(x[t] for t in IV + IH))
        assert len(IV) + 2 * len(IH) == 9 - e - int(not b[c])
        sign = {
            i: sgn(b[seq[i].upper()])
            * (-1) ** (seq[i].islower() + sum(j > i for j in IV) + w[k].isupper())
            for i in VS
        }
        U = {("a", i): a for i, a in enumerate(v[:4]) if a}
        h = b[c]
        a = abs(h)
        l = sgn(h)
        W = add(*(scl(j, t) for j, t in zip(v[:4], x[m:], strict=True)))
        if not h:
            changes = [(i, j) for i, j in pairwise(VS) if sign[i] != sign[j]]
            assert VS and len(changes) <= e
            direction = sign[VS[-1]]
            if e == 0:
                E.append(sub(U, mul(W, T)))
            if e == 1:
                for i in VS:
                    Q.append(scl(sign[i], sub(U, mul(W, add(T, x[i])))))
            if len(changes) == e:
                st.append(scl(-direction, W))
                if e >= 1:
                    for side in (0, 1):
                        test = sub(U, mul(W, add(T, *(x[ij[side]] for ij in changes))))
                        Q.append(scl(-direction * (-1) ** side, test))
            elif len(changes) == e - 1:
                # The last projective root is outside the finite visible
                # marks. This test also applies to a root at infinity.
                A = add(T, x[VS[0]], *(x[j] for i, j in changes))
                B = add(T, x[VS[-1]], *(x[i] for i, j in changes))
                for f in (A, B):
                    Q.append(scl(direction, sub(U, mul(W, f))))
            continue
        sign = {i: l * t for i, t in sign.items()}
        sign[-1] = (-1) ** e
        sign[n] = 1
        gg = [(i, j) for i, j in pairwise([-1] + VS + [n]) if sign[i] != sign[j]]
        assert len(gg) <= e and (len(gg) - e) % 2 == 0
        # z and P are the elementary sums scaled by a=abs(h).
        z = sub(scl(l, W), scl(a, T))
        if not e:
            eq.append(z)
        elif len(gg) == e:
            for t in (0, 1):
                if all(0 <= p[t] < n for p in gg):
                    st.append(
                        scl((-1) ** t, sub(z, scl(a, add(*(x[p[t]] for p in gg)))))
                    )
        if e > 2 and len(gg) != e:
            continue
        pp = add(
            *[mul(x[i], x[j]) for i, j in combinations(IV + IH, 2)],
            {("p", hidden[t - n]): 1 for t in IH},
        )
        P = sub(scl(l, U), add(scl(a, pp), mul(T, z)))
        if e < 2:
            E.append(P)
        elif e == 2:
            for i in VS:
                Q.append(scl(sign[i], add(mul(x[i], sub(scl(a, x[i]), z)), P)))
        if e >= 2 and len(gg) == e:
            Q.append(sub(scl(e - 1, sq(z)), scl(2 * e * a, P)))
            # A bound for the second elementary sum from one full side
            # of the forced gaps. The anchor is the extreme endpoint.
            for side in (0, 1):
                if all(0 <= pair[side] < n for pair in gg):
                    aa = [x[p[side]] for p in gg]
                    S = add(*aa)
                    anchor = aa[-1] if not side else aa[0]
                    Q.append(
                        sub(
                            P,
                            add(
                                scl(
                                    a, add(*(mul(f, g) for f, g in combinations(aa, 2)))
                                ),
                                mul(sub(S, anchor), sub(z, scl(a, S))),
                            ),
                        )
                    )
            # lower bound for variance from gaps
            terms = [sq(sub(x[j], x[i])) for (_, i), (j, _) in combinations(gg, 2)]
            Q.append(
                sub(scl(e - 1, sq(z)), add(scl(2 * e * a, P), scl(a * a, add(*terms))))
            )
    st = uniq(st)
    eq = uniq(eq)
    Q.extend(mul(a, b) for a, b in combinations_with_replacement(st, 2))
    E.extend(mul(a, b) for a in eq for b in x[1:])
    return uniq(Q), uniq(E), cnt


def verify(strict, equal, weak, certificate):
    combined = strict + equal + weak
    total = Counter()
    last = -1
    count = [0, 0, 0]
    assert certificate and certificate[0][0] < len(strict)
    for i, v in certificate:
        assert type(i) == type(v) == int and last < i < len(combined) and v
        assert v > 0 or len(strict) <= i < len(strict) + len(equal)
        count[int(i >= len(strict)) + int(i >= len(strict) + len(equal))] += 1
        last = i
        for key, value in combined[i].items():
            total[key] += v * value
    assert not any(total.values())
    assert gcd(*(v for i, v in certificate)) == 1

    return count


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


def check(w, d, k, squares, cert):
    assert type(k) == int and 0 <= k < len(w)
    assert [t for t in quadratic if w.upper().count(t) == 1] == (
        [] if d == "-" else [d]
    )
    strict, equal, size = coefficients(w, d, k)
    weak = []
    for vec in squares:
        assert len(vec) == size and all(type(a) == int for a in vec) and any(vec)
        weak.append(sq({j: t for j, t in enumerate(vec, 1) if t}))
    return verify(strict, equal, weak, cert)


def run(folder):
    def read(name):
        return json.loads((folder / (name + ".json")).read_text("ascii"))

    initial = read("orders133")
    active = {tuple(row) for row in initial}
    assert len(active) == len(initial) == 52
    data = read("simple134")
    totals = [0, 0, 0]
    peak = 0
    for r, w, d, k, squares, cert in data:
        active.remove((r, w, d))
        count = check(w, d, k, squares, cert)
        assert count[2] == len(squares)
        totals = [a + b for a, b in zip(totals, count)]
        peak = max(peak, max(abs(v) for i, v in cert))
        print(r, w, d, k, *count, len(cert))
    print(
        "Excluded",
        len(data),
        "weights",
        sum(totals),
        "strict, equality, weak",
        *totals,
        "largest",
        peak,
    )
    assert sorted(active) == list(map(tuple, read("orders134")))
    assert all(len(w) <= 8 for r, w, d in active)
    words = {w for _, w, _ in active}
    assert len(words) == len(active)
    assert all(reflect(reflect(w)) == w for _, w, _ in initial)
    pairs = {tuple(sorted([w, reflect(w)])) for w in words if reflect(w) in words}
    assert all(x != y for x, y in pairs)
    for x, y in sorted(pairs):
        print("Pair", x, y)
    for n in (6, 8):
        dist = Counter(d for r, w, d in active if len(w) == n)
        print(
            "Real marks",
            n,
            quadratic,
            *[dist[q] for q in quadratic],
            "total",
            sum(dist.values()),
        )
    print(
        "Remaining",
        len(active),
        "pairs",
        len(pairs),
        "class bound",
        len(active) - len(pairs),
    )


if __name__ == "__main__":
    run(Path(__file__).resolve().parents[1] / "data")
