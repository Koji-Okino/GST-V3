"""Local audit for Section 5. No allocation or traversal search.

Reconstruct all transitions from the orders of the ten differences.
For each admitted transition, evaluate the leading bracket of (37) at
rational representatives of the retained sign regions. This checks the
implementations under the local hypotheses in the paper.
"""
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
from fractions import Fraction
from itertools import combinations, permutations, product

forward = run_path(str(here / "boundary188.py"))
reverse = run_path(str(here / "reverse188.py"))
labels = "12345"
edges = tuple(map("".join, combinations(labels, 2)))
blocks = dict(B=(1, 1), C=(2, 2), D=(2, 1), X=(3, 1), Y=(3, 2),
              L=(1, 1), U=(2, 1))


def cases():
    # The flag means membership in K at S, or the single distinguished
    # occurrence of a missing label at T.
    yield "Z", "", "", False
    for i in labels:
        for kind in "SRW":
            yield kind, i, "", False
        yield "S", i, "", True
        for triple in combinations(labels.replace(i, ""), 3):
            for kind in "FJT":
                yield kind, i, "".join(triple), False
            yield "T", i, "".join(triple), True
    for a in edges:
        for kind in "BCDXY":
            yield kind, a, "", False
        for b in edges:
            if set(a).isdisjoint(b):
                yield "U", a, b, False
                if a < b:
                    yield "L", a, b, False


def local(o, s, P, kind, a, b, flag):
    # f holds limiting values in a normalized frame of slope sign eps.
    # B,U are the leading b_1,u after multiplying by |t|^m for t<0.
    eps, m, psi_order = 1, 1, 0
    skip = set()
    if kind == "Z":
        return (o, -s, P), dict.fromkeys(edges, (0, 0))
    if kind in blocks:
        ends = {frozenset(o[:2]), frozenset(o[3:])}
        if s > 0 or frozenset(a) not in ends or (b and frozenset(b) not in ends):
            return None
        k, l = blocks[kind]
        psi_order = k + l if b else k
        if o[0] not in a:
            k, l = l, k
        left = 2 if b or o[0] in a else 3
        right = 2 if b else 5 - left
        f = {i: 0 if i in o[:left] else 1 if i in o[-right:]
             else Fraction(k, k + l) for i in labels}
        B, U = -k, -(k + l)

        def order(i, j):
            return (k if f[i] == 0 else l) if f[i] == f[j] else 0
    else:
        if a not in (o[0], o[-1]):
            return None
        eps = 1 if a == o[-1] else -1
        if kind == "T":
            if flag and (s < 0 or P != eps):
                return None
            x = -3 * s
            f = {i: 1 if i == a else 0 if i in b else Fraction(1, x) for i in labels}
            B, U, psi_order = -1, -x, 3
            if s < 0:
                skip = {frozenset((a, i)) for i in b}

            def order(i, j):
                return int(f[i] == f[j])
        else:
            f = {i: int(i == a) for i in labels}
            h = 2 if kind in "WJ" else 1
            psi_order = 3 * (h + int(bool(b)))
            if b and max(map(o.index, b)) - min(map(o.index, b)) != 2:
                return None
            if kind in "SR":
                if flag and (s < 0 or P != eps):
                    return None
                if (kind == "R" or s < 0) and P != -eps:
                    return None
                p = 0 if kind == "R" else 3 if s < 0 else -3 if P == eps else Fraction(-1, 2)
                B, U = -1, -p
                if p > 0:
                    skip = {frozenset((a, i)) for i in labels if i != a}
            else:
                if P != eps * s:
                    return None
                m = h + int(bool(b))
                B, U = 0, s

            def order(i, j):
                return 0 if a in (i, j) else h + int(i in b and j in b)
    values = [eps * f[i] for i in o]
    if values != sorted(values):
        return None
    rank = dict.fromkeys(labels, 0)
    samples = {}
    for i, j in edges:
        high = o.index(i) > o.index(j)
        v = order(i, j)
        rank[i if high ^ bool(v % 2) else j] += 1
        bracket = -2 * B + U * (3 * (f[i] + f[j]) - 2)
        if not bracket:
            assert m == 1 and v == 0
        signed = eps * (1 if high else -1) * bracket
        sample = 0 if frozenset((i, j)) in skip else int(signed > 0) - int(signed < 0)
        samples[i + j] = (m - v if bracket else 0, sample)
    assert sorted(rank.values()) == list(range(5))
    u_order = 0 if kind == "R" else m
    return ("".join(sorted(labels, key=rank.get)), s * (-1)**u_order,
            P * (-1)**psi_order), samples


def mask(word):
    return sum(1 << (int(i) - 1) for i in word)


def pack(o, s, P):
    bits = sum(reverse["BITS"][mask(e)] for e in edges if o.index(e[0]) > o.index(e[1]))
    return bits | (reverse["U"] if s > 0 else 0) | (reverse["PS"] if P > 0 else 0)


def check():
    variants = list(cases())
    assert len(variants) == len(set(variants)) == 196
    tested = admitted = sampled = 0
    for order in permutations(labels):
        o = "".join(order)
        for s, P in product((-1, 1), repeat=2):
            state = pack(o, s, P)
            for c, a, b, flag in variants:
                tested += 1
                symbol = c + a + b
                event = (c, mask(b), mask(a)) if c == "T" else (c, mask(a), mask(b))
                key = a if c == "S" and flag else ""
                missing = a if c == "T" and flag else ""
                expected = local(o, s, P, c, a, b, flag)
                step = forward["transit"](o, s, P, symbol, key, missing)
                ok = reverse["incoming"](state, event, mask(key), (mask(missing),))
                assert ok == (step is not None) == (expected is not None)
                if not ok:
                    continue
                admitted += 1
                target, checks = expected
                assert step == target and pack(*target) == state ^ reverse["toggle"](event)
                for edge, (degree, sign) in checks.items():
                    sampled += 1
                    pole, zero = forward["orders"](symbol, edge)
                    assert pole - zero == degree == reverse["order"](event, mask(edge))
                    assert forward["incoming"](o, s, P, symbol, edge) == sign
                    assert reverse["sample"](event, state, mask(edge)) == sign
    assert (tested, admitted, sampled) == (94080, 8640, 86400)
    print(tested, "transitions checked,", admitted, "admitted")
    print(sampled, "edge orders and incoming sample decisions matched")


if __name__ == "__main__":
    check()
