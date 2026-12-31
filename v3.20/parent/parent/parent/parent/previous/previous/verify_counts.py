"""Verify the two complete covers, the fixed-pool optimum and the deletion result."""
from functools import cache
from itertools import combinations
from model import I, M, F, DROP, read, compare, records, ALL, H


def positions(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m -= b


def bits(a):
    return sum(1 << i for i in set(a))


def reduce_edges(e):
    small = []
    for x in sorted(set(e), key=lambda t: (t.bit_count(), t)):
        if not any(t & x == t for t in small):
            small.append(x)
    return tuple(small)


def minima(sets):
    root = reduce_edges(map(bits, sets))

    def branch(e):
        choices = [1 << i for i in positions(e[0])]
        x = max(choices, key=lambda v: sum(bool(v & a) for a in e))
        return x, tuple(a for a in e if not x & a), reduce_edges(a & ~x for a in e)

    @cache
    def dp(e):
        if not e:
            return 0, 1
        if not e[0]:
            return 1000, 0
        _, yes, no = branch(e)
        a, p = dp(yes)
        b, q = dp(no)
        m = min(1 + a, b)
        return m, (p if 1 + a == m else 0) + (q if b == m else 0)

    def enumerate_best(e):
        if not e:
            yield 0
            return
        if not e[0]:
            return
        x, yes, no = branch(e)
        m = dp(e)[0]
        if dp(yes)[0] + 1 == m:
            for a in enumerate_best(yes):
                yield x | a
        if dp(no)[0] == m:
            yield from enumerate_best(no)

    cost, n = dp(root)
    values = sorted(tuple(positions(x)) for x in enumerate_best(root))
    assert n == len(values) == len(set(values))
    assert all(len(a) == cost for a in values)
    nodes = dp.cache_info().misses
    dp.cache_clear()
    return cost, values, nodes


def catalogue_check(rows, use):
    assert set(range(21)) <= use
    E = [set(rows[j][2]) for j in sorted(use - set(range(21)))]
    k, hits, nodes = minima(E)
    assert k == 17 and len(hits) == 204
    assert {frozenset(I | set(x)) for x in hits} == set(map(frozenset,F))
    return dict(records=len(use), extra_edges=len(E), minimum_extension=k,
                winners=len(hits), residual_problems=nodes)


def private(old):
    data = read("evidence/private72.json")
    forced = set(range(72)) - DROP
    assert {int(j) for j in data} == forced
    for j, query in data.items():
        q = set(query)
        assert q <= ALL and len(q) == len(query) <= 38
        assert [i for i, r in enumerate(old) if q.isdisjoint(r[2])] == [int(j)]
        if int(j) != 20:
            assert 139 in q and len(q - {139}) <= 37
    return len(forced)


def deletion_queries():
    return set(frozenset(a - {c}) for a in F for c in a)


def deletion_check(rows, bank):
    Q = deletion_queries()
    acceptable = [{i for i, r in enumerate(rows) if q.isdisjoint(r[2])} for q in Q]
    cost, sets, nodes = minima(acceptable)
    assert cost == 40 and len(sets) == 128
    assert all(20 in s for s in sets)
    compare("evidence/deletion_designs" + str(bank) + ".json", sets)
    chosen = sets[0]
    data = [[next(i for i in chosen if (s - {c}).isdisjoint(rows[i][2]))
             for c in sorted(s)] for s in F]
    for s, row in zip(F, data):
        for c,i in zip(sorted(s), row):
            assert s.intersection(rows[i][2]) == {c}
            assert rows[i][1] == (7 if c == 139 else 6)
    if bank == 66:
        compare("evidence/deletion_index.json", data)
    return dict(records=bank, minimum=cost, optimum_subsets=len(sets),
                best_example=chosen, residual_problems=nodes)


def packing():
    pack = read("evidence/deletion_pack.json")
    assert len(pack) == 10
    assert all(0 <= i < len(F) and c in F[i] - M for i,c in pack)
    ids = [(0,c) for c in sorted(M)] + [tuple(row) for row in pack]
    qs = [F[i] - {c} for i,c in ids]
    for x,y in combinations(qs,2):
        assert any(s <= x | y for s in F)
    return len(qs)


def check():
    new, old = records(), records(True)
    assert new[:21] == old[:21]
    a = catalogue_check(new, set(range(66)))
    b = catalogue_check(old, set(range(72)) - DROP)
    c = private(old)
    d = packing()
    full = deletion_queries()
    six = {frozenset(s - {c,139}) for s in F for c in s - {139}}
    assert (len(full),len(six)) == (7072,6868)
    sub = [deletion_check(new,66),deletion_check(old,72)]
    return dict(new=a, retained=b, forced_old=c, old_adequate_subsets=2**len(DROP),
                common_exact_records=sum(r in old for r in new), deletion_packing=d,
                deletion_distinct_38=len(full), deletion_distinct_37=len(six),
                deletion_occurrences_38=204*38, deletion_occurrences_37=204*37,
                deletion_optima=sub)


if __name__ == "__main__":
    r = check()
    compare("counts.json",r)
    print(r)
