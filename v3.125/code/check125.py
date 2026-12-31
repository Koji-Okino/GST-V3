"""Exact exclusion and reflection tests. Run with assertions enabled."""
import limit
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from math import comb, gcd
from cuts import root, base, groups, cuts, quadratic, contrasts, det, atom, add
from mirror import reflection

data = root / "data"
source = (data / "remaining124.json").read_bytes()
assert sha256(source).hexdigest() == "123a97d87aca9449758342595816c51ff65148633a60fde8b68e5650f146be51"
orders = json.loads(source)
assert len(orders) == len(set(map(tuple, orders))) == 38
assert 2**485 > 3**306 and 3**665 > 2**1054


def evaluations(w, d):
    """Twice the log evaluation, up to a constant common to the contrast."""
    hidden = sorted(set(quadratic) - set(w.upper()))
    slots = list(range(len(w))) + hidden
    for degree, f in contrasts:
        if degree > 1:
            continue
        U = {}
        for i in slots:
            real = isinstance(i, int)
            k = abs(f[w[i] if real else i])
            if not k:
                continue
            assert k in (1, 2, 3, 4)
            row = {('v', i): 2}
            if k > 1:
                row['3' if k == 3 else '2'] = 4 if k == 4 else 2
            for j, c in enumerate(w.upper()):
                if not f[c]:
                    row[det(i, j) if real else (i, j)] = -(1+(c in d))*(2 if real else 1)
            for c in hidden:
                if not f[c]:
                    row[(c, i) if real else det(c, i)] = -2
            U[i] = row
        yield degree, U


def rows(w, d):
    S, E, W = base(w, d)
    T = list(cuts(w, d))
    n0 = comb(len(w), 4)
    n1 = sum(1 for _ in groups(w, d))
    n2 = len(T)
    for degree, U in evaluations(w, d):
        if degree == 0:
            first, *rest = U
            E.extend(add((1, U[first]), (-1, U[j])) for j in rest)
            continue
        for z in U:
            if type(z) is not str:
                continue
            real = [i for i in U if type(i) is int]
            for i, j in combinations(real, 2):
                g = [add((1, U[z]), (2, atom(i, j))),
                     add((1, U[i]), (1, {(z, j): 1})),
                     add((1, U[j]), (1, {(z, i): 1}))]
                for k, X in enumerate(g):
                    T.append([add((1, y), (-1, X), (2, {'2': 1}))
                              for q, y in enumerate(g) if q != k])
    return S, E, W, T, (n0, n1, n2)


@lru_cache(maxsize=8192)
def upper(m, k):
    a, b = m**256, k**256
    u = ((a-1)//b).bit_length()
    assert u > 0 and (b << (u-1)) < a <= (b << u)
    return u


def check(i, tree):
    _, w, d = orders[i]
    S, E, W, T, (n0, n1, n2) = rows(w, d)
    bank = S + E + W
    stats = Counter()
    def walk(t, depth):
        assert type(t) is list and len(t) in (1, 3)
        if len(t) == 1:
            assert type(t[0]) is list and t[0]
            total = {}
            last = -1
            assert type(t[0][0][0]) is int and t[0][0][0] < len(S)
            for j, v in t[0]:
                assert type(j) is int and type(v) is int and v != 0
                assert last < j < len(bank)
                assert v > 0 or len(S) <= j < len(S) + len(E)
                for a, b in bank[j].items():
                    total[a] = total.get(a, 0) + b*v
                last = j
                stats['maximum'] = max(stats['maximum'], abs(v))
            assert not any(total.values())
            stats['weights'] += len(t[0])
            stats['leaves'] += 1
            stats['depth'] = max(depth, stats['depth'])
            return
        j, a, b = t[0]
        assert all(type(v) is int for v in (j, a, b))
        assert 0 <= j < len(T) and min(a, b) > 0 and gcd(a, b) == 1
        stats['largest_ratio_entry'] = max(stats['largest_ratio_entry'], a, b)
        stats['real' if j < n0 else 'linear' if j < n1 else 'nonreal' if j < n2 else 'mixed'] += 1
        scale = 1 if j < n1 else 2
        for side, weight in enumerate((a, b)):
            # T stores the equal-weight comparison, already including scale*log(2).
            adj = scale*(upper(a+b, weight)-256)
            bank.append(add((256, T[j][side]), (adj, {'2': 1})))
            walk(t[side+1], depth+1)
            bank.pop()
    walk(tree, 0)
    assert stats['leaves'] == 1 + sum(stats[k] for k in ['real','linear','nonreal','mixed'])
    return stats


def stream_trees(path):
    # The archive writes one complete order and its tree per line.
    with path.open('rb') as f:
        assert f.readline() == b'[\n'
        line = f.readline()
        while line.endswith(b',\n'):
            yield json.loads(line[:-2])
            line = f.readline()
        yield json.loads(line)
        assert f.read() == b']\n'


def run():
    trees = stream_trees(data / "trees125.json")
    totals = Counter()
    direct = set()
    for i, t in trees:
        assert type(i) is int and 0 <= i < len(orders) and i not in direct
        direct.add(i)
        s = check(i, t)
        print(i, *orders[i], s['leaves'], s['depth'], s['weights'])
        for k, v in s.items():
            if k in ('maximum', 'depth', 'largest_ratio_entry'):
                totals[k] = max(v, totals[k])
            else:
                totals[k] += v
    assert len(direct) == 18 and totals['leaves'] == 101008 and totals['weights'] == 6420785
    dead = set(direct)
    for i in sorted(direct):
        row, w, d = orders[i]
        if row == 2:
            j = orders.index([2, *reflection(w, d)])
            assert [2,*reflection(*orders[j][1:])] == orders[i]
            if j != i:
                assert j not in dead
                print("Reflection", i, j)
                dead.add(j)
    left = [row for i,row in enumerate(orders) if i not in dead]
    assert all(r == 2 and len(w) == 7 for r,w,d in left)
    assert left == json.loads((data/"remaining125.json").read_bytes())
    print("Totals", sorted(totals.items()))
    print("Direct", len(direct), "reflected", len(dead-direct), "remaining", len(left))
    print("Remaining pairs", sorted(Counter(d for r,w,d in left).items()))


if __name__ == '__main__':
    run()
