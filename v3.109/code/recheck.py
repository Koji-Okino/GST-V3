"""Rebuild the column lists from the split directions by exact row reduction.

No generator or pruning routine is imported. The supplied routes, incoming
digests, deletion witnesses and zero contacts serve as certificates.
"""
import limit
import sympy as s
from itertools import combinations as co, product, groupby
from functools import cache
from math import gcd
from csv import DictReader
from hashlib import sha256
from collections import defaultdict, Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]

def read(p):
    with (ROOT / (p + '.tsv')).open(encoding='ascii', newline='') as file:
        return list(DictReader(file, delimiter='\t'))

def norm(v):
    div = gcd(*v) or 1
    return tuple((t // div for t in v))

def dot(v, w):
    return sum((a * b for a, b in zip(v, w, strict=True)))
L = 'ABFGHIJKLMNO'
dig = 'ABFHIJLNO'
E = {x: tuple((int(i in a) for i in '1234')) for x, a in zip(L, '1 2 12 13 14 234 23 24 134 34 124 123'.split())}
r = {}
for A in co(L, 3):
    ns = s.Matrix([E[x] for x in A]).nullspace()
    if len(ns) == 1:
        u = ns[0]
        r[''.join((x for x in E if not (s.Matrix([E[x]]) * u)[0]))] = list(u)
assert len(r) == 45
d = {x: 1 + (x in 'FHIJLNO') for x in E}

def planes(n):
    return sorted((a for a in r if sum((d[x] for x in a)) == n))
B = planes(9)
T = planes(8)
assert B == ['ABFGJO', 'ABFHKN', 'ABFILM', 'AHIJO', 'BHJLN']
assert T == ['AJKNO', 'AJLMO', 'BGHNO', 'BHIMN', 'FHLO', 'FIJN']
# Check the indicator row and factor sets used to derive (19).
theta = (0, -1, 1, 1)
assert ''.join((x for x in E if dot(theta, E[x]) == 0)) == T[0]
assert set(B[0]) & set(B[3]) == set('AJO')
assert set(B[0]) ^ set(B[3]) == set('BFGHI')
assert set(T[0]) - set('AJO') == set('KN')
assert sum((d[x] for x in T[0])) == 8
assert s.Matrix([r[B[j]] for j in (0, 1, 3, 4)]).rank() == 4

@cache
def rank(a):
    return s.Matrix([r[x] for x in a]).rank()

@cache
def calc(c, X, k):
    """Return doubled linear solutions with their equation errors, and positive circuits at zero."""
    J = [i for i, p in enumerate(B) if c not in p]
    n = len(X)
    a = len(J) - 1
    M = s.zeros(a, n)
    Y = s.zeros(a, 3)
    for i, j in enumerate(J[1:]):
        M[i, :] = s.Matrix([[int(x in B[j]) - int(x in B[J[0]]) for x in X]])
        Y[i, :] = s.Matrix([[int(J[0] == z) - int(j == z) for z in (k, 3, 4)]])

    def pack(A):
        return tuple((tuple(map(int, row)) for row in A.tolist()))
    forms = set()
    rays = set()
    for sz in range(min(n, a + 1) + 1):
        for I in co(range(n), sz):
            A = M.extract(range(a), I)
            _, rows = A.T.rref()
            if len(rows) == sz:
                H = s.zeros(n, 3)
                if sz:
                    G = 2 * A.extract(rows, range(sz)).inv() * Y.extract(rows, range(3))
                    for j, col in enumerate(I):
                        H[col, :] = G[j, :]
                assert all((t.is_integer for t in H))
                forms.add((pack(H), pack(M * H - 2 * Y)))
            elif k == 0 and len(rows) + 1 == sz:
                u = A.nullspace()[0]
                if all((v > 0 for v in u)):
                    t = [0] * n
                    for j, x in zip(I, u * s.ilcm(1, 1, *[v.q for v in u])):
                        t[j] = int(x)
                    rays.add(norm(tuple(t)))
    return (forms, rays)

@cache
def dirs(walls):
    """Take both orientations of every pairwise intersection subject to q1 >= 0."""
    R = set()
    for a, b in co(walls, 2):
        q = norm(tuple((a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3] for i in range(3))))
        if any(q):
            if q[0] >= 0:
                R.add(q)
            if q[0] <= 0:
                R.add(tuple((-x for x in q)))
    return R

def main(w, e, am, cuts, zero=''):
    """Recreate base and extended lists, then check the recorded witnesses against each live set."""
    m = dict(zip(dig, map(int, w)))
    X = ''.join((x for x in dig if m[x]))
    n = len(X)
    C = [x + str(i + 1) for x in L if sum((x not in p for p in B)) >= 2 for i in range(min(1 if x == 'F' else 2, d[x] - m.get(x, 0) - e * (x == 'F')))]
    if am:
        C.extend((x + '1' for x in 'AB' if not m[x]))
    ix = {(c, y): 4 + i * n + j for i, c in enumerate(C) for j, y in enumerate(X)}
    z = 4 + len(ix)
    P = B.copy()

    def ok(v):
        return all((sum((t > 0 for t in v[4 + i:z:n])) <= m[x] for i, x in enumerate(X)))
    V = set()
    # k selects the unforced entry among the first three minima.
    for k in range(3):
        walls = {(1, 0, 0), (0, 1, 0), (0, 0, 1)}
        systems = []
        for i, c in enumerate(C):
            f, t = calc(c[0], X, k)
            systems.append(f)
            for H, D in f:
                walls.update((norm(u) for u in H + D if any(u)))
            for a in t:
                V.add((0,) * (4 + i * n) + a + (0,) * ((len(C) - 1 - i) * n))
        for q in dirs(frozenset(walls)):
            opts = []
            for group in systems:
                choices = set()
                for H, D in group:
                    if all((dot(u, q) == 0 for u in D)):
                        vals = tuple((dot(row, q) for row in H))
                        if min(vals) >= 0:
                            choices.add(vals)
                if not choices:
                    break
                opts.append(choices)
            else:
                h = [0] * 3 + list(q[1:])
                h[k] = q[0]
                for tup in product(*opts):
                    v = tuple((2 * (h[0] - x) for x in h[1:])) + sum(tup, ())
                    if ok(v):
                        V.add(norm(v))

    def b(v, p):
        i = P.index(p)
        return 0 if i == 0 else -v[i - 1 if i <= 4 else z + i - 5]
    ref = {c: next((p for p in B if c[0] not in p)) for c in C}

    @cache
    def weights(c, p):
        u = ref[c]
        return [(ix[c, y], int(y in u) - int(y in p)) for y in X if (y in u) != (y in p)]

    def W(v, c, p):
        return b(v, ref[c]) + sum((v[i] * t for i, t in weights(c, p)))
    # Append the new residual coordinate only after imposing the score constraints.
    for stage, t in enumerate('0' + cuts.replace('_', '')):
        if stage:
            p = T[int(t) - 1]
            outside = [c for c in C if c[0] not in p]
            assert len(outside) >= 2
            R = set()
            for exc in outside:
                other = [c for c in outside if c != exc]
                U = V
                for c in other[1:] + [exc]:
                    F = [(v, W(v, c, p) - W(v, other[0], p)) for v in U]
                    U = {v for v, a in F if a == 0 or (c == exc and a > 0)}
                    for u, g in F:
                        if g <= 0:
                            continue
                        for v, h in F:
                            if h < 0:
                                w0 = tuple((g * t - h * s for t, s in zip(v, u)))
                                if any(w0) and ok(w0):
                                    U.add(norm(w0))
                for v in U:
                    R.add(v + (-W(v, other[0], p),))
            P.append(p)
            V = R
        V = sorted(V)
        if not zero:
            assert len(V) == [47, 50, 62][stage]
            if stage == 2:
                assert sum((v[ix['G1', 'I']] > 0 for v in V)) == 6 and sum((v[ix['M1', 'I']] > 0 for v in V)) == 4
                assert V == [tuple((int(y) for y in row.values())) for row in read('results/square62')]
                for v in V:
                    assert not any(v[:4])
                    u = lambda x, y: v[ix[x + '1', y]]
                    assert u('G', 'I') <= min(u('G', 'H'), 2 * u('G', 'B')) and u('M', 'I') <= 2 * u('M', 'B')
                print('Square case: 47, 50 and 62 columns. All inequalities in (18) hold.')
            continue
        tab = stages.pop((w, stage))
        assert len(V) == int(tab['incoming']), (w, stage, len(V), tab['incoming'])
        assert sha256(''.join(('\t'.join(map(str, v)) + '\n' for v in V)).encode()).hexdigest() == tab['sha256_incoming'], (w, stage)
        limits = {x: m[x] for x in X} | {p: 1 for p in P[5:]}
        supports = []
        for v in V:
            h = {x: {c for c in C if v[ix[c, x]] > 0} for x in X}
            for p in P[5:]:
                h[p] = {c for c in C if c[0] not in p and W(v, c, p) > b(v, p)}
                assert all((W(v, c, p) >= b(v, p) for c in C if c[0] not in p))
            supports.append(h)
        live = set(range(len(V)))
        events = logs.pop((w, stage), [])
        counts['stages'] += 1
        counts['incoming'] += len(V)
        counts['deletions'] += len(events)
        # A round uses the same live set for all tests until the final subtraction.
        for rnd, G in groupby(events, lambda row: int(row['round'])):
            deleted = set()
            for row in G:
                i = int(row['index'])
                assert i in live and i not in deleted
                deleted.add(i)
                h = supports[i]
                v = V[i]
                c, p = (row['mark_or_e'], row['target'])
                if not rnd:
                    assert row['test'] == 'quota' and any((len(h[x]) > limits[x] for x in h))
                    continue
                keys = X if row['test'] == 'A' else limits
                pool = [j for j in live if all((len(h[x] | supports[j][x]) <= limits[x] for x in keys))]
                assert i in pool
                if row['test'] == 'A':
                    assert c == 'e' and p in P[5:] or (c in C and p in r and (c[0] not in p))
                    value = lambda v: max(0, *v[:4]) + (b(v, p) if c == 'e' else W(v, c, p))
                    assert value(v) < 0 and max((value(V[j]) for j in pool)) <= 0
                else:
                    qs = tuple(row['span_rows'].split(','))
                    assert row['test'] == 'B' and c in C and (p in P)
                    assert rank(qs) == rank(qs + (p,))
                    lo = {x: int(x == c[0]) for x in L}
                    hi = lo.copy()
                    if c[0] == 'F':
                        hi['F'] = 2
                    for x in h:
                        if len(x) > 1:
                            lo[x] = int(c in h[x])
                            hi[x] = int(not h[x] if c[0] in x else any((c in supports[j][x] for j in pool)))
                        else:
                            a = 2 if e and x == 'F' else 1
                            lo[x] += a * (c in h[x])
                            if any((c in supports[j][x] for j in pool)):
                                hi[x] += a * (m[x] - len(h[x] - {c}))
                    for q in qs:
                        assert q in P and p != q and all((b(V[j], q) >= b(V[j], p) for j in pool))
                        if b(v, q) == b(v, p):
                            assert lo.get(q, 0) + sum((lo[x] for x in q if x not in p)) > hi.get(p, 0) + sum((hi[x] for x in p if x not in q))
            live -= deleted
        V = [V[j] for j in sorted(live)]
        assert len(V) == int(tab['outgoing'])
    if zero:
        assert V and all((v[ix[tuple(zero.split('.'))]] == 0 for v in V))
        counts['routes'] += 1
main('111222200', 1, False, '56')
for n in (11, 12):
    words = {r['motion_ABFHIJLNO']: int(r['epsilon']) for r in read('results/' + ('remaining138' if n == 11 else 'initial12'))}
    counts = Counter()
    stages = {(r['word'], int(r['stage'])): r for r in read(f'results/stages{n}')}
    logs = defaultdict(list)
    for rr in read(f'results/deletions{n}'):
        logs[rr['word'], int(rr['stage'])].append(rr)
    for route in read(f'data/routes{n}'):
        w = route['word']
        mi = ''.join((w[i] for i in [1, 0, 2, 5, 6, 3, 4, 8, 7]))
        assert words[w] == words[mi]
        main(w, words.pop(w), route.get('allmarks') == '1', route['cuts'], route['zero'])
        if mi != w:
            words.pop(mi)
    assert not logs and (not stages)
    if n == 11:
        assert words == {'111222200': 1}
    else:
        assert set(words) == {r['motion_ABFHIJLNO'] for r in read('results/remaining59')}
    assert tuple((counts[x] for x in ('stages', 'incoming', 'deletions', 'routes'))) == ((173, 10991, 2472, 69) if n == 11 else (159, 18694, 7430, 42))
    print('m =', n, counts['stages'], 'stages,', counts['incoming'], 'columns,', counts['deletions'], 'witnesses and', counts['routes'], 'zero contacts.')
