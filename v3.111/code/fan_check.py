"""Exact local subdivision and resultant certificate for word 111212221.

Run without -O. The optional --lex switch uses lexicographic initial
order in place of the three stored permutations and still requires
the complete sorted table to match.
"""
import limit
import sys
from collections import Counter
from functools import cache
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
from contacts import dirs, system, dotrow, dot, planes, res
from local import der_rows, eliminate, check2

BASE = Path(__file__).resolve().parents[1]


def section(C, h, bit):
    """Intersect the current pointed cone with h >= 0, appending a slack."""
    positive, negative, D = [], [], {}
    for v, x in zip(C, h, strict=True):
        if x > 0:
            positive.append((v, x))
            D[v] = C[v] | bit
        elif x < 0:
            negative.append((v, -x))
        else:
            D[v] = C[v]
    # Supports include all earlier positive slacks. Test two-faces in the
    # nonnegative orthant with the defining homogeneous equations imposed.
    for p, a in positive:
        for q, b in negative:
            mask = C[p] | C[q]
            if any(r != p and r != q and t | mask == mask for r, t in C.items()):
                continue
            v = tuple(b*x + a*y for x, y in zip(p, q, strict=True))
            g = gcd(*v)
            D[tuple(x//g for x in v)] = mask
    return D


def refine(c, initial, rows, terms, vec, order):
    """Columns are the primitive extreme rays on this single mark."""
    assert all(type(j) == int for j in order)
    assert sorted(order) == list(range(len(initial)))
    cols = [sorted(initial)[i] for i in order]
    start = {v: sum(1 << j for j, x in enumerate(v) if x) for v in cols}
    n = len(cols[0])
    extra = len(terms)  # index of the constant zero bound

    @cache
    def f(v):
        return tuple(dot(v, r) for r in rows) + (0,)

    @cache
    def spans(j, H):
        a = [vec[k] for k in H]
        return eliminate(a) == eliminate(a + [vec[j]])

    @cache
    def violations(v):
        p = f(v)
        out = []
        for j, (_, _, need) in enumerate(terms):
            if need or p[j] <= 0:
                continue
            H = tuple(k for k in range(extra) if p[k] < p[j])
            if not spans(j, H):
                continue
            for k in sorted(H, key=lambda i: -p[i]):
                reduced = tuple(a for a in H if a != k)
                if spans(j, reduced):
                    H = reduced
            out.append((j, H + (extra,)))
        return out

    def branches(C, j, H):
        # At least one f_k - f_j must be nonnegative. Discard impossible
        # branches for nonzero vectors, then dominated branches.
        cand = []
        for k in H:
            diff = tuple(f(u)[k] - f(u)[j] for u in C)
            if all(x < 0 for x in diff):
                continue
            if any(all(x <= y for x, y in zip(diff, h)) for h in cand):
                continue
            cand = [h for h in cand if not all(y <= x for x, y in zip(diff, h))]
            cand.append(diff)
        return cand

    seen, rays, counts = set(), set(), Counter()

    def visit(C, depth):
        if not C:
            return
        key = frozenset(C)
        if key in seen:
            return
        seen.add(key)
        best = pick = None
        for v in C:
            for j, H in violations(v):
                cand = branches(C, j, H)
                cost = sum(2 + sum(x > 0 for x in h) for h in cand)
                if best is None or cost < best:
                    best, pick = cost, cand
        if pick is None:
            rays.update(C)
            counts[-1] += 1
            return
        counts[len(pick)] += 1
        for h in pick:
            visit(section(C, h, 1 << (n + depth)), depth + 1)

    visit(start, 0)
    print(c, 'initial', len(start), 'cones', len(seen), 'terminal', counts[-1],
          'rays', len(rays), 'branches', sorted((i, v) for i, v in counts.items() if i >= 0))
    return rays, (len(seen), counts[-1], len(rays))


def final_scores(s, columns, cert, output=None):
    key = s['key']
    first = {y: next(i for i, (d, z) in enumerate(key) if z == y) for y in s['labels']}
    assert cert['H'] == [['B', 1544]] and type(cert['H'][0][1]) == int
    assert all((c, y) in key and type(t) == int for c, y, t in cert['Z'])
    assert s['eps'] == 1 and planes[res.index('W')] == 'FHLO'
    assert all(y in s['ys'] and y not in 'FHLO' for y in 'ABI')
    for (x, y), t in cert['R']:
        assert x in s['ys'] and (y in s['ys'] or (y == 'W' and x in 'ABI'))
        assert x != y and type(t) == int and t > 0

    def multiplicity(y):
        return 2 if y == 'F' else 1

    def degree(y):
        return multiplicity(y)*s['cap'][y]

    def score(v):
        u = dict(zip(key, v, strict=True))
        h = {y: v[i] for y, i in first.items()}
        total = 1544*h['B'] + sum(t*(u[c, y] - h[y]) for c, y, t in cert['Z'])
        for (x, y), t in cert['R']:
            contact = sum(min(multiplicity(y)*u.get((c, x), 0),
                              multiplicity(x)*u.get((c, y), 0)) for c in s['marks'])
            total += t*(degree(x)*h[y] + degree(y)*h[x] - contact)
        return total

    vals = [score(v) for v in columns]
    assert max(vals) <= 0
    print('Columns', len(vals), 'zeros', vals.count(0), 'range', min(vals), max(vals))
    print('SHA-256 sorted columns', sha256(json.dumps(sorted(columns), separators=(',', ':')).encode('ascii')).hexdigest())
    print('Verified', len(cert['Z']), 'differences and', len(cert['R']), 'resultant terms. Positive term: 1544 h_B.')
    assert len(vals) == 549 and vals.count(0) == 47 and len(cert['R']) == 10 and len(cert['Z']) == 21
    rows = ['index\tscore\tpositive_coordinates']
    for i,(v,q) in enumerate(zip(columns,vals,strict=True)):
        terms = " ".join(c+"."+y+"="+str(a) for (c,y),a in zip(key,v) if a)
        rows.append(f'{i}\t{q}\t{terms}')
    content = ('\n'.join(rows)+'\n').encode('ascii')
    if output is not None:
        with Path(output).open('xb') as file:
            file.write(content)
    else:
        assert content==(BASE/'results/final549.tsv').read_bytes()
    return vals


def verify(s, raw, pairs, cert, lex=False, output=None):
    assert s['word'] == '111212221' and len(raw) == 187 and len(pairs) == 123
    assert s['marks'] == ['G1', 'I1', 'K1', 'M1', 'O1']
    assert set(cert['order']) == {'G1', 'K1', 'M1'}
    key = s['key']
    assert min(s['cap'].values()) >= 1
    # An extreme ray confined to one mark automatically respects capacities.
    pure = {c: set() for c in s['marks']}
    for v in raw.values():
        loc = {c for (c, y), x in zip(key, v, strict=True) if x}
        if len(loc) == 1:
            pure[loc.pop()].add(v)
    assert set().union(*pure.values()) == set(pairs.values())
    assert [len(pure[c]) for c in s['marks']] == [27, 27, 27, 23, 19]
    assert all(len({dot(v, dotrow(row)) for row in s['top']}) == 1 for v in pairs.values())
    print('All 123 surviving columns are exactly the initial single-mark columns.')
    columns = set()
    stats = {}
    for c in s['marks']:
        terms, vec = der_rows(s, c)
        outside = set(pairs.values()) - pure[c]
        assert all(dot(v, dotrow(row)) == 0 for _, row, _ in terms for v in outside)
        if c not in cert['order']:
            columns.update(pure[c])
            continue
        idx = [i for i, (d, y) in enumerate(key) if d == c]
        initial = [tuple(v[i] for i in idx) for v in pure[c]]
        rows = [dotrow(tuple(row[i] for i in idx)) for _, row, _ in terms]
        order = list(range(len(initial))) if lex else cert['order'][c]
        out, stats[c] = refine(c, initial, rows, terms, vec, order)
        for ray in out:
            v = [0]*len(key)
            for i, x in zip(idx, ray, strict=True):
                v[i] = x
            columns.add(tuple(v))
    print('All derivative bounds vanish on columns of other marks.')
    if lex:
        assert stats == {'G1': (566, 95, 32), 'K1': (843, 141, 37), 'M1': (29459, 3327, 434)}
    else:
        assert stats == {'G1': (567, 95, 32), 'K1': (843, 141, 37), 'M1': (29453, 3330, 434)}
    assert len(columns) == 549
    return final_scores(s, sorted(columns), cert, output)


def main(path):
    s = system('111212221')
    raw, _, _ = dirs(s)
    loops, _ = check2(s, raw, False)
    pairs, _ = check2(s, loops, True)
    assert len(loops) == 124
    lex = sys.argv[1:] == ['--lex']
    assert len(sys.argv) <= 2
    output = None if lex or len(sys.argv)==1 else sys.argv[1]
    verify(s, raw, pairs, json.loads(path.read_text('ascii')), lex, output)


if __name__ == '__main__':
    main(BASE/'data/cert123.json')
