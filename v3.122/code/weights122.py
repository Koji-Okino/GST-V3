"""Reconstruct (50)-(74) from the 18 input words and the original integer weights.

Usage: python3 -B weights122.py path/to/data
Only the standard library and four JSON files plus orbits.tsv are used.
Coefficient rows use the archived indexing conventions. The two chart
coordinates are substituted before evaluating products. Cubics are
reduced in the weighted sum, using (60) for each absent quadratic.
"""
from collections import Counter
from itertools import product, pairwise
from math import gcd
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

QUADS = 'FHIJLNO'
BLOCKS = dict(zip('ABFGHIJKLMNO', '1 2 12 13 14 15 23 24 25 34 35 45'.split()))
CONTRASTS = {}
for v in product(range(-2, 3), repeat=5):
    if sum(v) or gcd(*v) != 1 or next(j for j in v if j) < 0:
        continue
    b = {k: sum(v[int(i)-1] for i in block) for k, block in BLOCKS.items()}
    CONTRASTS[v] = b, 9 - sum(1 + (k in QUADS) for k in b if not b[k])
assert len(CONTRASTS) == 165


# Sparse commutative polynomials. A monomial is a sorted tuple of integers.
def add(*terms):
    out = Counter()
    for scale, poly in terms:
        for mono, c in poly.items():
            out[mono] += scale*c
    return {m: v for m, v in out.items() if v}


def times(a, b):
    out = Counter()
    for i, u in a.items():
        for j, v in b.items():
            out[tuple(sorted(i+j))] += u*v
    return {m: c for m, c in out.items() if c}


ONE = {(): 1}


def var(i):
    return {(i,): 1}


def interval_sides(case, j):
    # Pairs (constant, slope) for nonpositive bounds on U_j.
    if case != 3:
        if j == case:
            return [(0, 1)]
        if j == (case+1) % 3:
            return [(2, -1)]
    return [(0, -1), (-2, 1)]


class Charts:
    def __init__(self, word, doubles, q, r):
        self.w = word
        self.names = word.upper()
        self.d = doubles
        self.q, self.r = map(self.names.index, (q, r))
        self.marks = [i for i in range(len(word)) if i not in (self.q, self.r)]
        self.hidden = [k for k in QUADS if k not in self.names]
        self.labels = self.marks + self.hidden + ['T']
        self.a, self.e, self.powers, self.deg2 = self.one_axis(self.q, self.r)
        self.b, self.f, powers, _ = self.one_axis(self.r, self.q)
        assert [(t, z, p if t == 2 else 0, l) for t,z,p,l in self.powers] == [
            (t, z, p if t == 2 else 0, l) for t,z,p,l in powers]

    def one_axis(self, pole, origin):
        n = len(self.w)
        slots = [(pole+i) % n for i in range(n+1)]
        def vec(c):
            return tuple(c.get(k, 0) for k in self.labels)
        lt = {vec({i: 1, j: -1}) for i,j in pairwise(slots[1:-1])}
        eq, powers, deg2 = set(), set(), []
        for contrast, (b, degree) in CONTRASTS.items():
            if not b[self.names[pole]]:
                continue
            invisible = {k for k in b if b[k] == 0}
            coeff = {'T': 1}
            for k in self.marks:
                if self.names[k] in invisible:
                    coeff[k] = -2 if self.names[k] in self.d else -1
            for k in self.hidden:
                if k in invisible:
                    coeff[k] = -1
            z = vec(coeff)
            # The sign of an invisible monic factor is (-1) to the power
            # of its real multiplicity strictly to the right of this point.
            # Absent pairs and doubled marks never change this sign.
            visible = {}
            for j, i in enumerate(slots):
                if self.names[i] in invisible:
                    continue
                right = sum(self.names[k] in invisible and self.names[k] not in self.d
                            for k in slots[j+1:])
                flips = right + self.w[i].islower() + (pole+j >= n)
                visible[j] = (-1)**flips * b[self.names[i]]
            gaps = [(i,j) for i,j in pairwise(visible) if visible[i]*visible[j] < 0]
            assert degree >= len(gaps) and (degree-len(gaps)) % 2 == 0
            if degree == 0:
                eq.add(z)
            elif len(gaps) == degree:
                for end, sign, forbidden in [(0, 1, 0), (1, -1, n)]:
                    if all(pair[end] != forbidden for pair in gaps):
                        bounds = vec(Counter(slots[pair[end]] for pair in gaps))
                        lt.add(tuple(sign*(x-y) for x,y in zip(bounds,z)))
            if degree in (1,2) and self.names[origin] not in invisible:
                zero = slots.index(origin)
                def preceding(k):
                    return sum(j <= k for _, j in gaps)
                neg = preceding(zero)
                powers.add((degree, z, (-1)**neg, len(gaps)))
                if degree == 2:
                    signs = {i: (1 if j > zero else -1)*(-1)**preceding(j)
                             for j,i in enumerate(slots) if j in visible and i in self.marks}
                    deg2.append((contrast, z, signs, neg, len(gaps)))
        return list(map(sorted, [lt, eq, powers])) + [deg2]

    def build(self, x, y, mask, axis=None, weights=None):
        def linear(z, coord):
            return add(*[(a, coord[i]) for a,i in zip(z, self.labels) if a])
        left = [linear(z, x) for z in self.a]
        right = [linear(z, y) for z in self.b]
        C = times(x[0], y[0])
        strict = [times(l, r) for l in left for r in right]
        weak = []
        equal = [times(linear(z, x), y[i]) for z in self.e for i in self.labels]
        equal += [times(x[i], linear(z, y)) for z in self.f for i in self.labels]
        equal += [add((1,times(x[i],y[i])), (-1,C)) for i in self.marks[1:]]
        choices = []
        for k in self.hidden:
            uv = times(x[k], y[k])
            strict.append(add((1,uv), (-4,C)))
            weak.append(add((-1,uv)))
            if axis is None:
                sides = {i: 1 if (i-self.q)%len(self.w) > (self.r-self.q)%len(self.w)
                         else -1 for i in self.marks}
                choices.append((x[k], y[k], sides, 1))
        for t,z,eps,l in self.powers:
            uv = times(linear(z, x), linear(z, y))
            if t == 1:
                equal.append(add((1,uv),(-1,C)))
            else:
                weak.append(add((-eps,uv)))
                if axis is not None and eps == 1 and l == 2:
                    strict.append(add((4,C),(-1,uv)))
        if axis is not None:
            # In Y the absent sum is U_(axis+1) - 2.
            A, B = [], []
            for k, c in zip(self.hidden, mask):
                if c == -1:
                    continue
                A.extend(add((a,ONE),(b,x[k])) for a,b in interval_sides(c,axis))
                B.extend(add((a+2*b,ONE),(b,y[k])) for a,b in interval_sides(c,(axis+1)%3))
            for L,R in [(A,right), (left,B), (A,B)]:
                weak.extend(times(u,v) for u in L for v in R)
        else:
            def evaluations(u, v, signs, delta):
                for i in self.marks:
                    if i in signs:
                        c = delta*signs[i]
                        yield i, add((c,times(x[i],v)),(c,times(u,y[i])),(-c,times(u,v)))
            for contrast,z,signs,neg,l in self.deg2:
                u, v = linear(z, x), linear(z, y)
                if l == 2 and neg != 1:
                    strict.append(add((4,C),(-1,times(u,v))))
                    for i, row in evaluations(u,v,signs,neg-1):
                        if self.w == 'AoGkNfNbHM' and contrast == (1,1,-1,0,-1) and self.names[i] == 'M':
                            assert len(strict) == 434 and neg == 2 and signs[i] == -1
                            assert dict(weights)[434] == 6870
                            self.example_checked = True
                        strict.append(row)
                else:
                    choices.append((u,v,signs,(-1)**neg))
            assert len(choices) == len(mask)
            for (u,v,signs,eps), code in zip(choices, mask):
                if code == -1:
                    continue
                sigma = (-1)**code
                delta = -eps*sigma
                weak.extend(add((-sigma,times(u,r))) for r in right)
                weak.extend(add((-delta,times(l,v))) for l in left)
                weak.extend(row for _,row in evaluations(u,v,signs,delta))
        return strict, weak, equal


def verify(groups, weights, reductions):
    strict, weak, equal = groups
    rows = strict + weak + equal
    assert weights and gcd(*(a for _,a in weights)) == 1
    last = -1
    out = Counter()
    for k,a in weights:
        assert type(k) is type(a) is int and a and last < k < len(rows)
        assert k >= len(strict)+len(weak) or a > 0
        for mono, entry in rows[k].items():
            out[mono] += a*entry
        last = k
    assert weights[0][0] < len(strict)
    for ids in reductions:
        scale = out.pop(ids, 0)
        out[()] += 4*scale
        for j,i in enumerate(ids):
            out[(i,)] -= 2*scale
            out[tuple(sorted((i,ids[j-1])))] += scale
    assert not any(out.values()), [(m,c) for m,c in out.items() if c][:5]


def cyclic(pairs, mask, weights):
    common = [i for i in pairs[0].labels if all(i in p.labels for p in pairs)]
    def slot(j,k):
        return j*len(common)+common.index(k)
    rows = [[], [], []]
    for h,p in enumerate(pairs):
        x, y = {}, {}
        for i in p.labels:
            x[i] = var(slot(h,i)) if i in common else ONE
            shift = 9 if i == 'T' else 2 if i in p.hidden else 1
            before = var(slot((h+1)%3,i)) if i in common else {}
            y[i] = add((1,before),(-shift,ONE))
        for group,part in zip(rows, p.build(x,y,mask,h)):
            group.extend(part)
    start = len(rows[0])+len(rows[1])
    ids = []
    assert len(mask) == len(pairs[0].hidden)
    for k,c in zip(pairs[0].hidden,mask):
        if c != -1:
            idx = tuple(slot(j,k) for j in range(3))
            ids.append(idx)
            sides = [[add((-a,ONE),(-b,var(i))) for a,b in interval_sides(c,j)]
                     for j,i in enumerate(idx)]
            rows[1].extend(times(times(l,m),r) for l,m,r in product(*sides))
    verify(rows,weights,ids)
    return any(start <= k < len(rows[0])+len(rows[1]) for k,_ in weights)


def values(p, mask, weights):
    coords = [{k: var(2*j+h) for j,k in enumerate(p.labels)} for h in range(2)]
    verify(p.build(*coords,mask,weights=weights),weights,[])


def run(data):
    def get(name):
        return json.loads((data/(name+'.json')).read_text(encoding='ascii'))
    seeds = {int(r[0]): r[2] for r in (s.split() for s in
             (data/'orbits.tsv').read_text().splitlines()[1:])}
    initial = get('three_left')
    remaining = set(map(tuple,initial))
    assert len(remaining) == len(initial) == 18
    for i,w,d in remaining:
        assert ''.join(c for c in w if c.upper() not in d) == seeds[i]
        assert len(set(d)) == len(d) == 3 and all(w.upper().count(c)==1 and c in QUADS for c in d)
    for name, base, expected in [('cyclic122',4,(106,1600,28288755313068)),
                                 ('values122',2,(26,512,502872))]:
        total = covered = largest = 0
        by_word = []
        for i,w,d,*poles,leaves in get(name):
            remaining.remove((i,w,d))
            if base == 4:
                assert not poles
                ordered = [c for c in w.upper() if c in d]
                charts = [Charts(w,d,ordered[j],ordered[(j+1)%3]) for j in range(3)]
            else:
                assert len(poles) == 2 and len(set(poles)) == 2 and set(poles) <= set(d)
                pair = Charts(w,d,*poles)
            counts = Counter()
            length = len(leaves[0][0])
            triples = 0
            for mask, weights in leaves:
                assert len(mask) == length and all(type(c) is int and -1 <= c < base for c in mask)
                counts.update(product(*(range(base) if c == -1 else [c] for c in mask)))
                if base == 4:
                    triples += cyclic(charts,mask,weights)
                else:
                    values(pair,mask,weights)
                largest = max(largest, *(abs(a) for k,a in weights))
            assert counts == Counter(product(range(base),repeat=length))
            if w == 'AoGkNfNbHM':
                assert pair.example_checked
                print('Equation (71) index 434, weight 6870 verified')
            by_word.append((len(leaves),len(counts),triples))
            print(i,w,d,'certificates',len(leaves),'assignments',len(counts),'triple uses',triples)
            total += len(leaves)
            covered += len(counts)
        assert (total,covered,largest) == expected
        if base == 4:
            assert by_word == [(13,256,0),(13,256,0),(22,256,0),(19,256,0),(4,64,0),(19,256,5),(16,256,5)]
        else:
            assert by_word == [(5,128,0),(5,128,0),(1,128,0),(8,64,0),(7,64,0)]
        print(name,'verified',total,'disjoint coverage',covered,'maximum weight',largest)
    final = get('remaining122')
    assert remaining == set(map(tuple,final)) and len(remaining) == len(final) == 6
    print('Remaining six representatives')
    for entry in sorted(remaining):
        print(*entry)


if __name__ == '__main__':
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]/'data')
