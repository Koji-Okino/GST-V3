"""Check the cubic local identities and recompute the graph tests on labelled copies."""
from collections import Counter
from csv import DictReader
from itertools import combinations
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]
run_path(str(Path(__file__).resolve().with_name('limit.py')))

from sympy import symbols, cancel, expand, diff


def I(a, b, c, u, dc, du):
    return 27*u*u*a - 9*u*b*c + 2*c**3 + 9*(u*dc-c*du)


def identities():
    a, b, c, u, db, dc, du, r, dr, z, dz = symbols("a b c u db dc du r dr z dz")
    base = I(a, b, c, u, dc, du)
    moved = I(a-b*z+c*z*z-u*z**3+dz, b-2*c*z+3*u*z*z, c-3*u*z,
              u, dc-3*du*z-3*u*dz, du)
    scaled = I(r*a, b+dr/r, c/r, u/r**2, dc/r-c*dr/r**2, du/r**2-2*u*dr/r**3)
    coordinate = I(r*a, r*b, r*c, r*u, dr*c+r*r*dc, dr*u+r*r*du)
    assert expand(moved-base) == 0
    assert cancel(r**3*scaled-base) == 0
    assert expand(coordinate-r**3*base) == 0
    d, dd, t, l, p, u0 = symbols('d dd t l p u0')
    eq = I(0, b, -b-u, u, -db-du, du)
    sub = eq.subs({b: d+u/2, db: dd+du/2})
    assert expand(sub-9*u*u*d/2+2*d**3-9*(d*du-u*dd)) == 0
    def local(y, v):
        return expand(eq.subs({b: y, u: v, db: diff(y, t), du: diff(v, t)}))
    single = local(1/t+d,p/t+u0)
    assert expand(single.coeff(t, -3)+(p+1)*(p-2)*(2*p-1)) == 0
    v = 2*l/t+u0
    balanced = local(v/2+d+dd*t,v)
    assert balanced.coeff(t,-3) == 0
    assert expand(balanced.coeff(t,-2)-18*l*(l-1)*d) == 0
    print('Cubic transformations, balanced identity and leading terms verified')


def graph(row):
    # Subtract the split orders separating i and j from d to find their shared order.
    n, w = int(row['n']), list(map(int, row['profile']))
    pairs = list(combinations(range(5), 2))
    degree = w[:5]
    for (i,j), m in zip(pairs, w[5:]):
        degree[i] += m
        degree[j] += m
    e = [n-sum(w)+degree[i]+degree[j]-2*m for (i,j),m in zip(pairs,w[5:])]
    assert e == list(map(int, row['edges'].split(',')))
    edges = [10*(i+1)+j+1 for (i,j),m in zip(pairs,e) for _ in range(m)]
    assert len(edges) == int(row['E'])
    return edges


def decide(row, edges):
    w = list(map(int, row['profile']))
    odd = sum(x % 2 for x in w[5:])
    blocks = []
    for k in (3,4):
        for ix in combinations(range(8),k):
            sub = tuple(edges[i] for i in ix)
            ends = Counter(v for edge in sub for v in divmod(edge,10))
            if set(ends.values()) == {2} and len(set(sub)) == (3 if k == 3 else 2):
                blocks.append((sum(1<<i for i in ix),sub))
    need = max(0,odd//2-2)
    valid = set()
    for selection in combinations(blocks, need):
        mask = 0
        for m, _ in selection:
            if m & mask:
                break
            mask |= m
        else:
            valid.add(tuple(sorted(s for _,s in selection)))
    if not valid:
        return 'parity'
    if min(w[:5]) != 1:
        return ''
    if all(x%10 == 5 for x in edges):
        return 'star'
    if odd == 8 and len(valid) == 1:
        ((x,y),) = valid
        assert (x,y) in [((24,25,45),(34,35,45)), ((12,15,25),(34,35,45))]
        remaining = Counter(edges)-Counter(x+y)
        assert remaining in [Counter([12,13]),Counter([12,34])]
        assert w[5] == 2 and w[6 if 13 in remaining else 12] == 2
        return 'two-triangles'
    if valid == {((24,24,35,35),)} and Counter(edges)[45] == 4:
        return 'conjugate-pairs'
    if edges == [13,13,23,23,45,45,45,45]:
        return 'four-pairs'
    return ''


def read(path):
    with path.open(encoding='ascii') as f:
        return list(DictReader(f, delimiter='\t'))


def check():
    candidates = read(ROOT/'data'/'gap185.tsv')
    removed = []
    kept = []
    pos = 0
    for row in candidates:
        edges = graph(row)
        if row['n'] == '15' and len(edges) == 8:
            pos += 1
            rule = decide(row, edges)
            if rule:
                removed.append(dict(row, row15=str(pos), rule=rule))
                continue
        kept.append(row)
    assert pos == 37 and len(removed) == 11
    assert removed == read(ROOT/'results'/'excluded186.tsv')
    assert kept == read(ROOT/'results'/'gap186.tsv')
    assert [r for r in kept if r['E'] == '8'] == read(ROOT/'results'/'boundary186.tsv')
    print('441 edge vectors, 37 labelled-copy screens and 3 output tables verified')


if __name__ == '__main__':
    identities()
    check()
