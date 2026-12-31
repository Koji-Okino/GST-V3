"""Check (64) by exact half-space clipping and closure of facet vertex sets."""
import limit
from collections import Counter
from itertools import product
from math import gcd
from flint import fmpz_mat
from volume130 import supports, NORMALS5, NORMALS4


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def clip(vertices, n, bound, bit):
    # Each homogeneous point has a positive last coordinate. Its bit mask
    # records tight inequalities, including those of the initial box.
    assert len(set(vertices.values())) == len(vertices)
    kept, inside, outside = {}, [], []
    for p,mask in vertices.items():
        slack = bound*p[-1] - dot(n,p[:-1])
        if slack == 0:
            kept[p] = mask | bit
        elif slack > 0:
            kept[p] = mask
            inside.append((p,mask,slack))
        else:
            outside.append((p,mask,slack))
    assert inside
    for p,mp,a in inside:
        for q,mq,b in outside:
            common = mp & mq
            # An edge requires at least d-1 common tight inequalities.
            # The minimal face containing both vertices must have no third.
            if common.bit_count() < len(n)-1:
                continue
            if any(common & m == common and m != mp and m != mq
                   for m in vertices.values()):
                continue
            r = tuple(a*y-b*x for x,y in zip(p,q))
            k = gcd(*r)
            point = tuple(x//k for x in r)
            assert point not in kept
            kept[point] = common | bit
    return kept


def dimension(face):
    p,*others = face
    if not others:
        return 0
    return fmpz_mat([[x-y for x,y in zip(q,p)] for q in others]).rank()


def verify_sum(polys, normals, expected):
    d = len(polys)
    sums = {(0,)*d}
    for block in polys:
        sums = {tuple(x+y for x,y in zip(a,b)) for a in sums for b in block}
    box = [(min(axis),max(axis)) for axis in zip(*sums)]
    assert all(lo < hi for lo,hi in box)
    vertices = {}
    for indices in product((0,1),repeat=d):
        p = tuple(box[i][k] for i,k in enumerate(indices))
        vertices[p+(1,)] = sum(1 << (2*i+k) for i,k in enumerate(indices))
    bounds = [sum(max(dot(n,p) for p in block) for block in polys) for n in normals]
    for i,(n,b) in enumerate(zip(normals,bounds)):
        vertices = clip(vertices,n,b,1 << (2*d+i))
    # The clipped box contains the Minkowski sum by construction. For the
    # opposite inclusion exhibit each final vertex as an actual sum.
    assert all(p[-1]==1 and p[:-1] in sums for p in vertices)
    whole = frozenset(p[:-1] for p in vertices)
    assert dimension(whole) == d
    for p in whole:
        tight = [n for n,b in zip(normals,bounds) if dot(n,p)==b]
        assert tight and fmpz_mat(tight).rank() == d
    faces = {whole}
    facets = set()
    for n,b in zip(normals,bounds):
        facet = frozenset(p for p in whole if dot(n,p)==b)
        assert dimension(facet) == d-1 and facet not in facets
        facets.add(facet)
        faces |= {f & facet for f in faces}
    # Every initial box facet that survived as a facet occurs in the list.
    for i,pair in enumerate(box):
        for h in pair:
            cut = frozenset(p for p in whole if p[i]==h)
            assert not cut or cut in facets or dimension(cut) < d-1
    assert frozenset() in faces
    counts = Counter(dimension(f) for f in faces if f and f != whole)
    result = tuple(counts[i] for i in range(d))
    assert result == expected and result[0] == len(whole)
    print('Dimension',d,'distinct point sums',len(sums),'proper face counts',result)


if __name__ == '__main__':
    main, projected = supports()
    verify_sum(main, NORMALS5, (375,1247,1510,776,140))
    verify_sum(projected, NORMALS4, (52,125,100,27))
