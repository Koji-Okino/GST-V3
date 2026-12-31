"""Exact mixed volumes of the five-dimensional and projected four-dimensional systems."""
import limit
from collections import Counter
from itertools import combinations
from math import factorial, gcd
from flint import fmpz_mat, fmpz_mpoly_ctx


def supports():
    ring = fmpz_mpoly_ctx.get(('u','v','t','w','z'))
    u,v,t,w,z = ring.gens()
    # Replacing coefficients by 1 records supports. All subsequent sums
    # and products have positive coefficients, avoiding cancellations.
    def pos(f):
        return ring.from_dict({m:1 for m in f.monoms()})
    a0,b0 = 1+u*u+(1-2*u)*t, 1+v*v+(1-2*v)*w
    A0 = (u*u-1)*t*t+2*u*(1-u)*t-1
    B0 = (v*v-1)*w*w+2*v*(1-v)*w-1
    K = pos(a0-z*b0)
    h = pos(A0+B0*z**2+2*z*(u*u+v*v-(u+v)*t*w+t+w))
    a,D = pos(a0),pos(2-t+z*(2-w))
    A,B = pos(A0),pos(B0)
    M,N = pos(u*u*t*(2-t*w)+v*v),pos(v*v*w*(2-t*w)+u*u)
    X,Y = u*u*A+z*M, v*v*z*B+N
    H,T,P = X+Y, A*N+z*B*M, a*(u*u+v*v*z)+D*X
    def exponents(f):
        return sorted(tuple(map(int,m)) for m in f.monoms())
    def project(f):
        # Substitute z = u^2/v^2 and multiply by v^4. Equal images coalesce.
        return sorted({(i+2*m,j+4-2*m,k,l) for i,j,k,l,m in exponents(f)})
    return [exponents(f) for f in (K,h,H,T,P)], [project(f) for f in (K,h,X,Y)]


# Candidate outward normals. The checks below certify completeness.

NORMALS5 = (
    (-4, 1, 6, -2, 2),
    (-2, 1, 2, -2, -2),
    (-2, 1, 4, -2, 2),
    (-1, -1, 0, 0, 0),
    (-1, 0, -2, 2, -2),
    (-1, 0, -2, 6, -2),
    (-1, 0, 0, 0, 0),
    (-1, 0, 0, 2, -2),
    (-1, 0, 0, 2, 0),
    (-1, 0, 1, 0, 1),
    (-1, 0, 1, 0, 3),
    (-1, 0, 2, -2, 2),
    (-1, 0, 2, 2, 2),
    (-1, 1, 2, -2, 0),
    (-1, 1, 2, 0, 0),
    (-1, 2, 2, 2, -2),
    (0, -1, -2, 2, -2),
    (0, -1, 0, 0, 0),
    (0, -1, 0, 1, -3),
    (0, -1, 0, 1, -1),
    (0, -1, 2, 0, 0),
    (0, -1, 2, 2, -2),
    (0, 0, -1, 0, 0),
    (0, 0, -1, 1, -1),
    (0, 0, 0, -1, 0),
    (0, 0, 0, 0, -1),
    (0, 0, 0, 0, 1),
    (0, 0, 0, 1, -1),
    (0, 0, 1, -1, 1),
    (0, 0, 1, 0, 1),
    (0, 0, 1, 1, 0),
    (0, 1, 0, -2, -2),
    (0, 1, 0, -2, 0),
    (0, 1, 0, 0, -2),
    (0, 1, 0, 0, 0),
    (0, 1, 0, 1, -2),
    (0, 1, 0, 1, -1),
    (0, 1, 0, 2, -2),
    (0, 1, 1, -1, -1),
    (0, 1, 1, 0, 0),
    (0, 1, 1, 0, 1),
    (0, 1, 1, 1, -1),
    (0, 1, 2, -2, 0),
    (0, 1, 2, -2, 2),
    (0, 1, 2, 0, 0),
    (0, 1, 2, 0, 1),
    (0, 1, 2, 0, 2),
    (0, 1, 3, 2, 1),
    (0, 1, 6, -4, 4),
    (0, 2, 1, 2, -2),
    (0, 2, 1, 2, -1),
    (0, 2, 5, 2, 1),
    (0, 2, 5, 2, 3),
    (0, 3, 2, -2, -6),
    (0, 3, 2, 0, 0),
    (1, -4, -2, 6, -2),
    (1, -2, -2, 2, 2),
    (1, -2, -2, 4, -2),
    (1, -1, -2, 2, 0),
    (1, 0, -4, 6, -4),
    (1, 0, -2, 0, 2),
    (1, 0, -2, 2, -2),
    (1, 0, -2, 2, 0),
    (1, 0, -2, 2, 2),
    (1, 0, -2, 4, -2),
    (1, 0, -2, 6, -2),
    (1, 0, -1, 1, 0),
    (1, 0, -1, 1, 1),
    (1, 0, -1, 2, -1),
    (1, 0, 0, 0, 2),
    (1, 0, 0, 1, -1),
    (1, 0, 0, 1, 0),
    (1, 0, 0, 2, -2),
    (1, 0, 0, 2, -1),
    (1, 0, 0, 2, 0),
    (1, 0, 1, 0, 2),
    (1, 0, 2, 0, 2),
    (1, 0, 2, 3, -1),
    (1, 1, -2, -2, 0),
    (1, 1, -2, 0, -2),
    (1, 1, -2, 1, -2),
    (1, 1, 0, -2, 2),
    (1, 1, 0, 0, 0),
    (1, 1, 0, 0, 2),
    (1, 1, 0, 2, -2),
    (1, 1, 1, -2, 2),
    (1, 1, 1, 1, 0),
    (1, 1, 1, 2, -1),
    (1, 1, 2, 0, 2),
    (1, 1, 2, 1, 1),
    (1, 1, 2, 2, 0),
    (1, 2, -2, 6, -6),
    (1, 2, 0, 0, -4),
    (1, 2, 0, 2, -2),
    (1, 2, 0, 2, 0),
    (1, 2, 0, 4, -4),
    (1, 2, 1, -4, 2),
    (1, 2, 1, -3, 1),
    (1, 2, 1, -2, 2),
    (1, 2, 1, -1, 1),
    (1, 2, 1, 0, -2),
    (1, 2, 1, 0, 1),
    (1, 2, 1, 0, 2),
    (1, 2, 3, 0, 2),
    (1, 4, 1, 4, -3),
    (1, 4, 1, 4, -2),
    (1, 5, 2, 5, -3),
    (2, 0, -1, 2, -1),
    (2, 0, 2, 1, 1),
    (2, 0, 2, 5, -3),
    (2, 0, 2, 5, -1),
    (2, 1, 0, 0, 4),
    (2, 1, 0, 1, 2),
    (2, 1, 0, 3, -2),
    (2, 1, 2, 0, 2),
    (2, 1, 4, 0, 4),
    (2, 1, 6, -2, 6),
    (2, 3, 2, -2, -2),
    (2, 3, 4, 0, 4),
    (2, 5, 2, -2, -6),
    (2, 5, 2, 0, -8),
    (2, 5, 2, 0, 0),
    (2, 5, 4, 0, 4),
    (2, 7, 2, -2, -14),
    (3, 0, -4, 4, 0),
    (3, 0, -2, 2, 6),
    (3, 0, -2, 4, -2),
    (3, 0, -2, 6, -4),
    (3, 0, 0, 2, 0),
    (3, 2, -2, 2, 2),
    (3, 2, -2, 2, 6),
    (3, 2, 0, 4, -4),
    (3, 4, 7, 4, 2),
    (4, 3, 4, 7, -2),
    (5, 2, -2, 2, 6),
    (5, 2, -2, 8, -6),
    (5, 2, 0, 2, 8),
    (5, 6, 10, 6, 4),
    (6, 5, 6, 10, -4),
    (7, 2, -2, 2, 14),
)

NORMALS4 = (
    (-1, -1, 0, 0),
    (-1, 0, -2, 2),
    (-1, 0, -2, 6),
    (-1, 0, 0, 2),
    (0, -1, 2, -2),
    (0, -1, 2, 0),
    (0, -1, 6, -2),
    (0, 0, -1, 0),
    (0, 0, 0, -1),
    (0, 0, 1, 1),
    (0, 1, 0, -2),
    (0, 1, 0, 0),
    (0, 1, 0, 1),
    (0, 1, 0, 2),
    (0, 1, 1, 2),
    (0, 1, 2, -2),
    (1, 0, -2, 0),
    (1, 0, -2, 2),
    (1, 0, 0, 0),
    (1, 0, 1, 0),
    (1, 0, 2, 0),
    (1, 0, 2, 1),
    (1, 1, -2, -2),
    (1, 1, -2, 0),
    (1, 1, 0, -2),
    (1, 1, 0, 0),
    (1, 1, 2, 2),
)


def difference(a,b):
    return [x-y for x,y in zip(a,b)]


def maximizing(block, points, normal):
    scores = {i:sum(x*y for x,y in zip(points[i],normal)) for i in bits(block)}
    best = max(scores.values())
    return sum(1 << i for i,v in scores.items() if v == best)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask -= bit


def volume(points, blocks, masks):
    # A face is a bit set, partitioned into the points of each summand
    # on that face. The apex is the sum of their lexicographic minima.
    d0 = len(points[0])
    whole = sum(blocks)
    dimensions, apex, vertices, facets = {}, {}, {}, {}

    def dimension(face):
        if face in dimensions:
            return dimensions[face]
        rows, anchors = [], []
        for block in blocks:
            group = face & block
            if not group:
                return -1
            indices = bits(group)
            i = next(indices)
            anchors.append(i)
            rows.extend(difference(points[j],points[i]) for j in indices)
        dimensions[face] = fmpz_mat(rows).rank() if rows else 0
        apex[face] = sum(1 << i for i in anchors)
        vertices[face] = tuple(map(sum,zip(*(points[i] for i in anchors))))
        return dimensions[face]

    assert dimension(whole) == d0
    candidates = {face for face in masks if dimension(face) == d0-1}

    def certify(face):
        if face in facets:
            return facets[face]
        d = dimension(face)
        assert d >= 0
        if d == 0:
            facets[face] = ()
            return ()
        cuts = {m & face for m in candidates}
        sub = [s for s in cuts if dimension(s) == d-1]
        assert sub
        if d == 1:
            assert len(sub) == 2
            for s in sub:
                certify(s)
        else:
            # Every ridge in the listed facets has its other neighbor.
            counts = Counter(r for s in sub for r in certify(s))
            assert counts and set(counts.values()) == {2}
        facets[face] = sub
        return sub

    certify(whole)

    def simplices(face):
        if not facets[face]:
            yield (vertices[face],)
            return
        for s in facets[face]:
            if apex[face] & s != apex[face]:
                for simplex in simplices(s):
                    yield (vertices[face],) + simplex

    total = 0
    for base,*rest in simplices(whole):
        assert len(rest) == d0
        term = abs(int(fmpz_mat([difference(v,base) for v in rest]).det()))
        assert term
        total += term
    counts = Counter(dimensions[s] for s in facets)
    return tuple(counts[i] for i in range(d0)), total


def mixed(polys, normals):
    d = len(polys)
    assert len(set(normals)) == len(normals)
    assert all(len(v)==d and gcd(*v)==1 for v in normals)
    points, blocks = [], []
    for poly in polys:
        assert all(len(p)==d for p in poly)
        blocks.append(((1 << len(poly))-1) << len(points))
        points.extend(poly)
    masks = [sum(maximizing(b,points,n) for b in blocks) for n in normals]
    print('Dimension', d, 'support sizes', list(map(len,polys)), 'primitive normals', len(normals))
    print('Indices starting at one, face counts in dimensions 0 through %d, normalized volume' % (d-1))
    subtotals = []
    for k in range(1,d+1):
        subtotal = 0
        for indices in combinations(range(d),k):
            selected = [blocks[i] for i in indices]
            faces, val = volume(points,selected,[m & sum(selected) for m in masks])
            if k == d:
                assert faces[-1] == len(normals)
            assert sum((-1)**i*x for i,x in enumerate(faces)) == 1-(-1)**d
            print(''.join(str(i+1) for i in indices), faces, val, flush=True)
            subtotal += val
        subtotals.append(subtotal)
    total = sum((-1)**(d-k)*n for k,n in enumerate(subtotals,1))
    print('Subtotals by cardinality',subtotals)
    assert total % factorial(d) == 0
    print('Alternating sum', total, 'mixed volume', total//factorial(d))
    return total//factorial(d)


def verify():
    main, projected = supports()
    assert list(map(len,main)) == [8,16,14,30,32]
    assert list(map(len,projected)) == [7,16,7,7]
    assert (len(NORMALS5),len(NORMALS4)) == (140,27)
    a = mixed(main,NORMALS5)
    b = mixed(projected,NORMALS4)
    assert (a,b,a-b) == (860,98,762)
    print('Difference', a-b)


if __name__ == '__main__':
    verify()
