"""GST v3.78. Exact finite checks on the degree bounds and the omitted sets.

All tuples and edges in this script are labelled. No polynomial input is
asserted. Python 3.10+, Linux or WSL.
"""
import resource
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb
from collections import Counter

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

labels = range(1, 6)
edges = tuple(combinations(labels, 2))


def budget():
    # An edge is described by (degree removed, degree on the pair,
    # degree on the triple). Start before excluding reversals.
    choices = [(f, u, 6-f-u) for f in range(5) for u in range(7-f)]
    assert len(choices) == 25
    totals = Counter()
    through = []
    for rows in product(choices, repeat=4):
        f, u, v = map(sum, zip(*rows))
        totals['all'] += 1
        if f > 4:
            continue
        totals['deletion'] += 1
        # g=0 gives the least restrictive capacities. Record every
        # g that survives the aggregate tests together with its rows.
        if u > 10 or u+3*v > 40:
            continue
        totals['aggregate'] += 1
        gs = [g for g in range(11) if u <= 10-g and u+3*v <= 40-4*g]
        assert (f,u,v,gs) == (4,10,10,[0])
        if any(a+v-b > 10 for _,a,b in rows):
            continue
        totals['individual'] += 1
        assert all(a == b for _,a,b in rows)
        assert sum(t == 0 for t,_,_ in rows) >= 2
        if any(t == 0 and b > 0 for t,_,b in rows):
            continue
        through.append(rows)
    assert totals['all'] == 25**4
    assert totals['individual'] == 4+comb(4,2)
    assert not through
    print('Labelled allocations:', totals['all'])
    print('With removal degree <=4:',totals['deletion'])
    print('With aggregate bounds:',totals['aggregate'],'(f,U,V,g)=(4,10,10,0).')
    print('With individual bounds:',totals['individual'])
    print('With no reversal on an untouched edge:',len(through))


def star(c):
    return frozenset(e for e in edges if c in e)


def geometry():
    # Verify the lone crossing sign in every affine order and choice
    # of column signs, using c at infinity.
    cases = 0
    for c in labels:
        for leaves in permutations([i for i in labels if i!=c]):
            for signs in product((-1, 1), repeat=5):
                v = {c:(0,signs[c-1])}
                v.update({i:(signs[i-1],k*signs[i-1]) for k,i in enumerate(leaves)})
                def det(i,j):
                    return v[i][0]*v[j][1]-v[i][1]*v[j][0]
                for i,j,k in combinations(leaves,3):
                    a = det(c,i)*det(j,k)
                    b = -det(c,j)*det(i,k)
                    d = det(c,k)*det(i,j)
                    assert a+b+d==0 and a*b<0 and b*d<0
                    cases += 1
    print('Crossing signs:',cases,'checks over all five centers.')
    count = 0
    for a in combinations_with_replacement(range(31),5):
        A = sum(a)
        if not 1<=A<=30:
            continue
        degrees = {(i,j):A-a[i-1]-a[j-1] for i,j in edges}
        assert sum(degrees.values())==6*A
        for c in labels:
            tested = sum(degrees[e] for e in edges if c not in e)
            assert tested == 3*(A+a[c-1])
            assert (tested >= 4*A-4) == (3*a[c-1]>=A-4)
        count += 1
    assert count==5325
    print('Sorted degree lists with 1<=A<=30:',count,'center checks:',5*count)
    budgets = 0
    for ell in (2,4):
        for beta in range(101):
            A = 3*beta+ell
            M = A-beta
            for h in range(A-1):
                if 6*h<5*A-beta:
                    continue
                assert A+beta>=12 and beta>=2 and h>=M>ell
                assert 3*(2*A-h-beta)>2*h-8
                budgets += 1
    print('Weighted bounds with ell=2,4, beta=0..100:',budgets,'admissible h checks.')


if __name__ == "__main__":
    budget()
    geometry()
