"""Seven exact angle certificates, with the inventory after three exclusions."""
import limit
from collections import Counter
from itertools import product
import json
from pathlib import Path
from single132 import rows, gaps, base, quadratic, reflect


# (Seed index, word, hidden letter, balanced sums, prefix certificates).
# Each sum is a list of positive row indices and one of negative row indices.
# A prefix specifies the values of k in the first relations cY = 2k.
# Only the prefix is used in its final combination.
cases = [
    (1, 'AGkbHllM', 'I',
     [([11,59],[0,75]), ([3,11,13],[0,80,75]), ([55],[3])],
     [([1,-1,0],[-1,1,1]), ([1,-1,1],[0,1,-1])]),
    (8, 'AGNNkbHM', 'J',
     [([3,91],[2,75]), ([84,76],[75,98]), ([59,84,55],[2,3,76]),
      ([59,84],[2,75]), ([55,61,76],[2,59,75])],
     [([0,1,1,1,-1],[0,-1,0,1,1]), ([0,1,1,1,0],[0,-2,-1,3,1]),
      ([0,1,1,2],[2,0,1,-2]), ([0,1,2],[0,-1,-1])]),
    (23, 'AllGkNNbHM', 'I',
     [([13,75],[11,76]), ([3,11,13],[0,80,75]), ([80,11,59],[3,13,13]),
      ([11,59,55],[0,75,52]), ([11,59,52],[0,3,76]), ([11,59,52],[0,75,55])],
     [([0,-1,1,0,0,0],[2,5,4,-2,-1,-1])])
]


def data(w, z, j):
    """A and B are the bounds on Y as coefficient lists in the angle gaps."""
    names = w.upper()
    n = len(w)
    assert z in quadratic and z not in names
    _, b, e = rows[j]
    assert b[z]
    forced = gaps(w, 'H', b)
    assert len(forced) == e
    r = next(i for i, a in enumerate(names) if b[a])
    hidden = [a for a in quadratic if a not in names and a != z]
    signature = [1] + [int(not b[a]) for a in hidden]
    invisible = [i for i, a in enumerate(names) if not b[a] for _ in range(1+(a=='H'))]
    parity = (w[r].islower() + (b[names[r]] * b[z] < 0)
              + sum(i > r for i in invisible) + e) % 2
    lo = [parity + sum(i > s for i in invisible) for s in range(n)]
    hi = lo[:]
    for i, k in forced:
        assert i >= r and k >= r
        for s in range(n):
            lo[s] += int(s < i)
            hi[s] += int(s < k) + int(k <= i)
    assert all(a <= b for a, b in zip(lo, hi))
    return signature, lo, hi, e


def check(seed, w, z, sums, leaves):
    n = len(w)
    labels = sorted({i for plus,minus in sums for i in plus+minus})
    table = [data(w,z,j) for j in labels]

    def interval(c):
        # Require exact cancellation of the common phase and each hidden pair.
        for k in range(len(table[0][0])):
            assert sum(a*t[0][k] for a,t in zip(c,table,strict=True)) == 0
        # At least one residual phase occurs with nonzero weight after cancellation.
        assert any(a and t[3] for a,t in zip(c,table))
        lo = [sum(a*(L if a>0 else U)[s] for a,(_,L,U,_) in zip(c,table))
              for s in range(n)]
        hi = [sum(a*(U if a>0 else L)[s] for a,(_,L,U,_) in zip(c,table))
              for s in range(n)]
        return min(lo), max(hi)

    mat = [[plus.count(j)-minus.count(j) for j in labels] for plus,minus in sums]
    limits = [interval(c) for c in mat]
    sets = [list(range(lo//2+1, (hi-1)//2+1)) for lo,hi in limits]
    assignments = list(product(*sets))
    assert assignments
    for ks in assignments:
        assert sum(tuple(k)==ks[:len(k)] for k,_ in leaves)==1
    for k, weights in leaves:
        assert any(tuple(k)==ks[:len(k)] for ks in assignments)
        assert len(k)==len(weights) and all(type(a)==int for a in k+weights)
        combo = [sum(a*c[i] for a,c in zip(weights,mat)) for i in range(len(labels))]
        low, _ = interval(combo)
        target = 2*sum(a*t for a,t in zip(weights,k))
        assert low >= target
    print(seed,w,'at',z,'strict intervals',limits,'assignments',len(assignments),
          'leaves',len(leaves))


def main():
    folder = Path(__file__).resolve().parents[1]/'data'
    active = set(map(tuple,json.loads((folder/'single_left.json').read_text('ascii'))))
    assert len(active)==76
    for case in cases:
        seed, w = case[:2]
        active.remove((seed,w,'H'))
        check(*case)
    assert len(active)==73
    assert sorted(active)==list(map(tuple,json.loads((folder/'orders132.json').read_text('ascii'))))
    maxima = [max(abs(a) for _,alpha in case[-1] for a in alpha) for case in cases]
    assert maxima == [1,3,5]
    print('Maximum absolute prefix multipliers by seed', maxima)
    words = {w for _,w,_ in active}
    assert len(words)==73 and all(reflect(reflect(w))==w for w in words)
    inside = {w for w in words if reflect(w) in words}
    assert len(inside)==26
    assert {r for r in base if reflect(base[r])==base[r]}=={2,16,22,39}
    assert inside == {w for r,w,d in active if r in (2,16,22,39)}
    print('Reflected words inside the list',len(inside),'outside',len(words-inside))
    pairs = set()
    for r,w,d in active:
        if reflect(base[r])!=base[r]:
            continue
        u = reflect(w)
        h, = [a for a in quadratic if u.upper().count(a)==1]
        assert (r,u,h) in active and w!=u and reflect(u)==w
        pairs.add((r,*sorted((w,u))))
    assert len(pairs)==13 and {x for _,w,u in pairs for x in (w,u)}==inside
    print('Final orders',len(active),'mirror pairs',len(pairs),
          'after identification',len(active)-len(pairs))
    print('Seed rows', sorted(Counter(r for r,w,d in active).items()))
    print('Doubled letters', sorted(Counter(d for r,w,d in active).items()))
    print('Real marks', sorted(Counter(len(w) for r,w,d in active).items()))
    for r,w,u in sorted(pairs):
        print('Mirror pair',r,w,u)


if __name__=='__main__':
    main()
