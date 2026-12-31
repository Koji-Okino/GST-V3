"""Integer-only verification of split planes, maximal quadric supports and covers."""
from rebuild import ROOT
from itertools import combinations as comb, combinations_with_replacement as mult, permutations
from math import gcd, comb as choose
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")

I = range(5)
pairs = list(comb(I, 2))
splits = list(comb(I, 1)) + pairs
points = [tuple(int(i in e) - int(4 in e) for i in range(4)) for e in splits]
rows = [tuple(v[i]*v[j] for i, j in mult(range(4), 2)) for v in points]

def zeroes(f):
    return frozenset(i for i, v in enumerate(points) if f(*v) == 0)

def closure(vectors, size):
    """Enumerate closures of independent subsets of the given size."""
    for basis in comb(vectors, size):
        A = list(basis)
        others = list(vectors)
        for j in range(size+1):
            if not A:
                break
            if not any(v[j] for v in A):
                continue
            w = next(v for v in A if v[j])
            A.remove(w)
            def reduce_row(v):
                if not v[j]:
                    return v
                u = tuple(w[j]*a-v[j]*b for a, b in zip(v, w))
                g = gcd(*u) or 1
                return tuple(a//g for a in u)
            A = list(map(reduce_row, A))
            others = list(map(reduce_row, others))
        if not A:
            yield frozenset(i for i, v in enumerate(others) if not any(v))

D = {zeroes(lambda *v: (v+(0,))[i]-(v+(0,))[j]) for i, j in pairs}
B = {zeroes(lambda *v: (v+(0,))[i]+(v+(0,))[j]-(v+(0,))[k]-(v+(0,))[l])
     for (i, j), (k, l) in comb(pairs, 2) if len({i,j,k,l}) == 4}
planes = set(closure(points, 3))
assert len(D) == 10 and len(B) == 15 and len(D | B) == 25
assert D | B <= planes and len(planes) == 45
assert all(len(H) == 3 for H in planes-D-B)
print("45 spanned planes: 10 diagonals, 15 balanced, 20 with three points.")

S = (0, 5, 6, 7, 9, 10, 11, 12, 13)
special = {frozenset(splits.index(tuple(sorted(p[j] for j in splits[i]))) for i in S)
           for p in permutations(I)}
def Q(a, b, c, d):
    return a*(b+c-d) - (b-c)**2 + d**2
assert zeroes(Q) == set(S)
forms = [lambda a,b,c,d: b-c+d, lambda a,b,c,d: -a+b+c,
         lambda a,b,c,d: c, lambda a,b,c,d: -a-b+c+d]
assert all(zeroes(f) in D | B for f in forms)
assert all(sum(f(*points[i]) == 0 for f in forms)+(i == 12) >= 2 for i in S)
T = points[12]
for v in points:
    assert Q(*[x+y for x,y in zip(v,T)]) - Q(*v) - Q(*T) == 2*forms[0](*v)

assert choose(len(rows), 9) == 5005
bases = list(closure(rows, 9))
assert len(bases) == 4630
maximal = set(bases)
assert Counter(map(len, maximal)) == {9: 680, 10: 110, 11: 75}
print("5005 nine-point sets, 4630 independent. Closure sizes 9/10/11: 680/110/75.")
covers = {(a & b) | (c & d) | ((a | b) & (c | d)) for a,b,c,d in mult(D | B, 4)}
left = {M for M in maximal if not any(M <= C for C in covers)}
assert len(maximal) == 865 and len(left) == 90
left = {M for M in left if not any(M <= H | K for H,K in comb(planes, 2))}
assert len(left) == 70
pure_pairs = {M for M in left if min(M) >= 5}
assert len(pure_pairs) == 10 and all(len(M) == 9 for M in pure_pairs)
assert len(special) == 60 and left - pure_pairs == special
print("865 maximal quadric supports: 775 double covers, 20 further two-plane covers,")
print("10 with pairs only, 60 tangent cases in one orbit.")
