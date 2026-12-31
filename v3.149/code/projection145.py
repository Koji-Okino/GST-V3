"""Cubic pencils and higher-degree projections for the 964 profiles."""
import limit
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
from flint import fmpz_mat

if not __debug__:
    raise RuntimeError('Enable assertions.')
blocks = [(i,) for i in range(5)] + list(combinations(range(5), 2))
profiles = (Path(__file__).resolve().parents[1]/'data'/'profiles143.txt').read_text().splitlines()
assert len(set(profiles)) == len(profiles) == 964
base = {(a,b,z) for a,b in ((0,1),(1,0),(1,1)) for z in (-1,0,1)}


def project(center, w):
    left = sorted(set(range(5))-set(center))
    b = Counter()
    for B,s in zip(blocks,w,strict=True):
        if B == center or s == '0':
            continue
        v = [int(i in B) for i in range(5)]
        q = [v[i]-v[left[-1]] for i in left[:-1]]
        if len(center) == 2:
            q.append(v[center[0]]-v[center[1]])
        sign = next(u for u in q if u)
        b[tuple(sign*u for u in q)] += int(s)
    return b


def collinear(p,q,r):
    a,b,c = p
    d,e,f = q
    x,y,z = r
    return (b*f-c*e)*x + (c*d-a*f)*y + (a*e-b*d)*z == 0


def line(b):
    return max(sum((m+1)//2 for r,m in b.items() if collinear(p,q,r))
               for p,q in combinations(b,2))


def main():
    totals = Counter()
    pencils = Counter()
    limits = Counter()
    for w in profiles:
        for center,s in zip(blocks,w,strict=True):
            if s == '0':
                continue
            d = 9-int(s)
            b = project(center,w)
            assert sum(b.values()) == 9+d
            assert fmpz_mat([[x*x,y*y,z*z,x*y,x*z,y*z] for x,y,z in b]).rank() == 6
            L = line(b)
            totals[d,len(center),L <= d//2] += 1
            if d == 6 and L <= 3:
                assert set(b) <= base and len(b) in (8,9)
                assert fmpz_mat([[x**i*y**j*z**(3-i-j) for i in range(4)
                                 for j in range(4-i)] for x,y,z in b]).rank() == 8
                pencils[len(b)] += 1
            g = sum(comb(m,2) for m in b.values())
            assert g <= comb(d-1,2)
            if g == comb(d-1,2):
                assert d == 7 or L > d//2
                limits[d] += 1
    assert pencils == {8:47,9:103}
    assert limits == {6:6,7:1,8:25}
    print('Cubic pencil cases by number of marks:',sorted(pencils.items()))
    print('Degree, center size, total, line bound at most floor(d/2)')
    for d,l in sorted({(d,l) for d,l,k in totals}):
        print(d,l,totals[d,l,False]+totals[d,l,True],totals[d,l,True])
    print('Genus equalities by degree:',sorted(limits.items()))
    print('Total projections:',sum(totals.values()))


if __name__ == '__main__':
    main()
