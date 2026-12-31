"""Octic projections. Necessary multiplicities for a double cover of a quartic."""
import limit
from collections import Counter
from itertools import combinations
from math import comb
from projection145 import blocks, profiles, project, collinear, line
from flint import fmpz_mat
from functools import lru_cache

if not __debug__:
    raise RuntimeError('Enable assertions.')


@lru_cache(None)
def direction(c,j):
    return next(iter(project(c, '0'*j+'1'+'0'*(14-j))))


def assignments(b):
    keys = sorted(b)
    lower = {p:(b[p]+1)//2 for p in keys}
    lines = {tuple(p for p in keys if collinear(p,a,c)) for a,c in combinations(keys,2)}
    budget = 3-sum(comb(m,2) for m in lower.values())
    def walk(i,left):
        if i == len(keys):
            if all(sum(m[p] for p in r)<=4 for r in lines):
                yield m.copy()
            return
        p = keys[i]
        for v in range(lower[p],4):
            cost = comb(v,2)-comb(lower[p],2)
            if cost > left:
                break
            m[p] = v
            yield from walk(i+1,left-cost)
    m = {}
    yield from walk(0,budget)


def system(m):
    ex = [(i,j,4-i-j) for i in range(5) for j in range(5-i)]
    rows = []
    for (x,y,z),v in m.items():
        for a in range(v):
            for b in range(v-a):
                c = v-1-a-b
                rows.append([0 if i<a or j<b or k<c else
                             comb(i,a)*comb(j,b)*comb(k,c)*x**(i-a)*y**(j-b)*z**(k-c)
                             for i,j,k in ex])
    return fmpz_mat(rows)


def main():
    counts = Counter()
    survive = Counter()
    cases = Counter()
    ranks = Counter()
    distribution = Counter()
    for w in profiles:
        open_centers = 0
        for c,s in zip(blocks,w,strict=True):
            if s != '1':
                continue
            b = project(c,w)
            if line(b)>4:
                continue
            peak = {p:0 for p in b}
            for j,(B,v) in enumerate(zip(blocks,w,strict=True)):
                if B!=c and v!='0':
                    p = direction(c,j)
                    peak[p] = max(peak[p],int(v))
            trials = []
            accepted = []
            for m in assignments(b):
                cost = sum(max(0,peak[p]-m[p]) for p in b)
                trials.append(cost)
                if cost <= 4:
                    dim = 15-system(m).rank()
                    ranks[dim] += 1
                    accepted.append(dim)
            counts[len(c),min(trials)] += 1
            if accepted:
                survive[len(c),max(accepted)] += 1
                cases[len(c),len(accepted)] += 1
                open_centers += int(max(accepted)>0)
        distribution[open_centers] += 1
    assert distribution == {0:552,1:253,2:111,3:42,4:6}
    assert counts == {(1,0):21,(1,1):56,(1,2):167,(1,3):167,(1,4):92,(1,5):18,
                      (2,2):8,(2,3):36,(2,4):91,(2,5):211,(2,6):192,(2,7):78}
    assert sum(counts.values()) == 1137
    assert sum(cases.values()) == 638
    assert ranks == {0:20,2:460,3:95,4:213,5:18,6:1}
    assert sum(survive[i,0] for i in (1,2)) == 13
    assert sum(v for (i,k),v in survive.items() if k>0) == 625
    print('Center size and counts by minimum wedge cost 0 to 7')
    for i in (1,2):
        print(i,*(counts[i,j] for j in range(8)))
    print('Cases passing the wedge test:',sum(cases.values()))
    print('Trial multiplicities by quartic nullity:',sorted(ranks.items()))
    print('Center size and counts by largest quartic nullity 0 to 6')
    for i in (1,2):
        print(i,*(survive[i,j] for j in range(7)))
    print('Profiles by number of open centers:',sorted(distribution.items()))
    print('Before fixed lines: 625 open projections')
    print('Before fixed lines: at least 10315 birational projections of 10940')
if __name__=='__main__':
    main()
