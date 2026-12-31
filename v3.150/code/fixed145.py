#!/usr/bin/env python3
"""Test quartic systems for fixed factors and extra marked multiplicities."""
import limit
from collections import Counter
from functools import lru_cache, reduce
from flint import fmpz_mpoly_ctx
from projection145 import base, blocks, profiles, project, line
from quartic145 import direction, assignments, system

if not __debug__:
    raise RuntimeError('Enable assertions.')

R = fmpz_mpoly_ctx.get(('x','y','z'))
x,y,z = R.gens()
U,V = z*(x*x-x*y+y*y-z*z), x*y*(x-y)
ex = [(i,j,4-i-j) for i in range(5) for j in range(5-i)]


@lru_cache(None)
def test(record):
    m = dict(record)
    M = system(m)
    K,d = M.nullspace()
    assert M.rank()+d == 15
    if not d:
        return None
    assert K.rank() == d and not any((M*K).entries())
    forms = [R.from_dict({e:int(K[i,j]) for i,e in enumerate(ex)}) for j in range(d)]
    divisor = reduce(lambda f,g:f.gcd(g),forms)
    for q in m:
        stronger = m.copy()
        stronger[q] += 1
        assert system(stronger).rank() > M.rank()
    if set(m) == base and sorted(m.values()) == [1]*7+[2,2]:
        assert d == 2 and divisor.total_degree() == 1
        p,q = [p for p in m if m[p] == 2]
        assert divisor(*p) == divisor(*q) == 0
        for F in (U,V):
            assert all(not F(*a) for a in m)
        return -d
    assert divisor.total_degree() == 0
    return d


def main():
    sizes = Counter()
    cases = Counter()
    mark_tests = 0
    distribution = Counter()
    removed = []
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
            for m in assignments(b):
                if sum(max(0,peak[p]-m[p]) for p in b)>4:
                    continue
                d = test(tuple(sorted(m.items())))
                if d is not None:
                    sizes[d] += 1
                    trials.append(d)
                    mark_tests += len(m)
            if trials and max(trials)>0:
                open_centers += 1
                cases[len(c)] += 1
            elif trials:
                removed.append((w,''.join(str(i+1) for i in c),len(trials)))
        distribution[open_centers] += 1
    assert sizes == {-2:16,2:444,3:95,4:213,5:18,6:1}
    assert cases == {1:503,2:120}
    assert removed == [('110001122132211','45',2),('110001221221122','34',6)]
    assert distribution == {0:552,1:254,2:111,3:41,4:6}
    assert mark_tests == 5676
    print('Nonempty quartic systems:',sum(sizes.values()))
    print('Systems with a fixed line:',sizes[-2])
    print('Strict rank increases on raising one marked order:',mark_tests)
    print('Exclusions: profile, center, number of nonempty systems')
    for row in removed:
        print(*row)
    print('Open by center size:',sorted(cases.items()))
    print('Profiles by number of open centers:',sorted(distribution.items()))
    print('Remaining double-cover candidates:',sum(cases.values()))
    print('Birational projections: at least',10940-sum(cases.values()),'of 10940')


if __name__=='__main__':
    main()
