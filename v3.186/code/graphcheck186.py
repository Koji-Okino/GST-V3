"""Exhaust the residual subgraphs for (51) and the packing bound (54).

Each state is a vector of remaining edge multiplicities.  A unit is a
triangle or a matching with two copies of each edge.  Generate units by
the degree test on all subvectors and compute all possible packings,
including nonmaximal ones.  The local geometric hypotheses are inputs.
"""
from csv import DictReader
from functools import lru_cache
from itertools import product
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]
run_path(str(ROOT / 'code' / 'limit.py'))
E = '12 13 14 15 23 24 25 34 35 45'.split()


def packings(cap):
    units = {}
    for sub in product(*(range(v+1) for v in cap)):
        if sum(sub) not in (3, 4):
            continue
        deg = [sum(v for e, v in zip(E, sub) if i in e) for i in '12345']
        active = ''.join(i for i, v in zip('12345', deg) if v)
        if max(deg) > 2 or 1 in deg:
            continue
        if sum(sub) == 3:
            units['T'+active] = sub
        elif sub.count(2) == 2:
            units['H' + ''.join(e for e, v in zip(E, sub) if v)] = sub

    @lru_cache(None)
    def solve(c):
        result = {(): c}
        for name, cost in units.items():
            left = tuple(a-b for a,b in zip(c, cost))
            if min(left) >= 0:
                for key, rem in solve(left).items():
                    result[tuple(sorted((name,)+key))] = rem
        return result

    return solve(cap)


def main():
    with (ROOT/'data'/'gap185.tsv').open(encoding='ascii') as f:
        rows = [r for r in DictReader(f, delimiter='\t')
                if (r['n'], r['E']) == ('15', '8')]
    assert len(rows) == 37
    stars, parity, selected = [], [], {}
    for i, r in enumerate(rows, 1):
        w = list(map(int, r['profile']))
        # A split separates the two ends iff its bit mask meets exactly one.
        masks = [sum(1 << (int(j)-1) for j in s) for s in [*'12345', *E]]
        cap = tuple(15 - sum(v for m, v in zip(masks, w)
                             if (m & edge) in (0, edge)) for edge in masks[5:])
        assert cap == tuple(map(int, r['edges'].split(','))) and sum(cap) == 8
        odd = sum(v % 2 for v in w[5:])
        bound = max(0, odd//2-2)
        choices = packings(cap)
        supply = max(map(len, choices))
        if supply < bound:
            parity.append(i)
        if w[:5] == [1]*5 and all('5' in e for e,v in zip(E,cap) if v):
            stars.append(i)
        selected[i] = {key: tuple(e for e,v in zip(E,rem) for _ in range(v))
                       for key,rem in choices.items() if key}
        if i in (11, 12, 22, 27, 34, 35, 36, 37):
            print('Row', i, 'need', bound, 'maximum', supply, 'units',
                  ','.join(sorted(k[0] for k in choices if len(k)==1)) or '-')
    assert parity == [11,12,27,34] and stars == [19,21,31]
    assert set(selected[11]) == {('H2345',), ('T235',)}
    assert set(selected[12]) == {('T245',), ('T345',)}
    assert selected[22] == {('H2435',): ('45',)*4}
    assert set(selected[35]) == {('H1345',), ('H2345',), ('H1345','H2345')}
    for i, key, rest in [(36, ('T245','T345'), ('12','13')),
                         (37, ('T125','T345'), ('12','34'))]:
        assert {k:v for k,v in selected[i].items() if len(k)>=2} == {key:rest}
        assert all(rows[i-1]['profile'][5+E.index(e)]=='2' for e in rest)
    print('37 capacity vectors checked. Parity exclusions 11,12,27,34. Stars 19,21,31.')


if __name__ == '__main__':
    main()
