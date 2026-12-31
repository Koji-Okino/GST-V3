"""Exact degree and real-root tests for eleven distinct moving roots."""
import limit
from collections import Counter
from csv import DictReader
from itertools import combinations, product
from math import comb, lcm
from pathlib import Path
import sys
from pencil_check import D, E, ORDER, LINES, closure

ROOT = Path(__file__).resolve().parents[1]


def patterns():
    words = [s.split()[1].upper() for s in
             (ROOT/'data/survivors.txt').read_text('ascii').splitlines()]
    records = list(DictReader((ROOT/'results/f_assignments.tsv').read_text(
        'ascii').splitlines(), delimiter='\t'))
    assert len(words) == 48 and len(records) == 212
    for word in words:
        left, right = word.split('M')
        s = right + left
        if s.index('G') > s.index('K'):
            s = s[::-1]
        a, b = s.index('G'), s.index('K')
        assert not set('FHJ') & set(s)
        assert not set('ABIL') & set(s[a+1:b])
        assert 'N' not in s[:a] and 'O' not in s[b+1:]
    def marked(rows):
        return {''.join(x for x in ORDER[2:] if x in s) for s in rows}
    general = marked(words)
    double = marked(r['order'] for r in records)
    assert general == {'','I','L','N','O','IL','IO','LN','NO'}
    assert double == {'','I','L','N','O','IO','LN'}
    return general, double


def cases():
    for ep, marks in enumerate(patterns()):
        for v in product(range(2),range(2),*([range(3)]*7)):
            if sum(v) != 11 or (ep and v[2] != 1):
                continue
            m = dict.fromkeys(E, 0) | dict(zip(ORDER, v, strict=True))
            part = {x for x in ORDER[2:] if m[x] == 1 and not (ep and x == 'F')}
            if not any(part <= set(p) for p in marks):
                continue
            full = ''.join(x for x in ORDER[2:] if m[x] == 2)
            yield ep, ''.join(map(str,v)), full, m


def test(ep, m, full, c):
    s = {x:D[x]-m[x]-ep*(x=='F') for x in E}
    assert sum(s.values()) == 8-ep and sum(s[x] for x in c) == 0
    assert c in ('AJO','BHN')
    planes = {x:closure(c[:2]+x) for x in ORDER
              if x not in c and m[x] and not (ep and x == 'F')}
    d = {x:4-sum(s[y] for y in p)-2*ep*('F' in p) for x,p in planes.items()}
    for x,p in planes.items():
        assert d[x] >= sum(m[y] for y in p if y not in c and not (ep and y == 'F'))
    S = [x for x in d if m[x] == 1]
    T = [x for x in d if m[x] == 2]
    assert len(T) == len(full)-2
    if ep:
        step = 2
        if len(full) == 4:
            assert len(S) == 1
            cap = min(comb(d[x],2) for x in T)
            cap = min(cap, min(d[x]*(d[y]//2) for x in S for y in T))
        else:
            assert len(full) == 3 and len(S) == 3
            cap = min(d[x]*d[y] for x,y in combinations(S,2))
    else:
        step = lcm(*(2*d[x] for x in S), *(d[x] for x in T))
        if len(full) == 4:
            assert len(S) == 2
            cap = min(d[x]*comb(d[y],2) for x in S for y in T)
            cap = min(cap, min(d[S[0]]*d[S[1]]*(d[y]//2) for y in T))
        else:
            assert len(full) == 5 and not S
            cap = min(comb(d[x],2)*(d[y]//2) for x in T for y in T if x != y)
    possible = list(range(step, cap+1, step))
    desc = ','.join(x+str(d[x]) for x in d)
    if not possible:
        return 'degree', desc, step, cap, '-'
    for x in S:
        for y in T:
            if y not in 'FHJ' or d[x] != 3 or planes[y] != planes[x]:
                continue
            if len(full) != 4:
                continue
            if ep and possible == [2]:
                return 'cubic', desc, step, cap, x+y
            if not ep and possible == [6] and all(d[u] == 3 for u in S):
                return 'cubic', desc, step, cap, x+y
    return 'open', desc, step, cap, ','.join(map(str,possible))


def results():
    for ep,w,full,m in cases():
        assert all(sum(D[x]+m[x] for x in c) <= 10 for c in LINES)
        centers = [c for c in LINES if sum(D[x]+m[x] for x in c) == 10]
        tests = [(c,*test(ep,m,full,c)) for c in centers]
        status = 'free'
        if tests:
            status = 'open'
            for reason in ('cubic','degree'):
                if any(t[1] == reason for t in tests):
                    status = reason
        yield ep,w,full,status,tests


def main():
    if len(sys.argv) > 2:
        raise SystemExit('Usage: python -B code/eleven.py [OUTPUT.tsv]')
    rows = list(results())
    counts = Counter((e,len(f),r) for e,w,f,r,t in rows)
    print('Flag | full | degree | cubic | open center | no center')
    for e,k in [(0,4),(0,5),(1,3),(1,4),(1,5)]:
        print(e,k,*[counts[e,k,r] for r in ('degree','cubic','open','free')])
    expected = {(0,4):(38,2,6,54), (0,5):(20,0,0,46), (1,3):(0,0,4,4),
                (1,4):(19,4,6,28), (1,5):(0,0,0,6)}
    assert len(rows) == len({w for e,w,f,r,t in rows}) == 237
    assert all(tuple(counts[e,k,r] for r in ('degree','cubic','open','free')) == tally
               for (e,k),tally in expected.items())
    assert Counter(len(t) for e,w,f,r,t in rows) == {0:138,1:96,2:3}
    assert all(r == 'degree' for e,w,f,r,t in rows if len(t) == 2)
    cubic = {w for e,w,f,r,t in rows if r=='cubic'}
    reps = {'112212002','101212022','101212202'}
    def mirror(w):
        return ''.join(w[i] for i in (1,0,2,5,6,3,4,8,7))
    assert cubic == reps | {mirror(w) for w in reps}
    statuses = {w:r for e,w,f,r,t in rows}
    assert all(statuses[mirror(w)] == r for w,r in statuses.items())
    print('237 inputs, 77 degree and 6 real cubic exclusions, 154 remaining.')
    print('Of 99 vectors with saturated lines, 16 remain. None has both lines saturated.')
    lines=['epsilon\tmotion_'+ORDER+'\tfull\tstatus\tcenters\tdegrees\tstep\tcap\twitness_or_n']
    for e,w,f,r,t in rows:
        fields = ['|'.join(str(u[i]) for u in t) or '-' for i in (0,2,3,4,5)]
        lines.append('\t'.join([str(e),w,f,r,*fields]))
    data = ('\n'.join(lines)+'\n').encode('ascii')
    if len(sys.argv) == 2:
        Path(sys.argv[1]).write_bytes(data)
    else:
        assert (ROOT/'results/eleven.tsv').read_bytes() == data


if __name__ == '__main__':
    main()
