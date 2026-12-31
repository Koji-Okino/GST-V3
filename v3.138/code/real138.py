"""Simple-root certificates. All slots and weight indices start at zero."""
import limit
from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd, comb
from pathlib import Path
import csv, hashlib, json
import simple137
from cubic135 import rows, reflect, mul

root = Path(__file__).resolve().parents[1]
data = root / 'data'


def records():
    return json.loads((data/'real138.json').read_text('ascii'))


def orbits():
    path = data/'orbits119.tsv'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == 'aa96b56ccf48f6584b805cb86c8b5fb9307657efc5748b1c6adc037164e1e53e'
    with path.open(encoding='ascii', newline='') as f:
        table = list(csv.DictReader(f, delimiter='\t'))
    out = {}
    seen = set()
    for row in table:
        w = row['word']
        rev = w[0] + w[:0:-1].swapcase()
        group = {w, rev, reflect(w), reflect(rev)}
        assert len(group) == int(row['size']) and seen.isdisjoint(group)
        seen.update(group)
        for word in group:
            assert word[0] == 'A' and set(word.upper()) <= set('ABGKMILNO')
            assert all(word.upper().count(t) == 1 for t in 'ABGKM')
            assert all(word.upper().count(t) in (0,2) for t in 'ILNO')
        out[int(row['representative'])] = (w, group)
    assert len(out)==14 and len(seen)==48
    assert Counter(map(len,seen)) == {5:2, 7:20, 9:26}
    assert [k for k,(w,_) in out.items() if len(w)==9] == [6,10,11,13,16,22,23,39]
    return out


def basis(n,h):
    linear = list(range(1,n+1))
    second = [*range(30,30+h),*range(40,44)]
    return (set(combinations_with_replacement(linear,3))
            | set(product(linear,second)) | {(j,) for j in range(50,54)})


def check(rec):
    seed,w,k,squares,cert = rec
    assert type(k) is int and 0<=k<len(w)
    forms,n,h = simple137.start(w,'-',k)
    assert (n,h) == {9:(16,5),7:(15,6),5:(14,7)}[len(w)]
    S,E = simple137.build(w,'-',k)
    def vector(a):
        assert len(a)==n and any(a) and all(type(v) is int for v in a)
        return {(j,):v for j,v in enumerate(a,1) if v}
    extra = []
    for left,right in squares:
        f,L = vector(left),vector(right)
        assert f in forms[0]
        extra.append(mul(f,L,L))
    tests = S+E+extra
    space = basis(n,h)
    assert len(space)==comb(n+2,3)+n*(h+4)+4
    assert set().union(*tests)==space
    total = Counter()
    counts = [0,0,0]
    assert [i for i,_ in cert]==sorted(set(i for i,_ in cert))
    assert gcd(*(a for _,a in cert))==1
    for i,a in cert:
        assert type(a) is int and a and type(i) is int and 0<=i<len(tests)
        group = int(i>=len(S))+int(i>=len(S)+len(E))
        assert group==1 or a>0
        assert tests[i]
        counts[group]+=1
        for key,val in tests[i].items():
            total[key]+=a*val
    assert counts[0]>0 and counts[2]==len(squares)
    assert all(total[key]==0 for key in space)
    return [len(S),len(E),*counts,len(space)],tests


if __name__=='__main__':
    table=orbits()
    recs=records()
    ids=[r[0] for r in recs]
    assert ids==[6,10,11,13,16,22,23,39,4,5,7,8]
    assert ids[:8] == [i for i,(w,_) in table.items() if len(w)==9]
    assert len(rows)==165
    print('Input: 14 orbits, 48 signed orders. Nine marks: 8 orbits, 26 orders.')
    print('Seed Word PoleSlot Pole Finite S E Strict Equality Square Coefficients')
    totals=[]
    for rec in recs:
        i,w,k,sq,cert=rec
        assert table[i][0]==w
        counts,_=check(rec)
        totals.append(counts)
        print(i,w,k,w[k].upper(),w[k+1:]+w[:k].swapcase(),*counts)
    sums=list(map(sum,zip(*totals)))
    print('Totals',*sums)
    print('Nonzero weights',sum(sums[2:5]))
    print('Maximum weight digits',max(len(str(abs(a))) for rec in recs for _,a in rec[-1]))
    print('Remaining orbits',*[i for i in table if i not in ids])
    print('Remaining signed orders',sum(len(orbit) for i,(_,orbit) in table.items() if i not in ids))
