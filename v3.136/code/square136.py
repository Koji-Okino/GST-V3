"""Exact integer verification of the new certificates, using v3.135 tests.

Each JSON record contains the original representative, word, double,
pairs of integer vectors (f, L), and nonzero entries (column, weight).
Columns are zero-based in the order strict, equality, f times L squared.
Within weight one the order is nonzero finite marks, hidden sums in
F,H,I,J,L,N,O order, then the common root sum.
"""
import limit
import hashlib
from math import gcd
from pathlib import Path
import json
from collections import Counter
import cubic135 as c

root = Path(__file__).resolve().parents[1]
def data(name):
    return json.loads((root / "data" / (name + ".json")).read_text("ascii"))


def indices(cert, ns, ne, nw):
    assert all(type(i) is type(v) is int and 0 <= i < ns + ne + nw and v
               for i, v in cert)
    assert [i for i,v in cert] == sorted(set(i for i,v in cert))
    assert gcd(*(v for i,v in cert)) == 1
    groups = [int(i >= ns) + int(i >= ns+ne) for i,v in cert]
    assert all(g == 1 or v > 0 for g,(i,v) in zip(groups,cert))
    assert groups.count(0) > 0 and groups.count(2) == nw
    return [groups.count(g) for g in range(3)]


def verify(w,d,pairs,cert):
    k = w.upper().index(d)
    (strict,*_),n,_ = c.start(w,d,k)
    S,E,empty = c.build(w,d,k)
    assert not empty
    def linear(a):
        assert len(a) == n and all(type(v) is int for v in a) and any(a)
        return {(i,):v for i,v in enumerate(a,1) if v}
    extra = []
    for left,right in pairs:
        f,L = linear(left),linear(right)
        assert f in strict and c.mul(f,f,f) in S
        extra.append(c.mul(f,L,L))
    assert len(c.uniq(extra)) == len(extra)
    counts = indices(cert,len(S),len(E),len(extra))
    rows = S + E + extra
    residual = Counter()
    for j,v in cert:
        assert rows[j]
        residual.update(c.scl(v,rows[j]))
    assert not any(residual.values())
    # A unit increase of any selected weight changes the residual by
    # the corresponding nonzero row. Test the first strict one explicitly.
    residual.update(rows[cert[0][0]])
    assert any(residual.values())
    return counts


def main():
    assert hashlib.sha256((root/'data/orders135.json').read_bytes()).hexdigest() == (
        'f8617d5f8f815f22e0eda40ff4496f323a95b6298e801c242821fc2ed4db8856')
    orig,certs,kept = map(data,('orders135','square136','orders136'))
    gone = [r[:3] for r in certs]
    last = data('simple136')[:3]
    assert last == [5,'AlGkImBi','L'] and last in orig and last not in gone
    assert kept == [r for r in orig if r not in gone and r != last]
    kept = [r for r in orig if r not in gone]
    assert gone == [r for r in orig if r not in kept]
    assert len(gone) == 11 and len(kept) == 13
    assert all(len(w) == 8 for i,w,d in gone)
    counts = []
    print('Representative, word, double, positive weights, equality weights, square weights')
    for i,w,d,pairs,cert in certs:
        result = verify(w,d,pairs,cert)
        counts.append(result)
        print(i,w,d,*result)
    print('Integer identities',len(counts),'totals',*map(sum,zip(*counts)))
    print('Maximum absolute weight',max(abs(v) for *_,cert in certs for _,v in cert))
    for k in (6,8):
        profile = Counter(d for i,w,d in kept if len(w)==k)
        print('Marks',k,c.quadratic,*(profile[q] for q in c.quadratic),'total',sum(profile.values()))
    words = {w for r,w,d in kept}
    pairs = {tuple(sorted([w,c.reflect(w)])) for w in words if c.reflect(w) in words}
    assert len(pairs) == 6 and len({s for p in pairs for s in p}) == 12
    assert all(len(x) == len(y) == 6 and c.reflect(y)==x and c.reflect(x)==y for x,y in pairs)
    print('After the square tests',len(kept),'disjoint pairs',len(pairs),'class bound',len(kept)-len(pairs))
    print('All first-weight unit changes detected.')


if __name__ == '__main__':
    main()
