"""Verify orders, reflection, pole choices and five cubic identities."""
import limit
from pathlib import Path
from collections import Counter
import hashlib, json, math
import cubic135 as double
import simple137 as simple

root = Path(__file__).resolve().parents[1]
def data(name):
    return json.loads((root/'data'/(name+'.json')).read_text('ascii'))

def coverage():
    original = (root/'data/orders136.json').read_bytes()
    assert hashlib.sha256(original).hexdigest() == '7386a61ed0e5e4268cb3ecf149249e1a1e41adf4e2a7604fda2d69b3d375893e'
    orders = data('orders136')
    used = []
    for w in [v[1] for v in data('cubic137')]+[data('quartic137')['word']]:
        rw = double.reflect(w)
        assert len(w)==6 and w!=rw and double.reflect(rw)==w
        for s in (w,rw):
            (d,) = [c for c in s.upper() if c in double.quadratic]
            assert sorted(s.upper().replace(d,'')) == sorted('ABGKM')
            used.append([2,s,d])
        print(w,rw)
    assert sorted(used)==orders and len(orders)==12

def cubic(record):
    i,w,d,k,pairs,cert = record
    assert [i,w,d] in data('orders136') and 0<=k<len(w)
    is_double = w[k].upper()==d
    mod = double if is_double else simple
    n = 11 if is_double else 14
    base, count, h = mod.start(w,d,k)
    assert (count,h)==(n,6)
    S,E = mod.build(w,d,k)[:2]
    def linear(a):
        assert len(a)==n and all(type(v)is int for v in a) and any(a)
        return {(j,):v for j,v in enumerate(a,1) if v}
    extra=[]
    for f,L in pairs:
        f,L=linear(f),linear(L)
        assert f in base[0]
        extra.append(double.mul(f,L,L))
    assert double.uniq(extra)==extra
    tests=S+E+extra
    assert all(type(i)is int and 0<=i<len(tests) and type(v)is int and v for i,v in cert)
    assert [i for i,v in cert]==sorted(set(i for i,v in cert))
    assert math.gcd(*(v for i,v in cert))==1
    group=[(i>=len(S))+(i>=len(S)+len(E)) for i,v in cert]
    assert all(g==1 or v>0 for g,(_,v) in zip(group,cert))
    assert group.count(0)>0 and group.count(2)==len(pairs)
    total = Counter()
    for i,v in cert:
        assert tests[i]
        total.update(double.scl(v,tests[i]))
    assert not any(total.values())
    size=math.comb(n+2,3)+10*n+4
    assert len(set().union(*tests))==size
    counts=[group.count(i) for i in range(3)]
    return [*map(len,base),len(S),len(E),*counts,size],tests

if __name__=='__main__':
    coverage()
    print('165 contrasts, 12 input orders, 6 disjoint pairs.')
    print('Word Pole Finite A1 B1 A2 B2 A3 B3 S E Positive Equality Square Coefficients')
    results=[]
    for row in data('cubic137'):
        _,w,d,k,*_=row
        counts,_=cubic(row)
        print(w,w[k].upper(),w[k+1:]+w[:k].swapcase(),*counts)
        results.append(counts)
    print('Totals',*map(sum,zip(*results)))
