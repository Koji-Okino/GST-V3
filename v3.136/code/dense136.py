"""Dense integer check. Certify each multiplier by its cube's strict sign."""
import limit
from dense135 import dense
from square136 import data, indices


def verify(w,d,pairs,cert):
    keys,S,E,_,basis = dense(w,d)
    def linear(a):
        assert len(a) == len(basis) and all(type(v) is int for v in a) and any(a)
        return sum((v*x for v,x in zip(a,basis)),0*basis[0])
    W = []
    strict = {f.vector for f in S}
    for left,right in pairs:
        f,L = linear(left),linear(right)
        assert (f*f*f).vector in strict
        W.append((L*L)*f)
    counts = indices(cert,len(S),len(E),len(W))
    rows = S + E + W
    total = [0]*len(keys)
    for j,v in cert:
        for k,x in enumerate(rows[j].vector):
            total[k] += x*v
    assert len(total)==476 and not any(total)
    assert all(any(rows[j].vector) for j,v in cert)
    for k,x in enumerate(rows[cert[0][0]].vector):
        total[k] += x
    assert any(total)
    # Cross-check every source column only after independent summation.
    from cubic135 import build
    S2,E2,empty = build(w,d,w.upper().index(d))
    assert not empty
    for U,V in ((S,S2),(E,E2)):
        for f,g in zip(U,V,strict=True):
            assert {a:t for a,t in zip(keys,f.vector) if t} == g
    return [len(S),len(E),len(W),len(keys),*counts]


if __name__ == '__main__':
    stats = []
    print('Representative, word, double, strict, equality, square, coordinates, selected weights')
    for i,w,d,pairs,cert in data('square136'):
        result = verify(w,d,pairs,cert)
        stats.append(result)
        print(i,w,d,*result)
    print('Totals',*map(sum,zip(*stats)))
    print('All dense identities and first-weight unit changes verified.')
