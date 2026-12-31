"""Recompute the signs, tests, square products and weighted sums densely."""
import limit
from real138 import records, check
from series138 import dense


def compare(rec):
    seed,w,k,pairs,cert=rec
    counts,columns=check(rec)
    basis,S,E,strict,x=dense(w,'-',k)
    assert [len(S),len(E)]==counts[:2]
    extra=[]
    for left,right in pairs:
        f,L = [sum((u*z for u,z in zip(vec,x,strict=True)),0*x[0]) for vec in (left,right)]
        assert any(f.vector==z.vector for z in strict)
        extra.append((f*L)*L)
    tests=S+E+extra
    for col,target in zip(tests,columns,strict=True):
        assert {k:z for k,z in zip(basis,col.vector,strict=True) if z}==target
    total=[0]*len(basis)
    for j,a in cert:
        for t,b in enumerate(tests[j].vector):
            if b:
                total[t]+=a*b
    assert not any(total)
    # Change one weight at a time, always restoring the starting sum.
    for j,a in cert:
        vec=tests[j].vector
        for t,b in enumerate(vec):
            if b:
                total[t]+=(a+1)*b-a*b
        assert any(total)
        for t,b in enumerate(vec):
            if b:
                total[t]-=b
    assert not any(total)
    print(seed,w,'matched columns',len(S),len(E),len(extra),'zero entries',len(basis),'unit changes',len(cert))
    return len(S),len(E),len(extra),len(basis),len(cert)


if __name__=='__main__':
    print('Totals',*map(sum,zip(*(compare(row) for row in records()))))
