"""Four simultaneous doubles: linear and bilinear certificates over Z.

Run from any directory with Python 3.10 or newer. Only the standard
library and the two archived modules limit and double119 are required.
The signed orders and cert.json are the exact v3.119 inputs.
"""
from double119 import (DATA, orders, contrasts, possible, verify, check_orders)
from itertools import pairwise
from math import gcd
import json

def grow4(w,D=''):
    if len(D)==4:
        yield w,D
        return
    for q in 'FHIJLNO':
        if q in w.upper() or D and q<D[-1]:
            continue
        for i in range(1,len(w)+1):
            for c in (q,q.lower()):
                u=w[:i]+c+w[i:]
                if possible(u,D+q):
                    yield from grow4(u,D+q)

def validate(w0,records):
    for z,d,q,v in records:
        assert 1<=len(set(d))==len(d)<=4 and set(d)<=set('FHIJLNO')
        assert not set(d).intersection(w0.upper())
        assert all(z.upper().count(c)==1 for c in d)
        assert ''.join(c for c in z if c.upper() not in d)==w0
        verify(z,d,q,v)

def covered(w,D,records):
    return any(set(d)<=set(D) and
               z==''.join(c for c in w if c.upper() not in D or c.upper() in d)
               for z,d,q,v in records)

def pair_system(w,D,q,r):
    """Use x-coordinates Q=infinity, R=0 and y=-1/x."""
    n=len(w)
    marks=[j for j in range(n) if w[j].upper() not in (q,r)]
    hidden=[c for c in 'FHIJLNO' if c not in w.upper()]
    m=len(marks)+len(hidden)+1
    def unit(k):return tuple(int(i==k) for i in range(m))
    zero=unit(-1)
    def diff(a,b):return tuple(x-y for x,y in zip(a,b))
    def vecs(q,r):
        start=w.upper().index(q)
        path=(w+w.swapcase())[start:start+n+1]
        idx=path.upper().index(r)
        coords=[unit(marks.index((start+j)%n)) if (start+j)%n in marks else zero for j in range(n+1)]
        A=set(diff(coords[i],coords[i+1]) for i in range(1,n-1))
        E=set()
        res=set()
        for f,t in contrasts:
            if not f[q]:continue
            z=list(unit(m-1))
            for j,c in enumerate(path[1:-1],1):
                if f[c]:continue
                z=[a-b*(1+int(c.upper() in D)) for a,b in zip(z,coords[j])]
            for j,c in enumerate(hidden):
                if not f[c]:z[len(marks)+j]-=1
            z=tuple(z)
            pos=[j for j,c in enumerate(path) if f[c]]
            gaps=[]
            for i,j in pairwise(pos):
                parity=sum(1+int(c.upper() in D) for c in path[i+1:j])
                if f[path[i]]*f[path[j]]*(-1)**parity<0:gaps.append((i,j))
            assert len(gaps)<=t and (t-len(gaps))%2==0
            if f[r] and t in (1,2):
                sign=(-1)**sum(j<=idx for i,j in gaps)
                res.add((t,z,sign,len(gaps)))
            if t==0:E.add(z)
            elif len(gaps)==t:
                if gaps[0][0]>0:
                    low=tuple(sum(coords[i][k] for i,j in gaps) for k in range(m))
                    A.add(diff(low,z))
                if gaps[-1][1]<n:
                    high=tuple(sum(coords[j][k] for i,j in gaps) for k in range(m))
                    A.add(diff(z,high))
        return sorted(A),sorted(E),sorted(res)
    A,E,V=vecs(q,r)
    B,F,W=vecs(r,q)
    # A degree-two residual has the same product sign in either chart.
    assert {e for e in V if e[0]==2}=={e for e in W if e[0]==2}
    assert {e[1] for e in V if e[0]==1}=={e[1] for e in W if e[0]==1}
    U=[unit(i) for i in range(m)]
    def prod(a,b):return tuple(x*y for x in a for y in b)
    X=prod(U[0],U[0])
    strict=[prod(a,b) for a in A for b in B]
    weak=[]
    eq=[prod(e,u) for e in E for u in U]+[prod(u,f) for f in F for u in U]
    for i in range(1,len(marks)):eq.append(diff(prod(U[i],U[i]),X))
    for i in range(len(marks),len(marks)+len(hidden)):
        T=prod(U[i],U[i]);weak.append(diff(prod(zero,zero),T));strict.append(diff(T,tuple(4*a for a in X)))
    for t,z,s,l in V:
        T=prod(z,z)
        if t==1:eq.append(diff(T,X))
        if t==2:weak.append(tuple(-s*a for a in T))
    return strict,weak,eq

def check_bilinear(w,d,q,r,pairs):
    assert q in d and r in d and q!=r
    A,B,E=pair_system(w,d,q,r)
    rows=A+B+E
    total=[0]*len(rows[0])
    last=-1
    for idx,c in pairs:
        assert type(idx)==type(c)==int and c!=0
        assert last<idx<len(rows)
        if idx<len(A)+len(B):
            assert c>0
        last=idx
        for j,v in enumerate(rows[idx]):
            total[j]+=v*c
    assert pairs[0][0]<len(A)
    assert not any(total)
    assert gcd(*(c for i,c in pairs))==1
    return len(pairs),max(abs(c) for i,c in pairs)

def main():
    check_orders()
    old,new,bi=[json.loads((DATA/(key+'.json')).read_text('ascii'))
                for key in ('cert','oneaxis','twoaxis')]
    assert set(old)==set(new)==set(map(str,orders))
    assert len(contrasts)==165
    print('row, initial, after archived, after new linear, final')
    summary=[]; left=[]
    for i,w0 in orders.items():
        earlier=old[str(i)]
        added=new[str(i)]
        validate(w0,earlier)
        validate(w0,added)
        a=list(grow4(w0))
        b=[(w,d) for w,d in a if not covered(w,d,earlier)]
        c=[(w,d) for w,d in b if not covered(w,d,added)]
        left.extend([i,w,d] for w,d in c)
        summary.append((len(a),len(b),len(c)))
        print(i,len(a),len(b),len(c),0)
    assert [t[:3] for t in bi]==left
    totals=[sum(col) for col in zip(*summary)]
    print('totals',*totals,0)
    print('linear certificates, archived and new:',sum(map(len,old.values())),sum(map(len,new.values())))
    assert totals==[1772,755,13]
    assert (sum(map(len,old.values())),sum(map(len,new.values())),len(bi))==(49,162,13)
    assert max(abs(c) for *_,lst in bi for j,c in lst)==1473397891082
    print('row, word, doubles, two poles, nonzero weights, maximum magnitude')
    for i,w,d,q,r,pairs in bi:
        print(i,w,d,q+r,*check_bilinear(w,d,q,r,pairs))
    print('All 13 bilinear identities certified over the integers.')

if __name__=='__main__':
    main()
