"""Quadratic certificates for the degree-nine input of GST v3.94.

Uses the exact arithmetic and the saturated contrasts of moment.py.
Each record is [input, profile, word, covered, pole, V, X, W, products,
weights, squares]. X lists additional contrasts with residual degree two
and no forced interval. W lists weak comparisons. Squares are lists of
[index, coefficient]. Only weights belonging to equalities may be negative.
"""
import limit
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import sys

from moment import (LET, S, classes, split, setup, plus, sub, times, prod, sq,
                    eliminate, orbit)

if not __debug__:
    raise RuntimeError("Enable assertions")


def determinant(rows):
    if len(rows)==1:
        return rows[0][0]
    return sum((-1)**i*first[0]*determinant([v[1:] for j,v in enumerate(rows) if j!=i])
               for i,first in enumerate(rows) if first[0])


def relations(V):
    """Only dependencies actually verified over the integers are used."""
    pairs=[]
    for m in (3,4):
        for indices in combinations(range(len(V)),m):
            for cols in combinations(range(4),m-1):
                a=[[V[i][j] for j in cols] for i in indices]
                c=[(-1)**i*determinant(a[:i]+a[i+1:]) for i in range(m)]
                if not all(c):
                    continue
                if all(sum(V[i][j]*v for i,v in zip(indices,c))==0 for j in range(5)):
                    pos=sum(1<<i for i,v in zip(indices,c) if v>0)
                    neg=sum(1<<i for i,v in zip(indices,c) if v<0)
                    pairs.append((pos|neg,neg))
                break
    return pairs


def comparisons(p,w,r,V):
    """Find weak orders by testing all possible cuts at a generic real t."""
    n=len(w)
    marks=w[r+1:].swapcase()+w[:r+1]
    if marks[-1].islower():
        marks=marks.swapcase()
    k=n+(19-n)//2+4
    variables=list(range(1,n))
    info=[]
    for b in V:
        h,a,arcs,_=split(p,w,r,b)
        f=[sum(b[j] for j in S[c.upper()])*(-1 if c.islower() else 1) for c in marks]
        assert f[-1]==a
        visible=[i for i,x in enumerate(f,1) if x]
        indexed=[]
        for i,j in arcs:
            if i<0:
                indexed.append((i,j,None))
            else:
                indexed.append((i,j,k))
                variables.append(k)
                k+=1
        info.append((f,visible,indexed))
    deps=relations(V)
    possible=set()
    for gap in range(n):
        # Gap g has exactly g finite marks to its left.
        before={j for j in range(1,gap+1)}
        base=0
        options=[]
        for q,(f,vis,arcs) in enumerate(info):
            # Read the sign backwards or forwards from the last visible point.
            last=vis[-1]
            parity=int(f[last-1]<0)
            parity+=sum(not val for val in f[min(gap,last):max(gap,last)])
            for i,j,index in arcs:
                if i<0:
                    if gap<vis[0] or gap>=last:
                        options.append((q,None))
                elif gap<i:
                    parity+=1
                elif gap>=j:
                    before.add(index)
                else:
                    options.append((q,index))
            if parity%2:
                base|=1<<q
        assert len(set(q for q,_ in options))==len(options)
        for bits in product((0,1),repeat=len(options)):
            # For a bounded affine root the bit records that t is left of it.
            signs=base^sum(1<<q for (q,_),bit in zip(options,bits) if bit)
            if any(((signs^negative)&mask) in (0,mask) for mask,negative in deps):
                continue
            left=before|{i for (_,i),bit in zip(options,bits) if i is not None and not bit}
            possible.update((i,j) for i in variables for j in left if i not in left)
    return {(i,j) for i in variables for j in variables if i!=j and (i,j) not in possible}


def extra_points(p,w,r,b):
    """All finite samples for a contrast of residual degree two."""
    assert len(b)==5 and all(type(x) is int for x in b) and sum(b)==0 and any(b)
    d=classes(p,w)
    f={c:sum(b[j] for j in S[c]) for c in LET}
    hidden=[c for c in LET if d[c] and not f[c]]
    assert sum(d[c] for c in hidden)==7
    marks=w[r+1:].swapcase()+w[:r+1]
    if marks[-1].islower():
        marks=marks.swapcase()
    a=f[marks[-1].upper()]
    assert a
    pts=[]
    for i,c in enumerate(marks[:-1],1):
        v=f[c.upper()]*(-1 if c.islower() else 1)
        if v:
            u=sum(x.upper() in hidden for x in marks[i:-1])
            assert a*v*(-1)**u>0
            pts.append(i)
    return hidden,a,pts


def constraints(p,w,r,V,X,W,squares):
    assert type(r) is int and 0<=r<len(w)
    assert all(split(p,w,r,b) is not None for b in V)
    linear,strict,mom,ex,k=setup(p,w,r,V)
    flags=[]
    for b in V:
        arcs=split(p,w,r,b)[2]
        flags+=([1,1] if arcs and arcs[0][0]<0 else [0])
    assert len(flags)==len(mom)
    n=len(w)
    d=classes(p,w)
    t=w.upper()
    chart=t[r+1:]+t[:r]
    pos=lambda i:{i:1} if i>1 else {}
    hs=[c for c in S if d[c]-t.count(c)==2]
    tr={c:{n+i:1} for i,c in enumerate(hs)}
    start=n+len(hs)
    for b in X:
        h,a,pts=extra_points(p,w,r,b)
        sigma={start+i:b[i] for i in range(4) if b[i]}
        real=[pos(i) for i,c in enumerate(chart,1) if c in h]
        hidden=[tr[c] for c in hs if c in h]
        assert len(real)+2*len(hidden)==7
        Z=plus(*real,*hidden)
        W2=plus(*(times(2,sq(v)) for v in real),*(sq(v) for v in hidden))
        q0=plus(times(a*a,W2),times(2*a*a,sq(Z)),times(-4*a,prod(sigma,Z)))
        q1=times(4*a,sub(times(a,Z),sigma))
        for i in pts:
            point=pos(i)
            mom.append(plus(q0,prod(q1,point),times(4*a*a,sq(point))))
            ex.append([4*a*z for z in b[:4]]+[-a*a*int(c in h) for c in hs])
            flags.append(1)
    for v in squares:
        assert all(type(i) is type(c) is int and 2<=i<k for i,c in v)
        assert len(dict(v))==len(v) and v
        mom.append(sq(dict(v)))
        ex.append([0]*(4+len(hs)))
        flags.append(2)
    weak=comparisons(p,w,r,V)
    assert all(type(i) is type(j) is int and (i,j) in weak for i,j in W)
    nstrict=len(strict)
    strict.extend(sub(pos(j),pos(i)) for i,j in W)
    return linear,strict,mom,ex,k,flags,nstrict


def verify(p,w,r,V,X,W,pairs,weights,squares):
    linear,strict,mom,ex,k,flags,nstrict=constraints(p,w,r,V,X,W,squares)
    assert len(weights)==len(mom) and all(type(q) is int for q in weights)
    assert all(q>=0 or not flag for q,flag in zip(weights,flags))
    assert any(i<nstrict and j<nstrict for i,j,z in pairs) or any(
        q and flag==1 for q,flag in zip(weights,flags))
    terms=[]
    for i,j,a in pairs:
        assert type(i) is type(j) is type(a) is int and 0<=i<=j<len(strict) and a>0
        terms.append(times(a,prod(strict[i],strict[j])))
    f=plus(*terms,*(times(z,e) for z,e in zip(weights,mom)))
    v=[sum(z*b for z,b in zip(weights,col)) for col in zip(*ex)]
    assert not any(v[:4]) and all(q<=0 for q in v[4:])
    sol=eliminate(linear,k)
    rem=plus(*(times(c,prod(sol[i],sol[j])) for (i,j),c in f.items()))
    assert not rem
    return Counter(products=len(pairs),comparisons=len(W),contrasts=len(V),extras=len(X),
                   squares=len(squares),corrections=int(any(v[4:])))


def verify_all(rows,records):
    covered={}
    stats=Counter()
    for i,p,w,indices,r,*tail in records:
        assert type(i) is int and 1<=i<=len(rows) and tuple(rows[i-1])==(p,w)
        assert i in indices and all(type(j) is int for j in indices)
        images=orbit(p,w)
        assert indices==[j for j,(q,u) in enumerate(rows,1) if q==p and u in images]
        assert not set(indices).intersection(covered)
        stats.update(verify(p,w,r,*tail))
        covered.update({j:i for j in indices})
    return covered,stats


if __name__=='__main__':
    rows=[tuple(line.split()) for line in Path(sys.argv[1]).read_text(encoding='ascii').splitlines()]
    records=[json.loads(line) for line in Path(sys.argv[2]).read_text(encoding='ascii').splitlines()]
    covered,stats=verify_all(rows,records)
    print(len(records),'certificates cover',len(covered),'orders.',dict(stats))
    print('Representatives:',sorted(set(covered.values())))
    print('Covered:',sorted(covered))
