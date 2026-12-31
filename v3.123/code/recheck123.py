"""Reconstruct the log identities directly from signed block evaluations.

This program uses adjusted signs on the whole lifted order. It does not
import any of the other verification programs.
"""
from itertools import product, combinations
from math import gcd
from pathlib import Path
from collections import Counter
import json
import sys

if not __debug__:
    raise RuntimeError('Assertions are required')


def prepare(word,doubled):
    labels=word.upper()
    missing=set("FHIJLNO")-set(labels)
    assert len(doubled)==len(set(doubled))==2
    assert set(doubled)<=set('FHIJLNO')
    assert sorted(labels+2*''.join(missing)+doubled)==sorted("ABGKM"+"FHIJLNO"*2)
    count=0
    for a,b,c,d in product(range(-2,3),repeat=4):
        e=-(a+b+c+d)
        if abs(e)>2 or gcd(a,b,c,d,e)!=1:
            continue
        if next(t for t in (a,b,c,d,e) if t)<0:
            continue
        count+=1
        table=dict(A=a,B=b,F=a+b,G=a+c,H=a+d,I=a+e,
                   J=b+c,K=b+d,L=b+e,M=c+d,N=c+e,O=d+e)
        values=[table[x.upper()]*(1 if x.isupper() else -1) for x in word]
        old=Counter({x:1 for x in missing if table[x]==0})
        visible=[]
        # Divide out the real invisible factors by changing the sign
        # after each invisible simple root. Conjugate pairs have no flips.
        parity=1
        for i,t in enumerate(values):
            if t:
                visible.append((i,t*parity))
            else:
                old[i]=2 if labels[i] in doubled else 1
                parity*=(-1)**old[i]
        residual=9-sum(old.values())-sum(old[x] for x in missing)
        assert residual>=0 and visible
        first,v=visible[0]
        nxt=visible[1:]+[(first,v*(-1)**residual)]
        gaps=[(j,k) for (j,u),(k,t) in zip(visible,nxt) if u*t<0]
        assert len(gaps)<=residual
        if len(gaps)==residual:
            old['delta']=-1
            yield values,old,gaps
    assert count==165


def row_blocks(word,doubled,one_pair=None):
    n=len(word)
    tests=list(prepare(word,doubled))
    strict=[]
    equal=[]
    for r,s in ([one_pair] if one_pair is not None else combinations(range(n),2)):
        assert 0<=r<s<n
        def make(terms):
            result=Counter()
            for k,m in terms.items():
                if k in ('2','3') or one_pair is not None:
                    result[k]+=m
                else:
                    assert k not in (r,s)
                    for pole,factor in ((r,m),(s,-m)):
                        ix=tuple(sorted([pole,k])) if isinstance(k,int) else (pole,k)
                        result[ix]+=factor
            return frozenset((k,v) for k,v in result.items() if v)
        strict.extend([make({'2':1}),make({'3':1,'2':-1}),make({'2':2,'3':-1})])
        direct=list(range(r,s+1))
        reverse=[(r-j)%n for j in range(n-s+r+1)]
        for arc in (direct,reverse):
            strict.extend(make({j:1,i:-1}) for i,j in zip(arc[1:-2],arc[2:-1]))
        for values,old,gaps in tests:
            if not values[r]*values[s]:
                continue
            base=old.copy()
            for pole,m in ((s,1),(r,-1)):
                q=abs(values[pole])
                for p in (2,3):
                    while q%p==0:
                        q//=p
                        base[str(p)]+=m
                assert q==1
            if not gaps:
                equal.append(make(base))
                continue
            lo=[]
            hi=[]
            for j,k in gaps:
                forward=j in direct and k in direct and direct.index(j)<direct.index(k)
                backward=j in reverse and k in reverse and reverse.index(k)<reverse.index(j)
                assert forward!=backward
                lo.append(j if forward else k)
                hi.append(k if forward else j)
            if r not in lo:
                f=base.copy()
                f.update(lo)
                strict.append(make({k:-v for k,v in f.items()}))
            if s not in hi:
                f=base.copy()
                f.update(hi)
                strict.append(make(f))
    if one_pair is not None:
        return strict,equal
    return list(dict.fromkeys(strict)),list(dict.fromkeys(equal))


def weak(n):
    for i,j,k,l in combinations(range(n),4):
        for total in (2,3,4):
            for a in sorted({1,total-1}):
                b=total-a
                w={(i,k):total,(j,l):total,(i,j):-a,(k,l):-a,(i,l):-b,(j,k):-b}
                # The constant term is log(a^a b^b / total^total).
                for v,power in ((a,a),(b,b),(total,-total)):
                    for p in (2,3):
                        while v%p==0:
                            w[str(p)]=w.get(str(p),0)+power
                            v//=p
                    assert v==1
                yield list(w.items())


def check(rows,weights,nstrict,equalrange):
    assert weights and gcd(*(x for j,x in weights))==1
    balance=Counter()
    last=-1
    has_strict=False
    for j,c in weights:
        assert type(j)==type(c)==int and last<j<len(rows)
        assert c and (c>0 or j in equalrange)
        has_strict|=j<nstrict
        for x,b in rows[j]:
            balance[x]+=b*c
        last=j
    assert has_strict and not any(balance.values())


def run(data):
    def read(name):
        return json.loads((data/(name+'.json')).read_text('ascii'))
    start=read('two450')
    left=set(map(tuple,start))
    assert len(start)==len(left)==450
    total=0
    multipliers=0
    for file,count in [('ratio123',250),('shared123',49),('ptolemy123',43)]:
        certs=read(file)
        assert len(certs)==count
        for cert in certs:
            if file=='ratio123':
                w,d,r,s,weights=cert
                pair=(r,s)
            else:
                w,d,weights=cert
                pair=None
            left.remove((w,d))
            strict,equal=row_blocks(w,d,pair)
            rows=strict+equal
            eq=range(len(strict),len(rows))
            if file=='ptolemy123':
                assert weights[-1][0]>=len(rows)
                rows.extend(weak(len(w)))
            check(rows,weights,len(strict),eq)
            total+=1
            multipliers+=len(weights)
        assert sorted(left)==list(map(tuple,read('two'+str(len(left)))))
        print(file,'identities',count,'remaining',len(left))
    assert total==342 and len(left)==108
    print('Checked',total,'identities with',multipliers,'nonzero multipliers')
    return left


if __name__=='__main__':
    run(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'data')
