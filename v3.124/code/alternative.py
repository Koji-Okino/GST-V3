"""Alternative construction of the original rows, adapted from v3.123 recheck123.py."""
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


def restore(w,d):
 def convert(key):
  if isinstance(key,tuple) and isinstance(key[1],str):
   return ('v' if key[1]=='delta' else key[1],key[0])
  return key
 return [[{convert(k):v for k,v in row} for row in block] for block in row_blocks(w,d)]
def triples(w,d):
 def dist(a,b):return Counter({tuple(sorted([a,b])):1})
 for a,b,c,k in combinations(range(len(w)),4):
  yield [dist(a,c)+dist(b,k),dist(a,b)+dist(c,k),dist(a,k)+dist(b,c)]
 for vals,old,gaps in prepare(w,d):
  if len(gaps)!=1:continue
  start=gaps[0][1]
  I=[(start+j)%len(w) for j in range(len(w)) if vals[(start+j)%len(w)]]
  def component(i,j,k):
   u=dist(j,k)
   z=abs(vals[i])
   for p in (2,3):
    while z%p==0:u[str(p)]+=1;z//=p
   assert z==1
   for x,b in old.items():
    if isinstance(x,int):u.subtract({tuple(sorted([x,i])):b})
    else:u[('v' if x=='delta' else x,i)]-=b
   return dict(u)
  for a,b,c in combinations(I,3):
   yield [component(b,c,a),component(a,b,c),component(c,a,b)]
