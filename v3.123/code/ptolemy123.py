"""Check the weighted arithmetic-geometric mean bounds on four slots.

Usage: python3 -B code/ptolemy123.py [data-directory]
The row order is strict, equal, weak. Indexing starts at zero.
"""
from collections import Counter
from itertools import combinations
from math import gcd
from pathlib import Path
import json
import sys
from shared123 import forms

if not __debug__:
    raise RuntimeError("Assertions are required")


def ptolemy(n):
    for i,j,k,l in combinations(range(n),4):
        # X = Y + Z where X is the product of diagonals.
        # X^m >= (m^m / (a^a b^b)) Y^a Z^b for a+b=m.
        for m,a,u,v in ((2,1,2,0),(3,1,-2,3),(3,2,-2,3),
                        (4,1,8,-3),(4,3,8,-3)):
            b=m-a
            assert (m**m * 2**max(-u,0) * 3**max(-v,0)
                    == a**a * b**b * 2**max(u,0) * 3**max(v,0))
            yield {(i,k):m,(j,l):m,(i,j):-a,(k,l):-a,(i,l):-b,
                   (j,k):-b,'2':-u,'3':-v},(m,a)


def verify(w,d,coeff):
    strict,equal=forms(w,d)
    weak,types=zip(*ptolemy(len(w)))
    eqstart=len(strict)
    weakstart=eqstart+len(equal)
    rows=strict+equal+list(weak)
    assert coeff and coeff[0][0]<eqstart and coeff[-1][0]>=weakstart
    assert gcd(*(x for j,x in coeff))==1
    total=Counter()
    used=Counter()
    last=-1
    for j,x in coeff:
        assert type(j)==type(x)==int and last<j<len(rows) and x
        assert x>0 or eqstart<=j<weakstart
        for key,val in rows[j].items():
            total[key]+=x*val
        if j>=weakstart:
            used[types[j-weakstart]]+=1
        last=j
    assert not any(total.values())
    return used


def run(data):
    def load(name):
        return json.loads((data/(name+'.json')).read_text('ascii'))
    initial=load('two151')
    left=set(map(tuple,initial))
    assert len(initial)==len(left)==151
    records=load('ptolemy123')
    assert len(records)==43
    used=Counter()
    largest=count=0
    for w,d,coeff in records:
        left.remove((w,d))
        used.update(verify(w,d,coeff))
        count+=len(coeff)
        largest=max(largest,max(abs(x) for j,x in coeff))
    assert sorted(left)==list(map(tuple,load('two108'))) and len(left)==108
    print('Initial orders',len(initial),'integer identities',len(records),'remaining',len(left))
    print('Nonzero multipliers',count,'maximum absolute value',largest)
    print('Weak rows used by (m,a)',sorted(used.items()))
    print('Double letters',sorted(Counter(d for w,d in left).items()))
    return left


if __name__=='__main__':
    run(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'data')
