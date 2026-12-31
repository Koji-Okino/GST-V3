"""Check the equality rule by direct minimization at every positive common gap
with finite old minimum. All pairs are distinct and written in increasing order.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import sys
from itertools import combinations, product
from math import gcd
from collections import Counter

if not __debug__:
    raise ValueError("Assertions required")

def table(u,v):
    # Membership by enumerating translates of multiples, up to uv and above.
    members = {a*u+b*v for a in range(v+1) for b in range(u+1)}
    minima = {}
    for a in range(1,v):
        for b in range(1,u):
            gap = u*v-a*u-b*v
            if gap<=0 or gap in members:
                continue
            if gap not in minima or a*b < minima[gap][0]:
                minima[gap] = (a*b, [(a,b)])
            elif a*b == minima[gap][0]:
                minima[gap][1].append((a,b))
    return minima

def representable(x,u,v):
    return any((x-b*v)%u==0 for b in range(x//v+1))

def test(old,new,pair,q):
    if len(set(old)&set(new))!=1:
        return None,False
    u, = set(old)&set(new)
    w, = set(old)-{u}
    v, = set(new)-{u}
    P,R = pair if u==old[0] else pair[::-1]
    s,t = 1+q//max(old),min(P,R)
    assert q==u*w-P*u-R*w
    if w==u+v and R==t and u-R==s:
        name,C,D = 'sum',P-s,R
    elif w==2*v and R==t and 2*v-P==s:
        name,C,D = 'double A',P-v,2*R
    elif w==2*v and P==t and u-R==s:
        name,C,D = 'double B',P,2*R-u
    else:
        return None,False
    assert C>0 and D>0 and q==u*v-C*u-D*v
    g = gcd(u,v)
    stepC,stepD = v//g,u//g
    left,right = -((C-1)//stepC),(D-1)//stepD
    return name,all(C*D <= (C+z*stepC)*(D-z*stepD) for z in (left,right))

def verify(n):
    tables={pair:table(*pair) for pair in combinations(range(2,n+1),2)}
    styles=Counter()
    cases=choices=ties=excluded=equalities=0
    first=None
    for old,new in product(tables,repeat=2):
        if old[1]<new[1] or not all(representable(x,*new) for x in old):
            continue
        if all(representable(x,*old) for x in new):
            continue
        for q,(k,pairs) in tables[old].items():
            if representable(q,*new):
                continue
            K=tables[new][q][0]
            cases+=1
            ties+=len(pairs)>1
            s=1+q//old[1]
            equalities+=k-K==s*max(min(p) for p in pairs)
            for pair in pairs:
                choices+=1
                assert k-K>=s*min(pair)
                style,decision=test(old,new,pair,q)
                assert decision==(k-K==s*min(pair)),(old,new,q,pair)
                if decision:
                    styles[style]+=1
                elif style:
                    excluded+=1
                    if first is None:
                        first=old,new,q,pair,k,K
    assert (n,cases) in ((24,27700),(32,113651))
    if n==24: assert equalities==998
    print('Bound',n,'finite cases',cases,'minimizers',choices,'ties',ties)
    print('Equalities per case with maximal t',equalities)
    print('By minimizing pair',sorted(styles.items()))
    print('Rejected by endpoint condition',excluded,'first witness',first)
    print('All choices agree')
if __name__=="__main__":
    verify(24)
    verify(32)
