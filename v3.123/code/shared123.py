"""Couple all pairs by logarithms of determinants and block differences."""
from itertools import combinations
from collections import Counter
import ratio123 as m

def forms(w,d):
    n=len(w)
    hidden=[a for a in m.quadratic if a not in w.upper()]
    out=[{},{}]
    for r,s in combinations(range(n),2):
        labels=[i for i in range(n) if i not in (r,s)]+hidden+['C','2','3']
        def item(i,x):
            if i=='C':return ('v',x)
            if type(i)==str:return (i,x)
            assert i!=x
            return tuple(sorted((i,x)))
        for block,rows in zip(out,m.system(w,d,r,s)):
            for row in rows:
                f=Counter()
                for j,k in zip(labels,row):
                    if not k:continue
                    if j in ('2','3'):f[j]+=k
                    else:
                        f[item(j,r)]+=k
                        f[item(j,s)]-=k
                block[tuple((v,f[v]) for v in sorted(f,key=str) if f[v])]=None
    return tuple([dict(f) for f in block] for block in out)

def verify(w,d,coeff):
    from math import gcd
    strict,equal=forms(w,d)
    rows=strict+equal
    assert coeff and coeff[0][0]<len(strict)
    assert gcd(*(v for j,v in coeff))==1
    total=Counter()
    last=-1
    for j,v in coeff:
        assert type(j)==type(v)==int and v and last<j<len(rows)
        assert j>=len(strict) or v>0
        for name,k in rows[j].items():total[name]+=k*v
        last=j
    assert not any(total.values())

def run():
    from crosscheck121 import get
    left=set(map(tuple,get('two200')))
    records=get('shared123')
    assert len(records)==49 and len(left)==200
    for w,d,weights in records:
        left.remove((w,d))
        verify(w,d,weights)
    assert sorted(left)==list(map(tuple,get("two151")))
    vals=[abs(v) for w,d,weights in records for j,v in weights]
    print('Identities',len(records),'nonzero entries',len(vals),'maximum',max(vals),'remaining',len(left))
    return left

if __name__=='__main__':run()
