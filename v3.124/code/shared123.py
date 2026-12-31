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

