"""Direct tests by length at 2C-3. Multiplying by h_1 injects all lower systems."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import factorial,prod
from collections import Counter,defaultdict
from functools import cache
from flint import nmod_mat
@cache
def parts(w,maxpart,lo=1):
    if w==0: return ((),)
    return tuple((i,)+p for i in range(lo,min(w,maxpart)+1)
                        for p in parts(w-i,maxpart,i))
def check(C):
    w=2*C-3
    blocks=defaultdict(list)
    for k in (2,3):
        for a in range(C+k-1,w+1):
            terms=[(t,factorial(k)//prod(factorial(x) for x in Counter(t).values()))
                   for t in parts(a,C-1) if len(t)==k]
            for u in parts(w-a,C-1):
                blocks[len(u)+k].append({tuple(sorted(t+u)):v for t,v in terms})
    count=0
    for _,rows in sorted(blocks.items()):
        ix={t:j for j,t in enumerate(sorted(set().union(*rows)))}
        X=nmod_mat(len(rows),len(ix),65537)
        for i,row in enumerate(rows):
            for t,c in row.items():
                X[i,ix[t]]=c
        assert X.rank()==len(rows)
        count+=len(rows)
    return count
stats=[(c,check(c)) for c in range(6,18)]
print("Quadratic and cubic rows at maximum weight modulo 65537",stats)
print("Total",sum(v for c,v in stats))
