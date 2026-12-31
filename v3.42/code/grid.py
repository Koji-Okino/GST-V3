import resource
s,h=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (s,h,27500000000) if x>=0),h))
from collections import Counter
from functools import cache
def grid(a,b):
 n=a*b;full=(1<<n)-1
 cells=[1<<i for i in range(n)]
 pred={x:sum(1<<j for j in (i-b if i>=b else -1,i-1 if i%b else -1) if j>=0) for i,x in enumerate(cells)}
 succ={x:sum(y for y in cells if pred[y]&x) for x in cells}
 @cache
 def paths(i,j):
    if i==j==full:return Counter({'':1})
    c=Counter()
    for x in cells:
        if not i&x and not pred[x]&~i:
            for w,m in paths(i|x,j).items():c[('U' if j&x else 'D')+w]+=m
        if not j&x and not succ[x]&~j:
            for w,m in paths(i,j|x).items():c[('U' if i&x else 'D')+w]+=m
    return c
 return paths(0,0)
