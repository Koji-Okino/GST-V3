"""Rank over a prime field by sparse elimination, with integer arithmetic."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
from itertools import product
from math import comb,prod
if not __debug__:raise SystemExit("Enable assertions")
p=1009
assert all(p%i for i in range(2,32))
def comps(m,n):
    if n==1:yield (m,);return
    for j in range(m+1):
        for t in comps(m-j,n-1):yield (j,)+t
def test(d,m):
    cols=list(comps(d,4))
    piv={}
    rows=0
    for u in sorted(product(range(2),repeat=4),key=sum)[1:]:
        i=u.index(1)
        for v in comps(m-1,4):
            b=v[:i]+(0,)+v[i:-1]
            rows+=1
            r={}
            for j,w in enumerate(cols):
                if any((a!=c if not z else a<c) for a,c,z in zip(w,b,u)):continue
                val=prod(comb(a,c) for a,c in zip(w,b))%p
                if val:r[j]=val
            while r:
                k=min(r);a=r[k]
                if k not in piv:
                    inv=pow(a,-1,p);piv[k]={l:t*inv%p for l,t in r.items()};break
                for l,t in piv[k].items():
                    z=(r.get(l,0)-a*t)%p
                    if z:r[l]=z
                    else:r.pop(l,None)
    print(d,m,rows,len(cols),len(piv),len(cols)-len(piv),flush=True)
    return len(cols)-len(piv)
print("degree order rows columns rank nullity")
for m in range(1,7):assert test((7*m-1)//3,m)==0
assert test(14,6)==1
print("Rank certificate passed.")
