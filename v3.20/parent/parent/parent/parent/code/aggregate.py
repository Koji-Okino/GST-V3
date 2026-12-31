"""Weighted enumeration by the 49 failure masks. Big integers throughout."""
from base import *
from decimal import Decimal
from fractions import Fraction
C=load('data/counts.json')
w={int(k):v for k,v in C['ordinary'].items()}
fixed=tuple(i for i in old.FIXED if i!=20)
order=old.ORDER
def cost(t):return sum(len(V[j]) for j in t)
def weight(t):return prod(w.get(j,0) for j in t)
def exceptional(q):
    assert q>=2
    return sum(n*q**(45-p)*(q-1)**p for p,t,n in C['exception'] if not t)
def factor(L):
    if L==6:return 1
    q=1<<(L-6)
    return q**(45*65)*exceptional(q)
@cache
def state(i=0,live=old.ALLMASK):
    # At a successful leaf include the fixed 46 ordinary records once.
    if live&old.DEAD[i]:return {},0,None,None
    if i==len(order):
        a=weight(fixed)
        return {cost(fixed):a},1,(a, fixed),(a, fixed)
    k=order[i]
    z=Counter();size=0;small=[];large=[]
    for opt,m in zip(old.G[k],old.FAIL[k]):
        child,n,low,high=state(i+1,live&m)
        if not n:continue
        mult=weight(opt)
        assert mult>0
        size+=n
        for s,v in child.items():z[s+cost(opt)]+=mult*v
        small.append((mult*low[0],opt+low[1]))
        large.append((mult*high[0],opt+high[1]))
    return z,size,min(small,default=None),max(large,default=None)
def total(L):
    assert L>=6
    return sum(state()[0].values())*factor(L)
def report():
    z,size,small,big=state()
    assert size==2288053248 and set(z)==set(range(215,251))
    info={}
    for name,(n,row) in [('least',small),('greatest',big)]:
        ix=old.rank(list(row)+[20])
        assert weight(row)==n and old.unrank(ix)==sorted(list(row)+[20])
        info[name]=dict(multiplicity=n,profile_index=ix,cost=cost(row))
    counts={L:total(L) for L in [6,7,8,9]}
    a=counts[6]
    out=dict(reduced_profiles=size,by_cost_six=dict(z),mode=max(z,key=z.get),
             least_cost_count=z[215],extremes=info,totals=counts,
             digit_counts={L:len(str(t)) for L,t in counts.items()},
             exceptional={L:exceptional(1<<(L-6)) for L in (7,8,9)},
             min_probability=str(Fraction(z[215],a)),
             ratio=str(Fraction(big[0],small[0])))
    emit('data/weighted.json',out)
    for L,v in counts.items(): print('width',L,'digits',len(str(v)),format(Decimal(v),'.18E'))
    print('min cost',len(str(z[215])),format(Decimal(z[215]),'.18E'),'probability',z[215]/a)
    print('mode',out['mode'],'probability',z[out['mode']]/a)
    print('extremes',[(x['profile_index'],x['cost'],format(Decimal(x['multiplicity']),'.14E')) for x in info.values()])
    print('ratio',out['ratio'])
    print('exception',out['exceptional'])
if __name__=='__main__':report()
