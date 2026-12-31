"""Realize every gap in source III. Up to two unit records plus four short chains."""
from distance import *
from functools import lru_cache

@lru_cache(None)
def chain(i,n):
    return next((u,v) for u,v in sorted(below(src['III'][i])) if
                len(paths(u,v))==1 and len(paths(u,v)[0])==n+1)

def realize(e,d,p,q,k,L):
    mult=Counter(map(tuple,L))
    pad=len(L)-k
    if pad:
        mult[0,4]-=pad
    assert min(mult.values())>=0
    labels=[]
    intervals={'6':[*e,p,q]}
    for i,(a,b) in zip([2,3],sorted(mult.elements())):
        labels.append((i,a,b))
        intervals[str(i)]=[*chain(i,1),0,0]
    for i in (7,12,15,17):
        if pad:
            n=min(3,pad)
            intervals[str(i)]=[*chain(i,n),0,0]
            labels+=[(i,0,4)]*n
            pad-=n
    assert not pad and len(labels)==len(L)
    # Sort stably. Some orders must reverse. Charge them on both sides of the gap.
    def w(side,r):
        return [i for j in range(len(paths(*e)[r])) for i in
                [i for i,a,b in labels if (a,b)[side]==j]+([6] if j<len(paths(*e)[r])-1 else [])]
    return dict(ideal='III',intervals=intervals,digits=d,first=w(0,p),second=w(1,q))

if __name__=='__main__':
    stat=Counter()
    for e,d,p,q,k,L,expected,exact in load('results/gaps.json'):
        obj=realize(e,d,p,q,k,L)
        T,E,x,y,K,marks,R=parse(obj)
        assert R==[6] and marks==Counter(map(tuple,L))
        w,n,a=search(T,E,x,y,marks)
        assert w==exact==expected+1
        stat[k]+=1
    assert stat=={1:1440,2:80}
    print('PASS all 1520 witnesses realized in III and recomputed with the unrestricted matrix search')
