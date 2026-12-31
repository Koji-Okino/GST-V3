"""Joint cone, layer-dependent plane bounds and logarithmic derivatives."""
from core import *
from coeff116 import coeff
@cache
def spanplanes(D):
    b=[pr[planes[i]] for i in inds(D)]
    rc=rank(b)
    return {p for p,v in pr.items() if rank(b+[v])==rc}
@cache
def projected(f):
    lo=set()
    w=[]
    for old,mask in zip((0,)+f,f+(whole,)):
        pset=spanplanes(mask)
        t=top[next(inds(mask-old))]
        for pl in sorted(pset-lo):
            for p in marks:
                if p in pl:continue
                w.append((p,pl,s['D'][p+'1']+sum((s['u'](p+'1',y) for y in pl),s['z'])-t))
        lo=pset
    return w
ders={p:der_rows(s,p+'1') for p in marks}
X=s['x']
Z=s['z']
def text(f,tr):
    return '/'.join(','.join(str(i+1) for i in inds(u)) for u in f) or '-',*(''.join(y+('2' if y in b&a else '') for y in labels if y in a|b) or '-' for a,b in tr)
@cache
def make(f,cs):
    ii,V=rays(marks,f,cs)
    if not V or not all(any(v[j] for v in V) for j in range(len(V[0]))):return []
    out=[]
    for v in V:
        u=[0]*len(key)
        for i,w in zip(ii,v):u[i]=w
        for j in range(1,11):
            assert dot(u,dotrow(top[j]-top[0]))==sum(
                ((b&1)-((b>>j)&1))*w for b,w in zip(f,v[len(ii):]))
        out.append(tuple(u))
    return out
def test(f,tr,C):
    if not C:
        return 'zero' if not f and not any(a for a,b in tr) else 'infeasible'
    @cache
    def ev(q):
        w=dotrow(q)
        return tuple(dot(u,w) for u in C)
    def gt(a,b=Z):
        d=ev(a-b)
        return min(d)>=0 and max(d)>0
    def eq(a,b=Z):
        return not any(ev(a-b))
    for p,pl,b in projected(f):
        if gt(b):return 'plane'+p
    delta={p:Counter(a)+Counter(b) for p,(a,b) in zip(marks,tr)}
    for p in marks:
        terms,vec=ders[p]
        def tight(y):return delta[p][y]!=2 if len(y)==1 else delta[p][res[planes.index(y)]]==0
        for i,(y,g,_) in enumerate(terms):
            if not tight(y) or not gt(g):continue
            small=[vec[k] for k,(l,h,_) in enumerate(terms) if gt(g,h) or eq(g,h) and not tight(l)]
            if eliminate(small)==eliminate(small+[vec[i]]):return 'deriv:'+p+':'+y
    for p,src in [('G','ABFHIJLNOWV'),('K','BAFJLHIONVW')]:
        a,b,ff,h,i,j,l,n,o,w,v=src
        u=lambda y:s['u'](p+'1',y)
        cnt=delta[p]
        if (all(cnt[y]==1 and eq(u(y),u(l)) for y in 'FHIJL')
                and not any(cnt[y] for y in 'ABNOWV') and eq(X[b]+X[ff],X[h]+X[i])):return 'scale'+p
        if gt(X[l]) and eq(X[l]+X['Z' if p=='G' else 'S']) and gt(u(l)) and all(eq(X[y]) for y in labels[:9] if y!=l):return 'Lonly'+p
    code=coeff(tr,C)
    if code:return 'coef:'+code
    return 'keep'
