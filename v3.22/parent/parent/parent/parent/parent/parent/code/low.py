"""Bipartite component method. The exceptional record does not impose X."""
from base import *
def solve(i,select=None):
    edges=[{} for _ in range(7)]
    bounds=[[] for _ in range(7)]
    for j in sorted(required(i)):
        m=bits(cells[j]); b=(m.bit_count()-1).bit_length()
        for a in indexes(m):edges[b][a]=edges[b].get(a,0)|(m^(1<<a))
        for d in range(1,b+1):bounds[d].append((m,1<<(b-d)))
    def splits(d,s):
        parts=[]
        left=s
        while left:
            frontier=left&-left
            a=b=0
            while frontier:
                a|=frontier
                nxt=0
                for v in indexes(frontier):nxt|=edges[d].get(v,0)
                nxt&=s
                if nxt&a:return
                frontier=nxt&~b
                a,b=b,a
            parts.append((a,b))
            left^=a|b
        checks=sorted(((m&s,k) for m,k in bounds[d] if (m&s).bit_count()>k),
                      key=lambda t:-(t[0].bit_count()*64//t[1]))
        def orient(j,x,y):
            for m,k in checks:
                if (x&m).bit_count()>k or (y&m).bit_count()>k:return
            if j==len(parts):
                yield x,y
                return
            a,b=parts[j]
            yield from orient(j+1,x|a,y|b)
            yield from orient(j+1,x|b,y|a)
        yield from orient(1,*parts[0])
    @cache
    def f(d,s):
        if not s:return {(0,0):1}
        if d==7:
            n=s.bit_count()
            assert n<=3
            return {(int(n==2),int(n==3)):1}
        if not s&(s-1):return {(0,0):1<<(7-d)}
        out=Counter()
        for x,y in splits(d,s):
            for (a,b),u in f(d+1,x).items():
                for (c,e),v in f(d+1,y).items():out[a+c,b+e]+=2*u*v
        return dict(out)
    value=f(1,X)
    if select is not None:
        q,pos=select
        assert i==20 and q>=2
        labels=[0]*45
        def size(d,s):
            return sum(c*q**(s.bit_count()-p-2*t)*(q-1)**(p+t)*(q-2)**t
                       for (p,t),c in f(d,s).items())
        def pick(d,s,p):
            assert 0<=p<size(d,s)
            if not s:return
            if d==7:
                a=list(indexes(s))
                if len(a)==1:labels[a[0]]+=p<<6
                else:
                    assert len(a)==2
                    x,y=divmod(p,q-1)
                    labels[a[0]]+=x<<6
                    labels[a[1]]+=(y+(y>=x))<<6
                return
            for x,y in splits(d,s):
                for a,b in ((x,y),(y,x)):
                    n=size(d+1,b)
                    length=size(d+1,a)*n
                    if p>=length:
                        p-=length
                        continue
                    for j in indexes(b):labels[j]|=1<<(d-1)
                    pick(d+1,a,p//n)
                    pick(d+1,b,p%n)
                    return
            raise AssertionError('Missing branch')
        pick(1,X,pos)
        value=labels
    f.cache_clear()
    return value
if __name__=='__main__':
    data=load('data/counts.json')
    for i in ids:
        assert solve(i)=={(0,0):data['ordinary'][str(i)]},i
    print('PASS 138 ordinary multiplicities by component orientations')
    assert sorted([[p,t,n] for (p,t),n in solve(20).items()])==data['exception']
    print('PASS exceptional collision spectrum')
