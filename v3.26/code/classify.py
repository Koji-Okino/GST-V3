"""Check every local order, all admissible adjacent swaps and all source positions."""
from base import *

def audit():
    counts=Counter()
    sizes=Counter()
    counts_by_source={}
    classified={}
    extra=[]
    checks=Counter()
    for u,v in pairs:
        T=paths(u,v)
        heights={len(t)-1 for t in T}
        h=max(heights)
        labels=code(u,v)
        typ='N' if len(heights)>1 else 'E' if labels is None else 'D'
        assert (labels is None)==(typ!='D')
        counts[typ]+=1
        classified[u,v]=typ
        sizes[typ,h]+=1
        checks[typ+'_paths']+=len(T)
        if typ=='N':
            continue
        if typ=='E':
            assert active(u,v)
            extra.append([u,v,h,len(T),prod(len(var[r]) for r in active(u,v))])
            for z in settings(u,v):
                E=edits(T,book(z))
                assert {b-a for a,b,c in E.values()}=={2,3}
            continue
        assert not active(u,v)
        assert len(labels[v])==h
        words=[events(labels,p) for p in T]
        ix={w:i for i,w in enumerate(words)}
        assert len(ix)==len(T)
        needed={}
        for i,w in enumerate(words):
            assert frozenset(w)==labels[v] and len(w)==h
            for a,(x,y) in enumerate(zip(w,w[1:])):
                j=ix.get(w[:a]+(y,x)+w[a+2:])
                assert (j is not None)==(not (V[x]<=V[y] or V[y]<=V[x]))
                if j is not None:
                    needed[i,j]=(a,a+2,a+2)
        assert needed==edits(T,default)
        checks['D_directed_moves']+=len(needed)
    assert counts=={'D':5625,'E':15,'N':89}
    assert sum(checks[t+'_paths'] for t in counts)==41832
    for name in ['I','II','III']:
        local={}
        totals=Counter({0:1})
        for i,x in enumerate(src[name]):
            c=Counter(classified[j] for j in below(x))
            assert (not c['E'] or i==7) and (not c['N'] or i in (6,7))
            if sum(c.values())>1:
                local[i]=dict(c)
            new=Counter()
            for n,r in totals.items():
                for t,b in c.items():
                    new[n+(t!='D')]+=r*b
            totals=new
        assert max(totals)<=2
        counts_by_source[name]={'positions':local,'retained_count':dict(totals),
                                'graded':prod(c.get('D',0)+c.get('E',0) for c in local.values())}
    print('PASS classification',dict(sorted(counts.items())),dict(sorted(checks.items())))
    print('By height',sorted(sizes.items()))
    for name,a in counts_by_source.items():
        print('Ideal',name,'retained count',a['retained_count'],'all graded',a['graded'])
    record('classification.json',dict(counts=counts,checks=checks,exceptional=extra,
           sources=counts_by_source,heights={t:[sizes[t,h] for h in range(10)] for t in counts}))

if __name__=='__main__':
    audit()
