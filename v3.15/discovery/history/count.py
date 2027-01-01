from block import *
from collections import Counter
G=mk()
K=[k for k in G if len(G[k])>1]
sz=tuple(len(G[k]) for k in K)
def calc():
 Q=json.loads((D/'q.json').read_text())
 masks={}
 for arr in Q:
    x=box(G,bits(arr))
    m=tuple(bits(x[k])for k in K)
    assert all(m)
    masks[m]=arr
 print('total boxes',len(masks),sz,K)
 kept={}
 for m in sorted(masks,key=lambda x:-sum(z.bit_count()for z in x)):
    if not any(all((y&x)==x for x,y in zip(m,row)) for row in kept):
        kept[m]=masks[m]
 print('maxboxes',len(kept))
 (D/'keep.json').write_text(json.dumps(list(kept.values())))
 B=list(kept)
 r=tuple(range(len(K))); full=[(1<<n)-1 for n in sz]
 def stats(rows,rem):
    c=Counter(k for k in rem for j in rows if B[j][k]!=full[k])
    return c.most_common()
 print('dims',stats(range(len(B)),r))
 opts={(k,i):bits(j for j,m in enumerate(B) if m[k]>>i&1) for k in r for i in range(sz[k])}
 order=sorted(r,key=lambda k:(-sum(m[k]!=full[k] for m in B)/sz[k]**.25))
 print('order',[K[i] for i in order])
 def top(rem,i):
    return bits(j for j in positions(rem) if all(B[j][k]==full[k] for k in order[i:]))
 forced=[top((1<<len(B))-1,i) for i in range(len(K)+1)]
 @cache
 def visit(i,live):
    if forced[i]&live:return 0
    if not live:return prod(sz[k] for k in order[i:])
    k=order[i]
    return sum(visit(i+1,live&opts[k,j]) for j in range(sz[k]))
 print('survivors',visit(0,(1<<len(B))-1),visit.cache_info())
 good={k:set()for k in r}
 seen=set()
 def gather(i,live):
    if (i,live) in seen:return
    seen.add((i,live))
    if i==len(K):return
    k=order[i]
    for j in range(sz[k]):
        if visit(i+1,live&opts[k,j]):
            good[k].add(j);gather(i+1,live&opts[k,j])
 gather(0,(1<<len(B))-1)
 for k,v in good.items():print(K[k],len(v),sorted(v)[:22])
 print('prod',prod(map(len,good.values())))
 print('visits',len(seen))
 (D/'good.json').write_text(json.dumps({K[k]:sorted(v) for k,v in good.items()}))
 R={tuple(m[k]&bits(good[k]) for k in r) for m in B}
 R={a for a in R if all(a)}
 print('rest',len(R))
 print('restmax',sum(1 for a in R if not any(a!=b and all(x&y==x for x,y in zip(a,b))for b in R)))
if __name__=='__main__':calc()
