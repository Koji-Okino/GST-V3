"""Thirteen moving roots. Use [3, (5)] as the combinatorial input."""
import limit
from itertools import product,combinations
from pathlib import Path
from collections import Counter
import json,sys
from hashlib import sha256
from linear import ORDER,ROOT,LINEAR,marks,rays,extend
from local import prune
from balance import verify
from pair_balance import prune_pairs
from pair_alt import balance,replay
from routes import sha

def reflection(w):
    c=dict(zip(ORDER,w,strict=True))
    return ''.join(c[x] for x in 'BAFJLHION')

def initial():
    words={}
    for row in product(range(2),range(2),*([range(3)]*7)):
        if sum(row)!=13:continue
        w=''.join(map(str,row))
        e=int(row[2]==1)
        partial={x for x,k in zip(ORDER[3:],row[3:]) if k==1}
        if any(partial<=set(x) for x in (['IO','LN'] if e else ['IL','IO','LN','NO'])):
            words[w]=e
    second={}
    for e in (0,1):
        marks0=['','I','L','N','O','IO','LN']+([] if e else ['IL','NO'])
        for partial in marks0:
            ones=partial+('F' if e else '')
            pool=[x for x in ORDER[2:] if x not in ones]
            for r in range(len(pool)+1):
                b=13-2*r-len(ones)
                if b not in (0,1,2):continue
                for pair in combinations(pool,r):
                    for ss in combinations('AB',b):
                        w=''.join('2' if x in pair else str(int(x in ones or x in ss)) for x in ORDER)
                        assert w not in second
                        second[w]=e
    assert words==second and len(words)==67
    assert all(reflection(w) in words for w in words)
    assert [w for w in words if w==reflection(w)]==['001222222']
    return words

def main(output):
    W=initial()
    routes=json.loads((ROOT/'data/routes13.json').read_text('ascii'))
    stages=['word\tstep\tplane\tinput\tordinary\tfinal\tcolumn_SHA256\tedge_SHA256']
    for w,r in sorted(routes.items()):
        assert w<reflection(w) and w in W
        e=W[w]
        ys,cs,q=marks(e,w)
        if r['allmarks']:cs+=tuple(x+'1' for x in 'AB' if x not in ys)
        V=rays(ys,cs,q)
        ps=()
        assert set(r['cuts'])<=set('123456') and len(r['cuts'])==len(set(r['cuts']))
        for t in '0'+r['cuts']:
            if t!='0':
                T=LINEAR[int(t)-1]
                V=extend(V,ys,cs,q,T,len(ps))
                ps+=(T,)
            n=len(V)
            V=prune(e,ys,cs,q,V,ps,lambda *args:None)
            j=len(V)
            h,g=sha256(),sha256()
            def event(a,b,cause):h.update(f'{a},{b},{cause}\n'.encode('ascii'))
            U=prune_pairs(e,ys,cs,q,V,ps,event)
            assert U==replay(V,ys,cs,q,e,ps,Counter(),g) and h.digest()==g.digest()
            V=U
            stages.append('\t'.join(map(str,(w,len(ps),ps[-1] if ps else '-',n,j,len(V),sha(V),h.hexdigest()))))
        assert len(V)==r['columns']
        verify(ys,cs,V,r['weights'])
        balance(V,ys,cs,ps,r['weights'])
        print(w,r['cuts'],len(V),'OK',flush=True)
    def rep(w):return min(w,reflection(w))
    K={w:e for w,e in W.items() if rep(w) not in routes}
    assert len(routes)==8 and len(K)==51 and len(set(map(rep,K)))==26
    for name,D in [('initial13',W),('remaining51',K)]:
        out=['epsilon\tmotion_'+ORDER+'\tfull\trepresentative']
        for w,e in sorted(D.items(),key=lambda z:(z[1],z[0])):
            out.append('\t'.join([str(e),w,''.join(x for x,y in zip(ORDER,w) if y=='2'),rep(w)]))
        print(name,len(D),len(set(map(rep,D))),sorted(Counter((e,w.count('2')) for w,e in D.items()).items()))
        (output/(name+'.tsv')).write_bytes(('\n'.join(out)+'\n').encode('ascii'))
    (output/'stages13.tsv').write_bytes(('\n'.join(stages)+'\n').encode('ascii'))
    print(len(stages)-1,'stages',sum(r['columns'] for r in routes.values()),'final columns')
if __name__=='__main__':main(Path(sys.argv[1]))
