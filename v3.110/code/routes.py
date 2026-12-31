"""Rebuild the covering lists and the edge deletions with exact arithmetic."""
import limit
from hashlib import sha256
from collections import Counter
import json, csv, sys
from pathlib import Path
from local import LINEAR, marks, rays, extend, prune
from linear import ROOT, ORDER
from pair_balance import prune_pairs
from balance import verify

def sha(rows):
    return sha256(''.join(','.join(map(str,v))+'\n' for v in sorted(rows)).encode('ascii')).hexdigest()

def canonical(word):
    m=dict(zip(ORDER,word,strict=True))
    return min(word,''.join(m[y] for y in 'BAFJLHION'))

def main(directory):
    def table(name, header, rows):
        a=['\t'.join(map(str,r)) for r in rows]
        (directory/(name+'.tsv')).write_bytes(('\n'.join([header.replace(' ','\t')]+a)+'\n').encode('ascii'))
    with (ROOT/'results/remaining59.tsv').open(encoding='ascii') as f:
        inp=list(csv.DictReader(f,delimiter='\t'))
    reps=Counter()
    words={r['motion_'+ORDER] for r in inp}
    assert len(words)==len(inp)==59
    for r in inp:
        w=r['motion_'+ORDER]
        assert sum(map(int,w))==12 and int(r['epsilon'])==int(w[2]=='1')
        assert r['full']==''.join(y for y,m in zip(ORDER,w) if m=='2')
        m=dict(zip(ORDER,w))
        assert ''.join(m[y] for y in 'BAFJLHION') in words
        assert canonical(w)==r['representative']
        reps[canonical(w)]+=1
    assert len(reps)==32 and Counter(reps.values())=={1:5,2:27}
    routes=json.loads((ROOT/'data/routes.json').read_text(encoding='ascii'))
    assert set(reps)-set(routes)=={'112202022','011222112'} and not set(routes)-set(reps)
    stages=[]; summary=[]; totals=Counter()
    for w,rule in sorted(routes.items()):
        e=int(w[2]=='1')
        ys,cs,q=marks(e,w)
        if rule['allmarks']:
            cs+=tuple(x+'1' for x in 'AB' if x not in ys)
        ps=tuple(rule['planes'])
        assert len(set(ps))==len(ps) and set(ps)<=set(LINEAR)
        mode=rule['pair_mode']
        assert mode in ('none','last','each')
        V=rays(ys,cs,q)
        for t in range(1+len(ps)):
            if t:
                V=extend(V,ys,cs,q,ps[t-1],t-1)
            incoming=len(V)
            single=Counter(); edges=Counter()
            def count(i,step,cause,*witness):single[cause]+=1
            V=prune(e,ys,cs,q,V,ps[:t],count)
            before=len(V)
            assert sum(single.values())==incoming-before
            pair=mode=='each' or mode=='last' and t==len(ps)
            history=sha256()
            if pair:
                def record(i,j,cause):
                    edges[cause]+=1
                    if i==j:edges['loops']+=1
                    history.update(f'{i},{j},{cause}\n'.encode('ascii'))
                V=prune_pairs(e,ys,cs,q,V,ps[:t],record)
            assert before-len(V)==edges['loops']
            stages.append((w,t,ps[t-1] if t else '-',incoming,single['quota'],single['A'],single['B'],
                           before,int(pair),edges['A'],edges['strict'],edges['order'],edges['lost'],
                           edges['loops'],len(V),sha(V),history.hexdigest() if pair else '-'))
        assert rule['columns']==before and rule.get('pairs',before)==len(V)
        verify(ys,cs,V,rule['weights'])
        totals.update(dict(stages=1+len(ps),classes=1,words=reps[w],columns=len(V)))
        cuts=''.join(str(1+LINEAR.index(p)) for p in ps)
        summary.append((w,reps[w],int(rule['allmarks']),cuts or '-',mode,len(V),json.dumps(rule['weights'],separators=(',',':'))))
        print(w,mode,cuts,len(V),'OK',flush=True)
    print('Totals:',dict(totals))
    assert totals==dict(stages=168,classes=30,words=56,columns=3811)
    table('stages','word step plane incoming quota A B ordinary pair edge_A edge_strict edge_order edge_lost loop_losses final column_SHA256 edge_SHA256',stages)
    table('balance','word orbit extra cuts mode columns weights',summary)
    for mode in ('none','last','each'):
        rows=[r for r in summary if r[4]==mode]
        print(mode,len(rows),sum(r[1] for r in rows),sum(r[5] for r in rows))
    print('Pair stages, A, strict, order, lost, loops:',*[sum(r[i] for r in stages) for i in range(8,14)])

if __name__=='__main__':
    main(Path(sys.argv[1]))
