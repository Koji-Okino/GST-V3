"""Check the recorded witnesses without importing local.py or motion.py.
Shared inputs: the two movement lists, route tables and the older generators.
This checks sufficiency of the specified deletions, not uniqueness of a route.
"""
import limit
from collections import defaultdict,Counter
from functools import cache
from itertools import combinations,groupby
from csv import DictReader
from hashlib import sha256
from linear import marks,rays,extend,planes,LINEAR,P,ROOT,ORDER
from pencil_check import E,det,independent

@cache
def covector(p):
    t=next(s for s in combinations(p,3) if independent(''.join(s)))
    return tuple((-1)**j*det([E[x][:j]+E[x][j+1:] for x in t]) for j in range(4))

@cache
def rank(rows):
    a=list(map(covector,rows))
    for d in range(min(4,len(rows)),0,-1):
        for m in combinations(a,d):
            for C in combinations(range(4),d):
                if det([tuple(r[k] for k in C) for r in m]):return d
    return 0

def read(path):
    with (ROOT/path).open(encoding='ascii',newline='') as f:
        yield from DictReader(f,delimiter='\t')

def verify(e,ys,cs,caps,ps,V,events):
    K=P+tuple(ps)
    n=len(ys)
    bits={c:1<<j for j,c in enumerate(cs)}
    def u(v,c,y):return v[4+n*cs.index(c)+ys.index(y)]
    def b(v,p):return 0 if p==P[0] else (-v[P.index(p)-1] if p in P else -v[4+n*len(cs)+ps.index(p)])
    def score(v,c,p):
        shift=max((0,)+v[:4])
        if c=='e':
            assert p in ps
            return shift+b(v,p)
        assert p in planes and c[0] not in p
        a=next(a for a in P if c[0] not in a)
        return shift+b(v,a)+sum(u(v,c,y)*((y in a)-(y in p)) for y in ys)
    def support(v):
        s={y:sum(bits[c] for c in cs if u(v,c,y)>0) for y in ys}
        for p in ps:
            s[p]=sum(bits[c] for c in cs if c[0] not in p and score(v,c,p)>score(v,'e',p))
        return s
    H=list(map(support,V))
    quota=dict(zip(ys,caps))|dict.fromkeys(ps,1)
    live=set(range(len(V)))
    def compatible(i,j,keys):
        return all((H[i][x]|H[j][x]).bit_count()<=quota[x] for x in keys)
    for rnd,grp in groupby(events,lambda r:int(r['round'])):
        dead=set()
        for r in grp:
            i=int(r['index'])
            assert i in live and i not in dead
            dead.add(i)
            c,p,test=r['mark_or_e'],r['target'],r['test']
            if test=='quota':
                assert rnd==0 and not compatible(i,i,quota)
                continue
            assert rnd>0
            if test=='A':
                assert score(V[i],c,p)<0
                assert not any(score(V[j],c,p)>0 for j in live if compatible(i,j,ys))
                continue
            assert test=='B' and p in K
            pool=tuple(r['span_rows'].split(','))
            assert set(pool)<=set(K)-{p} and rank(pool)==rank(pool+(p,))
            J=[j for j in live if compatible(i,j,quota)]
            assert i in J
            bit=bits[c]
            def lower(x):
                if x in P:return 0
                if x in ps:return int(bool(H[i][x]&bit))
                return int(x==c[0])+(1+(e and x=='F'))*int(bool(H[i].get(x,0)&bit))
            def upper(x):
                if x in P:return 0
                if x in ps and c[0] in x:return int(H[i][x]==0)
                fixed=0 if x!=c[0] else (2 if x=='F' else 1)
                if not any(H[j].get(x,0)&bit for j in J):return fixed
                return fixed+(1+(e and x=='F'))*(quota[x]-(H[i][x]&~bit).bit_count())
            for q in pool:
                assert all(b(V[j],q)>=b(V[j],p) for j in J)
                if b(V[i],q)==b(V[i],p):
                    assert sum(map(lower,[q,*set(q).difference(p)]))>sum(map(upper,[p,*set(p).difference(q)]))
        live-=dead
    return [V[j] for j in sorted(live)]

def run(m):
    inputs={r['motion_'+ORDER]:int(r['epsilon']) for r in read('results/'+('remaining138' if m==11 else 'initial12')+'.tsv')}
    deletions=defaultdict(list)
    for r in read('results/deletions%d.tsv'%m):
        deletions[r['word'],int(r['stage'])].append(r)
    stages={(r['word'],int(r['stage'])):r for r in read('results/stages%d.tsv'%m)}
    cnt=Counter()
    for r in read('data/routes%d.tsv'%m):
        w=r['word']
        e=inputs[w]
        ys,cs,caps=marks(e,w)
        if r.get('allmarks')=='1':cs+=tuple(x+'1' for x in 'AB' if x not in ys)
        V=rays(ys,cs,caps)
        ps=[]
        for depth,ch in enumerate('0'+r['cuts'].strip('_')):
            if depth:
                p=LINEAR[int(ch)-1]
                V=extend(V,ys,cs,caps,p,len(ps))
                ps.append(p)
            V=sorted(V)
            tab=stages.pop((w,depth))
            assert len(V)==int(tab['incoming']) and ch==tab['cut']
            assert sha256(''.join('\t'.join(map(str,v))+'\n' for v in V).encode()).hexdigest()==tab['sha256_incoming']
            log=deletions.pop((w,depth),[])
            cnt['removed']+=len(log)
            cnt['stages']+=1
            V=verify(e,ys,cs,caps,ps,V,log)
            assert len(V)==int(tab['outgoing'])
        c,y=r['zero'].split('.')
        assert all(v[4+len(ys)*cs.index(c)+ys.index(y)]==0 for v in V)
        cnt['zeros']+=1
    assert not deletions and not stages
    assert (cnt['stages'],cnt['removed'],cnt['zeros'])==((173,2472,69) if m==11 else (159,7430,42))
    print('m =',m,'verified',cnt['stages'],'stages,',cnt['removed'],'deletions,',cnt['zeros'],'zero contacts.')
if __name__=='__main__':
    for m in (11,12):run(m)
