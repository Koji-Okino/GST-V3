"""Generate and verify the finite tables of GST v3.37. Keep assertions enabled."""
import hashlib,json,os,sys,resource
from collections import Counter,defaultdict
from itertools import product
from pathlib import Path
from functools import cache
import spectrum as S
import model as M
from spectrum import ROOT,ACTIVE,SPECIAL,RECS,ENDS,PROFILES

def J(v):
    return (json.dumps(v,sort_keys=True,indent=2)+'\n').encode()
def CSV(header,rows):
    return (header+'\n'+''.join(','.join(map(str,r))+'\n' for r in rows)).encode()
def sources():
    ref=json.loads((ROOT/'data/origin.json').read_bytes())
    assert ref['source_doi']=='10.5281/zenodo.25155695'
    for f,obj in ref['files'].items():
        assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==obj['sha256'],f
    assert [tuple(map(int,s.split(','))) for s in (ROOT/'data/thirteen_profiles.csv').read_text().splitlines()[1:]]==PROFILES
    spec=iter((ROOT/'data/posets.txt').read_text().splitlines())
    assert int(next(spec))==12
    paths=edges=0
    for row in spec:
        r,u,v,n,ne,can=map(int,row.split())
        orders,parts,bits,rel=S.local(r,v)
        assert M.CANON[r][0]==u and n==M.CAP[r] and can==int(M.CANON[r][1]==v)
        assert tuple(tuple(map(int,next(spec).split())) for _ in range(ne))==rel
        assert len(set(bits))==len(orders)
        T=M.paths(u,v);assert len(T)==len(orders) and not M.active(u,v)
        ids={seq:i for i,seq in enumerate(orders)}
        swaps=set()
        for i,w in enumerate(orders):
            for j in range(n-1):
                t=w[:j]+(w[j+1],w[j])+w[j+2:]
                if t in ids:swaps.add((i,ids[t]))
        assert swaps==set(M.edits(T,M.book({})))
        paths+=len(T);edges+=len(swaps)//2
    assert (paths,edges)==(1887,5308)
    assert len(M.UNIVERSAL)==20 and len(set(M.UNIVERSAL))==20
    for r in M.UNIVERSAL:
        g=M.case(*r);assert g['H']>=6 and min(g['J'])>=4 and max(g['J'])<g['H']
    for v in (72,73):S.index_maps(17,v)
    for v in (281,282):S.index_maps(18,v)

def rows():
    sources()
    data={}
    local=[]
    for r in ACTIVE:
        freq,_=S.catalog(r)
        assert all(n==freq['-' if z=='+' else '+' if z=='-' else '0',d] for (z,d),n in freq.items())
        local.extend((r,z,d,n) for (z,d),n in sorted(freq.items()))
    data['results/local.csv']=CSV('record,sign,cost,ordered_pairs',local)
    patterns=[];decisions=[];dist=[];intervals=[];witness=[];costs=[]
    for i,t in enumerate(PROFILES):
        for pattern in S.templates(t):
            c=S.coloring(t,pattern)
            patterns.append((i,pattern,*[''.join(str(k) for k in c[r]) for r in RECS]))
        for sig in map(''.join,product('+-0',repeat=3)):
            decisions.append((i,sig,int(any(S.accepts(p,sig) for p in S.templates(t)))))
        balanced=t[3]==t[4]
        P=S.distribution(balanced,247);Q=S.distribution(balanced,260)
        assert set(P)==set(Q) and all(P[k]==4*Q[k] for k in Q)
        assert sum(P.values())==(209484693504 if balanced else 97438629888)
        assert sum(n for (k,d),n in P.items() if d==22)==870912*(1+balanced)
        assert len(P)==(224 if balanced else 184)
        for k in range(32):
            bd=S.bounds(t,k)
            observed=sorted(d for s,d in P if k==s)
            assert observed==([] if bd is None else list(range(bd[0],bd[1]+1)))
            if not bd:continue
            intervals.append((i,k,*bd))
            for d in observed:
                dist.append((i,k,d,P[k,d],Q[k,d]))
                pat,pp=S.choose(t,k,d)
                assert S.inspect_pairs(pp,ENDS[0])[1:]==(k,d)
                witness.append((i,k,d,pat,*[x for r in ACTIVE for x in pp[r]]))
        for d in range(22,56):
            n=sum(w for (k,u),w in P.items() if u==d)
            minimal=min(len(S.names(k)) for (k,u) in P if u==d)
            expect=2 if d<=28 or (30 if balanced else 32)<=d<=39 else 3 if d<=53 else d-50
            assert minimal==expect and n>0
            costs.append((i,d,minimal,n,n//4))
    assert len(witness)==2512 and len(intervals)==168 and len(patterns)==38
    assert len(decisions)==351
    data['results/patterns.csv']=CSV('profile,pattern,'+','.join('r'+str(r) for r in RECS),patterns)
    data['results/signs.csv']=CSV('profile,signs,feasible',decisions)
    data['results/intervals.csv']=CSV('profile,mask,minimum,maximum',intervals)
    data['results/distribution.csv']=CSV('profile,mask,cost,tuples247,tuples260',dist)
    data['results/costs.csv']=CSV('profile,cost,min_changes,tuples247,tuples260',costs)
    data['results/witnesses.csv']=CSV('profile,mask,cost,pattern,'+','.join(f'p{r},q{r}' for r in ACTIVE),witness)
    summary=dict(version='v3.37',date='2026-12-15',doi='10.5281/zenodo.25155711',
        profiles=13,profile_sign_tests=len(decisions),admitted_profile_signs=sum(x[2] for x in decisions),
        profiles_by_support=len(intervals),profile_support_costs=len(witness),templates=len(patterns),
        all_histories_checked_per_sweep=2512*20*8,retained_pairs=20,endpoint_triples=8,
        local_pairs_counted=len_local_pairs(),cases=[])
    for label,equal in [('unequal',False),('equal',True)]:
        for ep in (247,260):
            P=S.distribution(equal,ep)
            summary['cases'].append(dict(boundaries=label,lower3=ep,tuples=sum(P.values()),
                support_costs=len(P),supports=len(set(k for k,d in P)),
                by_changes={str(j):sum(n for (k,d),n in P.items() if len(S.names(k))==j) for j in range(2,6)},
                at22=sum(n for (k,d),n in P.items() if d==22),at55=sum(n for (k,d),n in P.items() if d==55)))
    data['results/summary.json']=J(summary)
    ex=[S.solve(PROFILES[0],d=29),S.solve(PROFILES[0],k=S.mask([7,15]),d=32),
        S.solve(PROFILES[0],k=S.mask([7,17]),d=29),S.solve(PROFILES[2],ep=ENDS[-1],d=30,k=S.mask([15,17])),
        S.solve(PROFILES[4],ret=M.UNIVERSAL[0],ep=ENDS[-1],d=55)]
    base=S.solve(PROFILES[0],d=22)['paths']
    ex.extend(S.solve(t,pairs=base) for t in PROFILES)
    assert sum(x['feasible'] for x in ex[5:])==8
    reverse={r:(q,p) for r,(p,q) in base.items()}
    assert sum(S.solve(t,pairs=reverse)['feasible'] for t in PROFILES)==8
    data['examples/paths.json']=J(base)
    data['examples/requests.json']=J(ex)
    return data,witness

def len_local_pairs():
    return sum(len(S.local(r)[0])**2 for r in ACTIVE)

def sweep(task):
    ret,records=task
    seen=0
    for ep in ENDS:
        for i,k,d,pattern,*ids in records:
            pp={r:(0,0) for r in RECS}
            pp.update(dict(zip(ACTIVE,zip(ids[::2],ids[1::2]))))
            actual=S.translate(pp,ep)
            obj=S.construct(PROFILES[i],pattern,actual,ret,ep)
            S.verify_obj(obj,PROFILES[i],k,d,ret,ep)
            seen+=1
    assert seen==20096
    return ret,seen,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
