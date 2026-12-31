"""Recompute GST v3.39 tables and verify constructions; keep assertions enabled."""
import argparse,hashlib,json,platform,resource,subprocess,tempfile,time
from pathlib import Path
from collections import Counter
from itertools import product
import minima as M
S=M.S;B=M.B;ROOT=M.ROOT

def csv(header,rows):return (header+'\n'+''.join(','.join(map(str,row))+'\n' for row in rows)).encode()
def js(obj):return (json.dumps(obj,indent=2,sort_keys=True)+'\n').encode()

def tables():
    for name,info in json.loads((ROOT/'data/origin.json').read_text())['files'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==info['sha256'],name
    rows=[]
    for r in S.ACTIVE:
        rows.extend((r,'internal',d,n) for d,n in sorted(M.poly(r).items()))
        if r==15:rows.extend((15,'full',d,n) for d,n in sorted(M.poly(15,False).items()))
    pairs=Counter();bits=S.local(15)[2];mask=M.internal_mask(15)
    for x in bits:
        for y in bits:
            e=((x^y)&mask).bit_count();cross=((x^y)&~mask).bit_count();pairs[e,cross]+=1
    L,D=M.distributions()
    return {'results/factors.csv':csv('record,kind,distance,ordered_pairs',rows),
            'results/record15_joint.csv':csv('internal,cross,ordered_pairs,minimum_signed_visit',
                         [(e,x,n,40+2*e) for (e,x),n in sorted(pairs.items())]),
            'results/distances.csv':csv('distance,L_or_R,D',[(d,L.get(d,0),D.get(d,0)) for d in range(111)])}

def constructions():
    count=vertices=0;lengths=Counter();peaks=Counter();cov=set()
    bits=S.local(15)[2];mask=M.internal_mask(15);keys=list(dict.fromkeys(x&mask for x in bits))
    groups=[[i for i,x in enumerate(bits) if x&mask==key] for key in keys]
    assert len(groups)==12 and all(len(g)==126 for g in groups)
    groupof={w:(a,k) for a,g in enumerate(groups) for k,w in enumerate(g)}
    def check(p,q):
        nonlocal count,vertices
        obj=M.connect(p,q,B.TYPES['D']);walk=obj['walk']
        assert walk[0]['paths']==p and walk[-1]['paths']==q
        # Recheck actual event words, independently of route graph membership.
        for u,v in zip(walk,walk[1:]):
            changes=[(r,k) for r in S.RECS for k in (0,1) if u['paths'][r][k]!=v['paths'][r][k]]
            assert len(changes)==1;r,k=changes[0]
            orders=S.local(r)[0];a=orders[u['paths'][r][k]];b=orders[v['paths'][r][k]]
            j=[i for i in range(len(a)) if a[i]!=b[i]]
            assert len(j)==2 and j[1]==j[0]+1 and a[j[0]]==b[j[1]] and a[j[1]]==b[j[0]]
        count+=1;vertices+=len(walk);lengths[obj['distance']]+=1;peaks[obj['minimum_cost_ceiling']]+=1
        cov.add((bits[p[15][0]]&mask,bits[q[15][0]]&mask))
    for w in range(1512):
        a,k=groupof[w]
        targets=[w,groups[(a+1)%12][(k+63)%126],groups[k%12][(37*k+a)%126],groups[(a+k)%12][125-k]]
        for c,z in enumerate(targets):
            for s,t in product('+-',repeat=2):
                p=M.endpoint_tuple(s,(w%2,w%3,(w//2)%2,w,w%6))
                q=M.endpoint_tuple(t,(c%2,(w//3+c)%3,(c//2)%2,z,(w//6+c)%6))
                check(p,q)
        if (w+1)%378==0:print('constructor sweep',w+1,'of 1512',flush=True)
    for a,b,c,d in product(range(3),range(3),range(6),range(6)):
        w=(a*504+b*168+c*28+d)%1512;z=(w*37+113)%1512
        for s,t in product('+-',repeat=2):
            check(M.endpoint_tuple(s,(0,a,1,w,c)),M.endpoint_tuple(t,(1,b,0,z,d)))
    for name in ('diameter','same','reversal'):
        o=M.example(name);check(o['walk'][0]['paths'],o['walk'][-1]['paths'])
    p=M.endpoint_tuple();check(p,p)
    assert len(cov)==144 and count==25492
    return dict(walks=count,vertex_occurrences=vertices,internal15_pairs_covered=len(cov),
                length_counts=dict(sorted(lengths.items())),ceiling_counts=dict(sorted(peaks.items())))

def histories():
    diameter=M.example('diameter');same=M.example('same')
    negfirst={r:p[::-1] for r,p in same['walk'][0]['paths'].items()}
    neglast={r:p[::-1] for r,p in same['walk'][-1]['paths'].items()}
    negative=M.connect(negfirst,neglast,B.TYPES['R']);total=0
    for t in S.PROFILES:
        cases=[negative if t[3]==3 else same]
        if t[3]==t[4]:cases.append(diameter)
        for ep,ret,obj in product(S.ENDS,S.m.UNIVERSAL,cases):
            n=len(S.local(3,ep[0])[0])
            for state in obj['walk']:
                p=S.translate(state['paths'],ep);p[3]=(n-1,n-1)
                sig,k,d=S.inspect_pairs(p,ep)
                pat=next(x for x in S.templates(t) if S.accepts(x,sig))
                h=S.construct(t,pat,p,ret,ep);S.verify_obj(h,t,k,d,ret,ep)
                assert all(tuple(h['intervals'][str(r)][2:])==p[r] for r in S.RECS)
                total+=1
    assert total==192640
    return total

def transported_examples():
    n=0
    for ep in S.ENDS:
        for t in S.PROFILES:
            kind='diameter' if t[3]==t[4] else 'same';obj=M.example(kind)
            p,q=[S.translate(obj['walk'][i]['paths'],ep) for i in (0,-1)]
            if t[3]==3:p,q=[{r:v[::-1] for r,v in x.items()} for x in (p,q)]
            w=len(S.local(3,ep[0])[0])-1;p[3]=q[3]=(w,w)
            for ret in S.m.UNIVERSAL:
                z=M.connect(p,q,t,ret,ep);assert z['distance']==(110 if kind=='diameter' else 66);n+=1
    assert n==2080
    return n

def main():
    p=argparse.ArgumentParser();p.add_argument('--write',action='store_true');p.add_argument('--metrics',type=Path)
    a=p.parse_args();start=time.monotonic();data=tables()
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'direct'
        subprocess.run(['g++','-std=c++17','-O2',str(ROOT/'code/direct.cpp'),'-o',str(exe)],check=True)
        log=subprocess.check_output([str(exe),str(ROOT/'data/posets.txt'),tmp])
        for name in ('factors.csv','record15_joint.csv','distances.csv'):
            assert (Path(tmp)/name).read_bytes()==data['results/'+name],name
        data['results/direct.log']=log;print(log.decode().strip(),flush=True)
    walks=constructions();print('PASS constructor sweep',json.dumps(walks),flush=True)
    transported=transported_examples();print('PASS',transported,'transported endpoint-pair constructions',flush=True)
    h=histories();print('PASS',h,'complete history-pair reconstructions',flush=True)
    for name in ('diameter','same','reversal'):data['examples/'+name+'.json']=js(M.example(name))
    L,D=M.distributions()
    summary=dict(version=M.VERSION,doi=M.DOI,date='2026-12-15',fixed_common_path_at_record3=True,
                 minimum_vertices_L_R=108864,minimum_vertices_D=217728,
                 ordered_endpoint_pairs_L_R=sum(L.values()),ordered_endpoint_pairs_D=sum(D.values()),
                 diameter_L_R=max(L),diameter_D=max(D),diameter_ordered_pairs_L_R=L[max(L)],
                 diameter_ordered_pairs_D=D[max(D)],local_BFS_ordered_pairs=2313053,
                 exact_signed_visit_pairs=1512**2,signed_pairs_per_minimization=144,
                 constructor_checks=walks,transported_endpoint_pairs=transported,history_pairs=h)
    data['results/summary.json']=js(summary)
    for f,raw in data.items():
        if a.write:(ROOT/f).write_bytes(raw)
        else:assert (ROOT/f).read_bytes()==raw,f
    metrics=dict(seconds=round(time.monotonic()-start,3),python=platform.python_version(),
                 address_space_limit=S.m.LIMIT,parent_peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                 child_peak_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024)
    if a.metrics:
        if a.metrics.resolve().is_relative_to(ROOT):p.error('metrics must be outside the package')
        a.metrics.write_bytes(js(metrics))
    print('PASS GST v3.39',json.dumps(metrics),flush=True)
if __name__=='__main__':main()
