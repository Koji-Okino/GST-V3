"""Checks for GST v3.38; numerical assertions must remain enabled."""
import hashlib,json,subprocess,resource,sys,time,tempfile,platform
from collections import Counter,deque
from itertools import product
from pathlib import Path
import barriers as B
import spectrum as S
ROOT=B.ROOT

def csv(header,rows):return (header+'\n'+''.join(','.join(map(str,row))+'\n' for row in rows)).encode()
def js(x):return (json.dumps(x,indent=2,sort_keys=True)+'\n').encode()

def local_audit():
    out=[]
    for r in S.ACTIVE:
        bits=S.local(r)[2];sign=[S.order_types(r)[i] for i in range(len(bits))];G=B.graph(r);n=len(bits)
        freq=Counter((S.sign(sign[p],sign[q]),(x^y).bit_count()) for p,x in enumerate(bits) for q,y in enumerate(bits))
        for cond in ('*','+','-') if r in S.SPECIAL else ('*',):
            costs=Counter()
            for (z,d),number in freq.items():
                if cond in ('*',z):costs[d]+=number
            low,high=min(costs),max(costs)
            out.append((r,cond,low,high,costs[low],costs[low]+costs[low+1],sum(costs.values()),sum(costs.values())-costs[low]))
    return csv('record,condition,min_cost,max_cost,min_pairs,sublevel_vertices,total_pairs,descent_checks',out)

def tables():
    for name,info in json.loads((ROOT/'data/origin.json').read_text())['files'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==info['sha256'],name
    data={};chambers=[];inter=[]
    for cls,t in B.TYPES.items():
        pats=S.templates(t)
        for p in pats:chambers.append((cls,p,*B.chamber(p)))
        for i,p in enumerate(pats):
            for q in pats[:i]:
                h=B.intersection(p,q)
                if h is not None:inter.append((cls,q,p,h))
    assert all(h==42 for cls,p,q,h in inter)
    assert len(inter)==8 # one each in L/R, six in D
    data['results/chambers.csv']=csv('class,pattern,min_cost,min_vertices',chambers)
    data['results/intersections.csv']=csv('class,first,second,min_cost',inter)
    data['results/components.csv']=csv('budget,L,R,D',[(b,*(B.component_count(k,b) for k in B.TYPES)) for b in range(57)])
    data['results/local_audit.csv']=local_audit()
    # Check the exact-sign graph and that an edge retains a common chamber.
    sigs=list(map(''.join,product('+-0',repeat=3)));edges=[]
    for cls,t in B.TYPES.items():
        pats=S.templates(t);valid=[s for s in sigs if any(S.accepts(p,s) for p in pats)]
        for i,s in enumerate(valid):
            for u in valid[:i]:
                diff=[j for j in range(3) if s[j]!=u[j]]
                if len(diff)==1 and '0' in (s[diff[0]],u[diff[0]]):
                    assert any(S.accepts(p,s) and S.accepts(p,u) for p in pats)
                    edges.append((cls,u,s))
        assert len(valid)==(12 if cls=='D' else 5)
    data['results/sign_edges.csv']=csv('class,first,second',edges)
    return data


def all_reversals():
    minima={}
    for r in (7,17):
        minima[r]={s:[] for s in '+-'}
        n=len(S.local(r)[0])
        for p in range(n):
            for q in range(n):
                s=B.pair_sign(r,(p,q))
                if s!='0' and B.pair_cost(r,(p,q))==S.LO[r]:minima[r][s].append((p,q))
        assert [len(minima[r][s]) for s in '+-']==([3,3] if r==7 else [6,6])
    # Audit all local route steps before composing them.
    for r in S.SPECIAL:
        routes=([B.activate(r,w,s) for w in range(len(S.local(r)[0])) for s in '+-'] if r==15
                else [B.reverse_pair(r,*p) for s in '+-' for p in minima[r][s]])
        for route in routes:
            for a,b in zip(route,route[1:]):
                diff=[i for i in range(2) if a[i]!=b[i]];assert len(diff)==1
                i=diff[0];assert b[i] in B.graph(r)[a[i]]
    # Verify every essential minimum tuple, with matching records 2/12/3 suppressed.
    walks=vertices=0
    metrics={}
    for s in '+-':
        for p7,p17,w15 in product(minima[7][s],minima[17][s],range(len(S.local(15)[0]))):
            pairs={r:(0,0) for r in S.RECS};pairs[7]=p7;pairs[17]=p17;pairs[15]=(w15,w15)
            walk=B.reverse_walk(pairs);peak=changed=0
            for state in walk:
                if state not in metrics:
                    costs=[B.pair_cost(r,p) for r,p in zip(S.SPECIAL,state)]
                    signs=''.join(B.pair_sign(r,p) for r,p in zip(S.SPECIAL,state))
                    assert any(S.accepts(p,signs) for p in S.templates(B.TYPES['D']))
                    metrics[state]=(sum(costs),sum(d>0 for d in costs))
                cost,n=metrics[state];peak=max(peak,cost);changed=max(changed,n)
                vertices+=1
            assert peak==42 and changed==3 and len(walk)==85
            walks+=1
    assert walks==54432 and vertices==4626720
    return dict(essential_walks=walks,walk_vertices_checked=vertices,distinct_vertices_checked=len(metrics),
                moves_each=84,peak_cost_each=42,peak_changed_records_each=3,
                cost22_tuples_per_fixed_record3_path=4*walks)


def histories():
    total=0; example=B.solve(B.TYPES['D'])
    # Every walk state, all three profiles, all retained pairs and endpoint choices.
    for ep in S.ENDS:
        for ret in S.m.UNIVERSAL:
            for t in (x for x in S.PROFILES if x[3]==x[4]):
                for step in example['walk']:
                    pairs=S.translate(step['paths'],ep)
                    # Choose the last common record-3 path, to exercise endpoint freedom.
                    n=len(S.local(3,ep[0])[0]);pairs[3]=(n-1,n-1)
                    sig,k,d=S.inspect_pairs(pairs,ep)
                    pat=next(p for p in S.templates(t) if S.accepts(p,sig))
                    obj=S.construct(t,pat,pairs,ret,ep);S.verify_obj(obj,t,k,d,ret,ep)
                    assert all(tuple(obj['intervals'][str(r)][2:])==pairs[r] for r in S.RECS)
                    total+=1
    assert total==40800
    return total


def main():
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--write',action='store_true');p.add_argument('--metrics',type=Path)
    a=p.parse_args();start=time.monotonic();data=tables()
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'direct'
        subprocess.run(['g++','-std=c++17','-O2',str(ROOT/'code/direct.cpp'),'-o',str(exe)],check=True)
        result=subprocess.check_output([str(exe),str(ROOT/'data/posets.txt'),d])
        for f in ['local_audit.csv','components.csv']:assert (Path(d)/f).read_bytes()==data['results/'+f],f
        data['results/direct.log']=result
        print(result.decode().strip(),flush=True)
    rev=all_reversals();print('PASS',rev,flush=True)
    count=histories();print('PASS',count,'complete history-pair reconstructions',flush=True)
    data['examples/reversal.json']=js(B.solve(B.TYPES['D']))
    data['results/summary.json']=js(dict(version='v3.38',doi='10.5281/zenodo.25155746',date='2026-12-15',
                reversal=rev,history_pairs=count,profiles=13,retained_pairs=20,endpoint_configurations=8,
                fixed_common_path_at_record3=True,local_ordered_pairs=2313053,critical_ceiling=42))
    for f,raw in data.items():
        if a.write:(ROOT/f).write_bytes(raw)
        else:assert (ROOT/f).read_bytes()==raw,f
    metrics=dict(seconds=round(time.monotonic()-start,3),python=platform.python_version(),
                 address_space_limit=S.m.LIMIT,parent_peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                 child_peak_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024,
                 generated_files=len(data),history_pairs=count,essential_reversal_walks=rev['essential_walks'])
    if a.metrics:
        if a.metrics.resolve().is_relative_to(ROOT):p.error('metrics must be outside the archive directory')
        a.metrics.write_bytes(js(metrics))
    print('PASS GST v3.38',json.dumps(metrics),flush=True)
if __name__=='__main__':main()
