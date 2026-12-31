"""Indexed histories, explicit non-graded intervals and whole-cover witnesses."""
from history_model import *
from select_history import Histories
from copy import deepcopy

def verify(obj):
    current=[mask(r['failures']) for r in obj['records']]
    assert len(current)==len(set(current))==65
    for r in obj['records']:
        assert base.prev.violations(r['labels'])==frozenset(r['failures'])
    for r in obj['steps']:
        a,b=mask(r['before']),mask(r['after']);assert a in current and below(b,a)
        if obj['saturated']:assert b in EDGE[a]
        assert base.prev.violations(r['labels'])==frozenset(r['after'])
        current[current.index(a)]=b
        assert len(set(current))==65
    assert not any(LOW[v] for v in current)
    assert sorted(cells(v) for v in current)==obj['final_profile']
    assert len(obj['steps'])==obj['length']

def make(roots,events,saturated):
    current=roots[:];steps=[]
    for i,v in events:
        steps.append(dict(before=cells(current[i]),after=cells(v),labels=NODES[v]['labels']))
        current[i]=v
    obj=dict(source='all',saturated=saturated,length=len(events),
             records=[dict(failures=cells(v),labels=NODES[v]['labels'],endpoints=list(NODES[v]['endpoints'])) for v in roots],
             steps=steps,final_profile=sorted(cells(v) for v in current))
    s=Histories('all',saturated);obj['index']=s.rank(obj);obj['total_at_length']=s.size(len(events))
    assert s.select(len(events),obj['index'])['steps']==steps
    verify(obj)
    return obj

def main():
    data=load('data/histories.json');checked=0;full=0
    for saturated,kind in ((False,'strict'),(True,'saturated')):
        for source in ('I','II','III','all'):
            s=Histories(source,saturated)
            p=data['union_histories'][kind]['coefficients'] if source=='all' else data['source_histories'][kind][source]['coefficients']
            assert [s.size(i) for i in range(len(p))]==p
            for length,n in enumerate(p):
                if not n:continue
                for index in sorted({0,n//2,n-1}):
                    obj=s.select(length,index);assert s.rank(obj)==index
                    obj['records'].reverse();assert s.rank(obj)==index
                    # Direct label checks on one endpoint of every length class.
                    if index==0:verify(obj);full+=1
                    checked+=1
    s=Histories('I')
    examples={'source_I_shortest':s.select(12,0),'source_I_longest':s.select(58,s.size(58)-1),
              'source_III_saturated_shortest':Histories('III',True).select(27,0)}
    # A globally unique endpoint can coexist with twelve nonminimal records and height 39.
    roots=[max((v for v in row if len(NODES[v]['endpoints'])==1),key=lambda v:(len(P[v]),v)) for row in IDEALS['I']]
    assert sum(bool(LOW[v]) for v in roots)==12 and sum(len(P[v])-1 for v in roots)==39
    short=[];long=[]
    for i,v in enumerate(roots):
        if LOW[v]:short.append((i,min(u for u in LOW[v] if not LOW[u])))
        while LOW[v]:
            v=min(u for u in LOW[v] if len(P[u])==len(P[v])-1);long.append((i,v))
    examples['unique_endpoint_shortest']=make(roots,short,False)
    examples['unique_endpoint_longest']=make(roots,long,True)
    assert examples['unique_endpoint_shortest']['final_profile']==examples['unique_endpoint_longest']['final_profile']
    # Two saturated paths between the very same profiles, of lengths three and four.
    top=mask([6,18,19,27,43,49,63,64,69,73,78,109]);bottom=mask([18,27,63,109])
    interval=[v for v in ORDER if bottom&v==bottom and v&top==v]
    paths=[]
    def visit(v,path):
        if v==bottom:paths.append(path);return
        for u in sorted(EDGE[v]):
            if bottom&u==bottom:visit(u,path+[u])
    visit(top,[top]);hist=Counter(len(p)-1 for p in paths)
    assert set(hist)=={3,4} and len(interval)==14
    pos=next(i for i,v in enumerate(TOPS['I']) if v==CAPS[0])
    roots=[min(v for v in row if not LOW[v]) for row in IDEALS['I']];roots[pos]=top
    selected={n:min(p for p in paths if len(p)-1==n) for n in (3,4)}
    for n,path in selected.items():examples['same_endpoint_'+str(n)]=make(roots,[(pos,v) for v in path[1:]],True)
    assert examples['same_endpoint_3']['final_profile']==examples['same_endpoint_4']['final_profile']
    proof=dict(top=cells(top),bottom=cells(bottom),bottom_id=list(NODES[bottom]['endpoints']),
               interval_size=len(interval),saturated_length_counts=dict(hist),
               interval=[dict(failures=cells(v),labels=NODES[v]['labels'],covers=[cells(u) for u in EDGE[v] if u in interval]) for v in interval],
               selected_paths={n:[cells(v) for v in path] for n,path in selected.items()})
    emit('data/non_graded.json',proof)
    for name,obj in examples.items():
        verify(obj);emit('examples/'+name+'.json',obj)
    # Direct query-coverage checks for the two new initial whole-cover examples.
    counts=[]
    for name in ('unique_endpoint_shortest','same_endpoint_3'):
        obj=examples[name]
        edges=[set(r['failures']) for r in obj['records'][:19]]+[base.prev.bad[j] for j in base.prev.rest]
        nodes=base.prev.verify_edges(edges);counts.append(dict(example=name,minimum_residual_hitting_size=17,smallest_obstructions=204,search_nodes=nodes))
    bad=s.select(12,0);bad['steps'][0]['after']=bad['steps'][0]['before'][:]
    nonterminal=s.select(12,0);nonterminal['steps'].pop();nonterminal['length']-=1
    duplicate=s.select(12,0);duplicate['records'][0]=deepcopy(duplicate['records'][1])
    unknown=s.select(12,0);unknown['source']='II'
    invalid=[lambda:s.select(12,-1),lambda:s.select(12,s.size(12)),lambda:s.select(11,0),
             lambda:s.size(-1),lambda:Histories('IV'),lambda:s.rank(bad),lambda:s.rank(nonterminal),
             lambda:s.rank(duplicate),lambda:s.rank(unknown),lambda:Histories('I',True).select(32,0)]
    for f in invalid:
        try:f()
        except ValueError:pass
        else:raise AssertionError('Invalid request accepted')
    emit('results/history_checks.json',dict(indexed_roundtrips=checked,direct_label_history_checks=full,
           invalid_requests_rejected=len(invalid),example_files=len(examples),direct_cover_checks=counts,
           same_endpoint_saturated_length_counts=dict(hist),all_passed=True))
    print('PASS all supported length classes, unordered ranking, ten invalid requests, and two direct cover checks')
if __name__=='__main__':main()
