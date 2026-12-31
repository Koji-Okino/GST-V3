"""Verify the weighted local lemma, every low-cost obstruction and all optima."""
from pathlib import Path
from collections import Counter
from itertools import combinations,product
import hashlib,json,struct
import optimal as O
import criterion as C
import records as R
import path_pairs as P

ROOT=O.ROOT
def encoded(x):return (json.dumps(x,indent=2,sort_keys=True)+'\n').encode()

def endpoint_checks():
    report=R.background_check();rows=[];spec=[];csv=['record,upper,lower,a,b,c,e,f,cost']
    for recrow in report['records']:
        rec=recrow['record']
        for ep in recrow['options']:
            u,v=ep['upper'],ep['lower'];word,rel,words=R.event_poset(u,v)
            T=R.paths(u,v);E=R.edits(T,R.book({}));assert not R.active(u,v)
            ids={w:i for i,w in enumerate(words)};swaps=set()
            for i,w in enumerate(words):
                for k in range(len(w)-1):
                    alt=w[:k]+(w[k+1],w[k])+w[k+2:]
                    if alt in ids:swaps.add((i,ids[alt]))
            assert set(E)==swaps
            assert all(b-a==c-a==2 for a,b,c in E.values())
            local=R.record_data(rec,v)
            costs=Counter()
            for option in local['options']:
                t=tuple(option['counts']);w=O.weight(t,len(word));costs[w]+=1
                csv.append(','.join(map(str,(rec,u,v,*t,w))))
                # Construct all local colors on the eight palette points.
                marks={}
                for component,choice in zip(local['components'],option['choices']):
                    op=component['options'][choice];colors=op['colors'];relc=component['relations']
                    palette=R.palette(6,[5],op['region'])
                    selected={i for i,c in enumerate(colors) if c}
                    lower={i for i,j in relc if j in selected and i not in selected}
                    for i,event in enumerate(component['events']):marks[event]=palette[colors[i] if colors[i] else 0 if i in lower else 3]
                first=tuple(sorted(word,key=lambda e:(*marks[e],word.index(e))))
                second=tuple(sorted(word,key=lambda e:(marks[e][1],marks[e][0],word.index(e))))
                assert first in ids and second in ids
                rank={e:i for i,e in enumerate(second)}
                inv=sum(rank[x]>rank[y] for x,y in combinations(first,2));assert inv==w
                actual=tuple(sum(P.unit(m)[k] for m in marks.values()) for k in range(5));assert actual==t
            canonical=(u,v)==R.CANON[rec]
            if not canonical:
                can=dict(O.options(rec))
                assert all(tuple(op['counts']) in can and can[tuple(op['counts'])]==O.weight(op['counts'],len(word)) for op in local['options'])
            if rec==3 and v==260:assert costs[3]==0
            spec.append((rec,u,v,len(word),int(canonical),rel))
            rows.append(dict(record=rec,upper=u,lower=v,canonical=canonical,events=len(word),event_word=word,relations=rel,
                             local_profiles=len(local['options']),cost_distribution=costs,paths=len(T),edges=len(E)//2,
                             no_variable_rules=True,edges_exactly_adjacent_swaps=True))
    assert len(rows)==12 and sum(r['paths'] for r in rows)==1887 and sum(r['edges'] for r in rows)==5308
    lines=[str(len(spec))]
    for rec,u,v,n,canon,rel in spec:
        lines.append(f'{rec} {u} {v} {n} {len(rel)} {canon}')
        lines.extend(f'{i} {j}' for i,j in rel)
    return rows,('\n'.join(lines)+'\n').encode(),('\n'.join(csv)+'\n').encode()

def proof_outputs():
    origin=json.loads((ROOT/'data/origin.json').read_text())
    for name,x in origin['files'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==x['sha256'],name
    endpoints,spec,local=endpoint_checks()
    T=C.domain();N=tuple(t for t in T if C.closed(t)['status']=='one_change');assert len(N)==1962
    out=bytearray(b'G335C001'+struct.pack('<IHH',len(N),len(O.scenarios()),4))
    scenario_csv=['id,records,costs,kernels,positive_profiles'];positive=[];summary=[];counts_total=0
    for index,(recs,costs,sums) in enumerate(O.scenarios()):
        rest=C.Capacities([R.CAP[r] for r in R.RECORDS if r not in recs])
        values=[sum(rest.count(tuple(x-y for x,y in zip(t,u))) for u in sums) for t in N]
        assert max(values)<2**32
        hits=sum(v>0 for v in values)
        if hits:
            assert recs==(3,) and costs==(3,) and hits==1962
            positive.append(index)
        else:assert not any(values)
        counts_total+=len(values);out.extend(struct.pack('<'+'I'*len(values),*values))
        scenario_csv.append(','.join(map(str,(index,';'.join(map(str,recs)),';'.join(map(str,costs)),len(sums),hits))))
        summary.append(dict(id=index,records=recs,costs=costs,kernels=len(sums),positive_profiles=hits,maximum_count=max(values)))
    assert len(positive)==1 and counts_total==135378 and len(out)==541528
    assert Counter((len(r),sum(c)) for r,c,s in O.scenarios())=={(1,1):6,(1,2):4,(1,3):4,(2,2):15,(2,3):20,(3,3):20}
    # The four optimal ordered pairs are a strict half of the inherited eight.
    distances=P.local_graph()['distances']
    assert {(i,j) for i,j in P.FORWARD+P.REVERSE if distances[i][j]==3}==set(O.F+O.B)
    assert all(distances[i][j] in (3,4) for i,j in P.FORWARD+P.REVERSE)
    certificate=[];decisions=0
    rest=C.engines()[1]
    for t in N:
        for pair in sorted(O.F+O.B):
            code=8*pair[0]+pair[1];permitted=pair in O.decide(t)['optimal_record3_pairs']
            possible=any(rest.count(tuple(x-y for x,y in zip(t,u))) for u,m in P.local_table()[0][code])
            assert possible==permitted;decisions+=1
            if permitted:certificate.append((t,code,O.witness(t,pair)))
    assert decisions==7848 and len(certificate)==5772
    keys=[(t,code) for t,code,w in certificate]
    assert keys==sorted(set(keys))
    cert=bytearray(b'G335O001'+struct.pack('<IHH',len(certificate),4,14))
    for t,code,w in certificate:cert.extend(bytes([*t,code])+struct.pack('<4H',*w))
    assert len(cert)==80824
    assert [(tuple(cert[i:i+5]),cert[i+5],struct.unpack('<4H',cert[i+6:i+14])) for i in range(16,len(cert),14)]==certificate
    inherited=(ROOT/'data/direction_witnesses.bin').read_bytes()
    assert inherited[:8]==b'G334D001' and len(inherited)==40420
    old_rows=[(tuple(inherited[i:i+5]),inherited[i+5],struct.unpack('<4H',inherited[i+6:i+14])) for i in range(16,len(inherited),14)]
    assert old_rows==[(t,code,w) for t,code,w in certificate if code in (3,24)]
    class_csv=['a,b,c,e,f,minimum_local_rewrites,optimal_changed_record,ordered_pair_mask']
    for t in T:
        d=O.decide(t);minimum=d['minimum_local_rewrites']
        class_csv.append(','.join(map(str,(*t,-1 if minimum is None else minimum,3 if minimum==3 else -1,sum(1<<(8*i+j) for i,j in d['optimal_record3_pairs'])))))
    data={'data/posets.txt':spec,'results/local_options.csv':local,'results/local_graphs.json':encoded(endpoints),
          'results/scenarios.csv':('\n'.join(scenario_csv)+'\n').encode(),'results/low_cost_counts.bin':bytes(out),
          'data/optimal_witnesses.bin':bytes(cert),'results/classification.csv':('\n'.join(class_csv)+'\n').encode()}
    result=dict(version='v3.35 final',formal_profiles=12656,matching_profiles=10683,nonmatching_profiles=1962,impossible_profiles=11,
                minimum_nonmatching_cost=3,unique_optimal_changed_record=3,required_record3_interval=[273,247],
                scenarios=69,scenario_kernels=432,scenario_profile_counts=135378,zero_scenarios=68,
                positive_scenario=summary[positive[0]],proof_bytes=len(out),optimal_pair_decisions=decisions,
                optimal_profile_pair_witnesses=5772,optimal_certificate_bytes=len(cert),
                retained_pairs=20,optimal_endpoint_configurations=4,all_endpoint_configurations=8,
                local_intervals=12,local_paths=1887,local_edges=5308,local_profiles=sum(r['local_profiles'] for r in endpoints),
                inherited_files=len(origin['files']),external_scientific_replication=False)
    return result,data,certificate

def verify_histories(certificate,progress=True):
    calls=0
    for retained in P.UNIVERSAL:
        for endpoints in O.ENDPOINTS:
            for t,code,w in certificate:
                pair=divmod(code,8);obj=O.history(t,pair,retained,endpoints,saved=w)
                answer=P.classify(obj)
                assert answer['universal'] and answer['pair']==list(retained)
                assert tuple(answer['statistics'][k] for k in ('a','b','c','e','f'))==t
                assert obj['intervals']['3'][2:]==list(pair)
                assert O.local_cost(obj)==(3,[3])
                assert all(x[2:]==[0,0] for r,x in obj['intervals'].items() if r not in ('3','6'))
                calls+=1
        if progress:print('PASS retained pair',*retained,'23088 optimal histories on four endpoint choices',flush=True)
    assert calls==461760
    matching=0
    for t in C.domain():
        if C.closed(t)['status']!='matching':continue
        obj=O.history(t);answer=P.classify(obj)
        assert answer['universal'] and O.local_cost(obj)==(0,[])
        assert tuple(answer['statistics'][k] for k in ('a','b','c','e','f'))==t
        matching+=1
    assert matching==10683
    examples=O.examples();assert len(examples)==15
    return dict(optimal_history_calls=calls,matching_history_calls=matching,total_history_calls=calls+matching,stored_examples=15),encoded(examples)

def outputs(progress=True):
    result,data,certificate=proof_outputs()
    if progress:print('PASS 12 local graphs, 135378 low-cost tests, 7848 optimizer decisions and complete certificate',flush=True)
    counts,examples=verify_histories(certificate,progress);result.update(counts)
    data['results/verification.json']=encoded(result);data['examples/histories.json']=examples
    return result,data

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--write',action='store_true');p.add_argument('--proof-only',action='store_true');a=p.parse_args()
    result,data,*_=proof_outputs() if a.proof_only else outputs()
    for name,raw in data.items():
        if a.write:(ROOT/name).write_bytes(raw)
        else:assert (ROOT/name).read_bytes()==raw,name
    print(json.dumps(result,indent=2,sort_keys=True))
