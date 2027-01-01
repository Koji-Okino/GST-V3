"""Direct graph checks and release controls; exact default results comparison."""
import os,resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
import copy,csv,hashlib,json,sys
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations_with_replacement
import threshold
from checkpoint import base,budget,snapshot
from cells import hidden_problem,cell_signatures
from finite_model import inputs,frames
from progressive import full_bits,prefix_bits
from v30_model import start,jump
from v30_graphs import make,relabel,decode
from verify import verify_all,check_code,check_short,cells_at
from v37_certificate import verify_instance
ROOT=Path(__file__).resolve().parent
STORAGES=(30,57,58,60,61,62,63)
TIMES=tuple(sorted(set(STORAGES)|{76,78,98,108,112,114,140}))
RINGS=(108,139,153,154,155,156)

def graph_checks(n):
    cases=list(inputs(n));data=frames(n,cases,TIMES);counts=Counter()
    for s in STORAGES:
        mode='short' if n>=155 and s>=62 else 'exact'
        saved_rows=data[s][0]
        descriptors={row:snapshot(row,s) for row in set(saved_rows)}
        streams={row:threshold.encode(row,s,mode) for row in descriptors}
        for t in (t for t in TIMES if t>=s):
            final_rows,_,labels=data[t];groups=defaultdict(set)
            for a,b,h in zip(saved_rows,final_rows,labels):groups[b,h].add(a)
            maximum=0
            for (b,h),actual in groups.items():
                word,states=threshold.cell(b,h,s,t,mode)
                assert {(word,v) for v in states}=={descriptors[a] for a in actual}
                beta=(len(states)-1).bit_length();maximum=max(maximum,beta)
                length=threshold.read_bits(b,h,s,t,mode)
                assert length==beta+(1 if mode=='short' and beta==6 else 0)
                values=[threshold.symbol(n,s,v,mode) for v in states]
                assert len({v%(1<<length) for v in values})==len(states)
                if length==beta and beta:
                    assert len({v%(1<<(beta-1)) for v in values})<len(states)
                    counts['optimal_one_bit_short_collisions']+=1
                for a in actual:
                    stream=streams[a]
                    assert len(stream)==(7 if mode=='short' else full_bits(n,s))
                    assert threshold.recover(b,h,stream[:length],s,t,mode)==descriptors[a]
                    counts['checkpoint_decodings']+=1
                if mode=='exact':
                    common=prefix_bits(n,s,t)
                    assert len({v%(1<<common) for v in values})==len(states)
                    counts['common_length_cells']+=1
                if length>beta:counts['one_extra_bit_cells']+=1
                counts['cells']+=1
            assert maximum==prefix_bits(n,s,t)
            counts['time_pairs']+=1;counts['input_time_pairs']+=len(cases)
    return dict(N=n,initial_cases=len(cases),complete_family=True,**counts)

def controls():
    totals=Counter();cert=json.loads((ROOT/'obstruction62.json').read_text())
    for N in (155,156,171,203,307):
        B=budget(N,3)
        for s in range(62,78):
            def renamed(state):return (None,None if s>=76 and state[1]==0 else state[1],state[2])
            translated=[renamed(v) for v in cert['saved']]
            assert len(set(translated))==45
            for r in cert['cells']:
                t,d=r['time'],r['d'];final=tuple(r['final'])
                expected={translated[i] for i in r['vertices']}
                assert set(cell_signatures(3,B,s,t,d,final))==expected
                a,b=cert['saved'][r['vertices'][0]][1:]
                y=(d,a,b);g=(44+2*d,32+2*(a-d),32+2*(b-a))
                initial=start(N,(1,2,4,1),g)
                assert snapshot(jump(initial,s),s)==((1,2,4,1),renamed((None,a,b)))
                assert snapshot(jump(initial,t),t)==((1,2,4,1),final)
                totals['embedded_cell_checks']+=1
    for s in range(62,78):
        for y in combinations_with_replacement(range(9),3):
            d,a,b=y;initial=start(155,(1,2,4,1),(44+2*d,32+2*(a-d),32+2*(b-a)))
            word,state=snapshot(jump(initial,s),s)
            recovered=(d if state[0] is None else state[0],0 if state[1] is None else state[1],state[2])
            assert recovered==y;totals['initial_recoveries']+=1
    catalog=json.loads((ROOT/'catalog.json').read_text())
    for r in catalog+[json.loads((ROOT/'onset60.json').read_text())]:
        for s in range(54,r['storage']+2):
            saved,records=hidden_problem(3,r['cap'],s)
            assert len(saved)==r['states']
            for v,*_ in records:
                b=(len(v)-1).bit_length();assert len({r['labels'][i]%(1<<b) for i in v})==len(v)
                totals['earlier_storage_cell_checks']+=1
    for n,s,mode,gaps in [(154,63,'exact',(48,34,34)),(155,61,'exact',(46,36,38)),(156,62,'short',(48,34,38))]:
        row=jump(start(n,(1,2,4,1),gaps),s);adjacency,_,_=make(row)
        changed=decode(relabel(adjacency,3900+n))
        assert threshold.encode(row,s,mode)==threshold.encode(changed,s,mode)
        totals['relabelled_adjacency_controls']+=1
    root=f"0:{(1<<45)-1}"
    for mutation in ('missing_branch','invalid_child','changed_cell'):
        bad=copy.deepcopy(cert)
        if mutation=='missing_branch':bad['proof'][root]['branches'].pop()
        elif mutation=='invalid_child':
            branch=next(v for node in bad['proof'].values() for v in node.get('branches',[]) if v[1]!='capacity');branch[1]=root
        else:bad['cells'][0]['vertices'].pop()
        try:verify_instance(bad)
        except (AssertionError,KeyError):totals['negative_controls']+=1
        else:raise AssertionError(mutation)
    bad=copy.deepcopy(catalog[-1]);bad['labels']=[0]*bad['states']
    try:check_code(bad)
    except AssertionError:totals['negative_controls']+=1
    else:raise AssertionError('Colliding code accepted')
    bad=json.loads((ROOT/'short_reads.json').read_text());bad['labels']=bad['low_labels']
    try:check_short(bad)
    except AssertionError:totals['negative_controls']+=1
    else:raise AssertionError('Missing suffix accepted')
    for args in [(155,62,62,'exact'),(157,62,62,'short')]:
        try:threshold.domain(*args)
        except ValueError:totals['negative_controls']+=1
        else:raise AssertionError('Invalid domain accepted')
    for row in csv.DictReader((ROOT/'SOURCES.csv').open()):
        assert hashlib.sha256((ROOT/row['member']).read_bytes()).hexdigest()==row['member_sha256']
        totals['inherited_hashes']+=1
    return dict(totals)

def results():
    out=dict(evidence=verify_all(),rings=[])
    for n in RINGS:
        print('Complete initial family N =',n,flush=True)
        out['rings'].append(graph_checks(n))
    out['controls']=controls();return out

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([],['--write-evidence']):raise SystemExit('Use [--write-evidence]')
    data=(json.dumps(results(),indent=2)+'\n').encode()
    if sys.argv[1:]:(ROOT/'results.json').write_bytes(data)
    else:assert (ROOT/'results.json').read_bytes()==data
    print(('WROTE' if sys.argv[1:] else 'PASS'),'results.json')
