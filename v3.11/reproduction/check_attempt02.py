"""Direct complete-family graph checks for all 21 selected exception tables."""
import os,resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
import copy,json,sys
from collections import Counter,defaultdict
from pathlib import Path
import codec
from checkpoint import snapshot
from finite_model import inputs,frames
from progressive import prefix_bits
from v30_model import start,jump
from v30_graphs import make,relabel,decode
from v37_certificate import verify
from verify import reconstruct,check_witness
ROOT=Path(__file__).resolve().parent
TIMES=tuple(range(62,116))+(135,)


def graph_checks(n):
    cases=list(inputs(n));data=frames(n,cases,TIMES);counts=Counter()
    targets=list(codec.catalog());by_target={k:Counter() for k in targets};common=[]
    for s in (62,63):
        saved_rows=data[s][0];descriptions={row:snapshot(row,s) for row in set(saved_rows)}
        streams={k:{row:codec.encode(row,s,k) for row in descriptions} for k in targets}
        for t in (v for v in TIMES if v>=s):
            final_rows,_,histories=data[t];groups=defaultdict(set)
            for a,b,h in zip(saved_rows,final_rows,histories):groups[b,h].add(a)
            maximum_beta=0;maximum_reads={k:0 for k in targets}
            for (b,h),actual in groups.items():
                word,states=codec.cell(b,h,s,t)
                assert {(word,v) for v in states}=={descriptions[a] for a in actual}
                beta=(len(states)-1).bit_length();maximum_beta=max(maximum_beta,beta)
                for k in targets:
                    length=codec.read_bits(b,h,s,t,k)
                    values=[codec.symbol(n,s,v,k) for v in states]
                    assert len({v%(1<<length) for v in values})==len(states),(n,s,t,k)
                    if length:assert len({v%(1<<(length-1)) for v in values})<len(states),(n,s,t,k)
                    for a in actual:
                        stream=streams[k][a]
                        assert len(stream)==codec.catalog()[k][0]
                        assert codec.recover(b,h,stream[:length],s,t,k)==descriptions[a],(n,s,t,k)
                        by_target[k]['recoveries']+=1
                    by_target[k]['cell_checks']+=1
                    by_target[k]['exceptional_occurrences']+=int(length>beta)
                    maximum_reads[k]=max(maximum_reads[k],length)
                counts['candidate_set_checks']+=1
            assert maximum_beta==prefix_bits(n,s,t)
            for k in targets:
                penalty=int((k=='R_2,1,0' and t in (78,79)) or (k=='T_4,0' and t in (106,107)) or (k=='T_6,0' and t in (110,111)) or (k=='X' and t>=114))
                assert maximum_reads[k]==maximum_beta+penalty,(n,s,t,k,maximum_reads[k],maximum_beta)
            common.append(dict(storage=s,time=t,minimum_common_bits=maximum_beta,
                               penalized_targets=[k for k in targets if maximum_reads[k]>maximum_beta]))
            counts['time_pairs']+=1;counts['input_time_checks']+=len(cases)
        print('completed ring/storage',n,s,flush=True)
    return dict(N=n,initial_cases=len(cases),targets=len(targets),**counts,
                target_checks={k:dict(v) for k,v in by_target.items()},common_profiles=common)


def controls():
    counts=Counter();states,cells,_,_=reconstruct();document=json.loads((ROOT/'classification.json').read_text())
    positives=[r for r in document['cells'] if r['six_status']=='possible']
    for r in positives:
        values=r['labels'].copy();values[1]=values[0]
        try:check_witness(values,cells,r['id'],6)
        except AssertionError:counts['duplicate_label_rejections']+=1
        else:raise AssertionError('Bad witness accepted')
    r=next(r for r in document['cells'] if r['reason']=='certificate')
    p=json.loads((ROOT/r['certificate']).read_text())['proof'];p[f'0:{(1<<45)-1}']['branches'].pop()
    try:verify(45,[sorted(C) for j,C in enumerate(cells) if j!=r['id']],p)
    except AssertionError:counts['missing_branch_rejections']+=1
    else:raise AssertionError('Incomplete proof accepted')
    for args in [(154,62,62,'X'),(157,62,62,'X'),(155,61,62,'X'),(155,62,61,'X'),(155,62,62,'T_6,4')]:
        try:codec.validate(*args)
        except ValueError:counts['domain_rejections']+=1
        else:raise AssertionError('Invalid domain accepted')
    for n,s in ((155,62),(156,63)):
        row=bytes(jump(start(n,(1,2,4,1),(48,34,38)),s))
        adjacency,_,_=make(row);renamed=decode(relabel(adjacency,31100+n+s))
        for k in codec.catalog():
            assert codec.encode(row,s,k)==codec.encode(renamed,s,k)
            counts['relabelled_table_checks']+=1
    return dict(counts)


def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([],['--write-evidence']):raise SystemExit('Use [--write-evidence]')
    result=dict(times=TIMES,rings=[graph_checks(n) for n in (155,156)],controls=controls())
    data=(json.dumps(result,sort_keys=True,indent=2)+'\n').encode()
    if sys.argv[1:]:(ROOT/'graph_results.json').write_bytes(data)
    else:assert (ROOT/'graph_results.json').read_bytes()==data
    print(('WROTE' if sys.argv[1:] else 'PASS'),'graph_results.json',flush=True)

if __name__=='__main__':main()
