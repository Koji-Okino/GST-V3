"""Reproduce location profiles and the manuscript's finite tables."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import json,sys
from pathlib import Path
from verify import reconstruct
from progressive import prefix_bits
ROOT=Path(__file__).resolve().parent


def baseline(t):
    a=max(0,min(24,(t-76)//2)+1)
    c=min(8,(t-98)//2);b=(c+1)*(c+2)//2 if c>=0 else 0
    return (max(1,a,b)-1).bit_length()


def outputs():
    data=json.loads((ROOT/'classification.json').read_text());states,cells,_,witnesses=reconstruct()
    profiles=[]
    for row in data['cells']:
        if row['six_status']!='possible':continue
        C=frozenset(row['vertices']);times=sorted({t for t,d,f,D in witnesses[62] if D==C})
        for n in (155,156):
            for s in (62,63):
                assert all(baseline(t)==prefix_bits(n,s,t) for t in range(s,136))
        bad=[t for t in times if row['exception_read']>baseline(t)]
        profiles.append(dict(name=row['name'],cardinality=row['cardinality'],lower_bits=row['lower_bits'],
                             exception_read=row['exception_read'],witness_times_through_115=times,
                             common_penalty_times=bad))
    assert {r['name']:r['common_penalty_times'] for r in profiles if r['common_penalty_times']}=={
        'R_2,1,0':[78,79],'T_4,0':[106,107],'T_6,0':[110,111]}
    out={'location_profiles.json':json.dumps(profiles,sort_keys=True,indent=2)+'\n'}
    groups=[(2,1,['R_2,1,0','R_2,2,1','R_3,2,1']),
            (3,2,['T_1,0','T_3,2','T_4,3','T_5,4']),
            (4,2,['R_6,6,3']),
            (6,3,['T_2,0','T_3,1','T_4,2','T_5,3']),
            (15,4,[f'T_{d+4},{d}' for d in range(5)]),
            (28,5,[f'T_{d+6},{d}' for d in range(3)])]
    assert {n for _,_,ns in groups for n in ns}=={r['name'] for r in profiles}
    def latex(name):a,b=name.split('_');return '$'+a+'_{'+b+'}$'
    lines=[r'\begin{center}\small',r'\begin{tabular}{rrrl}\toprule',r'$|C|$ & Read & Count & Sole-exception locations\\\midrule']
    for size,beta,names in groups:
        lines.append(f'{size} & ${beta}\\to{beta+1}$ & {len(names)} & '+', '.join(map(latex,names))+r'\\')
    lines.extend([r'\bottomrule\end{tabular}',r'\end{center}']);out['locations.tex']='\n'.join(lines)+'\n'
    row=next(r for r in data['cells'] if r['name']=='R_2,1,0');labels=dict(zip(states,row['labels']))
    lines=[r'\begin{center}\small',r'\begin{tabular}{rlllllllll}\toprule',r'$b$ &\multicolumn{9}{l}{Labels for $(\bot,a,b)$, $a=0,\ldots,b$}\\\midrule']
    for b in range(9):lines.append(str(b)+'&'+'&'.join(str(labels[None,a,b]) for a in range(b+1))+r'\\')
    lines.extend([r'\bottomrule\end{tabular}',r'\end{center}']);out['example_table.tex']='\n'.join(lines)+'\n'
    results=json.loads((ROOT/'graph_results.json').read_text());total=sum(x['input_time_checks'] for x in results['rings'])
    candidate=sum(x['candidate_set_checks'] for x in results['rings'])
    recoveries={k:sum(x['target_checks'][k]['recoveries'] for x in results['rings']) for k in results['rings'][0]['target_checks']}
    assert len(set(recoveries.values()))==1
    m=dict(InputChecks=total,CandidateChecks=candidate,PerTargetRecoveries=next(iter(recoveries.values())),
           TotalRecoveries=sum(recoveries.values()),NegativeControls=sum(v for k,v in results['controls'].items() if k.endswith('_rejections')),
           RelabelControls=results['controls']['relabelled_table_checks'])
    out['metrics.tex']=''.join('\\newcommand{\\'+k+'}{'+f'{v:,}'+'}\n' for k,v in m.items())
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([],['--write-evidence']):raise SystemExit('Use [--write-evidence]')
    for name,value in outputs().items():
        data=value.encode()
        if sys.argv[1:]:(ROOT/name).write_bytes(data)
        else:assert (ROOT/name).read_bytes()==data,name
    print(('WROTE' if sys.argv[1:] else 'PASS'),'location profiles and manuscript tables')
