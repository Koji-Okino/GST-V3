"""Render exact label and coverage tables; default mode compares bytes."""
import json
import resource
import sys
from pathlib import Path
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
ROOT=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError('Assertions must be enabled')
if sys.argv[1:] not in ([],['--write-evidence']):
    raise SystemExit('Use [--write-evidence]')
data=json.loads((ROOT/'one_cell.json').read_text());outputs={}
for mode in ('six','seven'):
    labels=dict(zip((tuple(v) for v in data['saved']),data[mode]['labels']))
    lines=[r'\begin{center}\small',r'\begin{tabular}{rlllllllll}\toprule',
           r'$b$ &\multicolumn{9}{l}{Integer labels for $(\bot,a,b)$, least-significant bit first}\\\midrule']
    for b in range(9):
        lines.append(str(b)+'&'+'&'.join(str(labels[None,a,b]) for a in range(b+1))+r'\\')
    lines.extend([r'\bottomrule\end{tabular}',r'\end{center}'])
    outputs[mode+'_table.tex']='\n'.join(lines)+'\n'
results=json.loads((ROOT/'results.json').read_text())
lines=[r'\begin{center}\small',r'\begin{tabular}{rrrr}\toprule',
       r'$N$ & Initial classes & Time pairs & Input/time checks\\\midrule']
for row in results['rings']:
    lines.append(f"{row['N']} & {row['initial_cases']:,} & {row['time_pairs']:,} & {row['input_time_checks']:,}"+r'\\')
lines.extend([r'\bottomrule\end{tabular}',r'\end{center}'])
outputs['coverage.tex']='\n'.join(lines)+'\n'
names={'AllInputChecks':'input_time_checks','AllCandidateChecks':'candidate_set_checks',
       'SixRecoveries':'six_recoveries','SevenRecoveries':'seven_recoveries',
       'SixExceptions':'six_exceptional_cells','SevenExceptions':'seven_exceptional_cells'}
metrics={k:sum(row[v] for row in results['rings']) for k,v in names.items()}
metrics['IntegerRecoveries']=results['controls']['integer_horizon_recoveries']
outputs['metrics.tex']=''.join('\\newcommand{\\'+k+'}{'+f'{v:,}'+'}\n' for k,v in metrics.items())
for name,text in outputs.items():
    binary=text.encode()
    if sys.argv[1:]:
        (ROOT/name).write_bytes(binary)
    else:
        assert (ROOT/name).read_bytes()==binary,name
print(('WROTE' if sys.argv[1:] else 'PASS'),', '.join(outputs))
