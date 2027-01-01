"""Compare paper tables with results.json; write only with --write-evidence."""
import json
import resource
import sys
from pathlib import Path
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
if not __debug__:
    raise RuntimeError('Assertions must be enabled')
if sys.argv[1:] not in ([],['--write-evidence']):
    raise SystemExit('Usage: python -B make_tables.py [--write-evidence]')
ROOT=Path(__file__).resolve().parent
r=json.loads((ROOT/'results.json').read_text())
outputs={}
for group,name in [('rings','coverage.tex'),('higher_dimensions','higher_coverage.tex')]:
    lines=[r'\begin{center}\small',r'\begin{tabular}{rrrr}',r'\toprule',
           r'$N$ & Initial cases & $(s,t)$ pairs & Input/time checks\\',r'\midrule']
    for row in r[group]:
        lines.append(f"{row['N']} & {row['initial_cases']:,} & {row['time_pairs']:,} & {row['input_time_pairs']:,}"+r'\\')
    sums={k:sum(x[k] for x in r[group]) for k in ['initial_cases','time_pairs','input_time_pairs']}
    lines += [r'\midrule',f"Total & {sums['initial_cases']:,} & {sums['time_pairs']:,} & {sums['input_time_pairs']:,}"+r'\\',r'\bottomrule',r'\end{tabular}\end{center}']
    outputs[name]=('\n'.join(lines)+'\n').encode('utf-8')
counts={
 'FullCells':sum(x['cells'] for x in r['rings']),
 'HigherCells':sum(x['cells'] for x in r['higher_dimensions']),
 'AllCells':sum(x['cells'] for x in r['rings']+r['higher_dimensions']),
 'AllChecks':sum(x['input_time_pairs'] for x in r['rings']+r['higher_dimensions']),
 'ShortCollisions':sum(x.get('one_bit_short_collisions',0) for x in r['rings']+r['higher_dimensions']),
}
outputs['metrics.tex']=''.join('\\newcommand{\\'+k+'}{'+f'{v:,}'+'}\n' for k,v in counts.items()).encode('utf-8')
for name,data in outputs.items():
    if sys.argv[1:]:
        (ROOT/name).write_bytes(data)
    else:
        assert (ROOT/name).read_bytes()==data,name
print(('WROTE' if sys.argv[1:] else 'PASS'),', '.join(outputs))
