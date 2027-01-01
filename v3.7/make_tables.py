"""Rebuild exact paper tables from the checked evidence."""
import json
from pathlib import Path
from cells import hidden_problem
ROOT=Path(__file__).resolve().parent

catalog=json.loads((ROOT/'catalog.json').read_text())
record=next(r for r in catalog if r['cap']==5 and r['storage']==56)
saved,_=hidden_problem(3,5,56)
labels=dict(zip(saved,record['labels']))
lines=[r'\begin{center}\small',r'\begin{tabular}{r|rrrrrr}',r'\toprule',
       r'$b\backslash a$ & 0 & 1 & 2 & 3 & 4 & 5\\',r'\midrule']
for b in range(6):
    lines.append(str(b)+' & '+' & '.join(str(labels[None,a,b]) if a<=b else '--' for a in range(6))+r'\\')
lines += [r'\bottomrule',r'\end{tabular}\end{center}']
(ROOT/'repair_table.tex').write_text('\n'.join(lines)+'\n')

rings=json.loads((ROOT/'results.json').read_text())['rings']
lines=[r'\begin{center}',r'\begin{tabular}{rrrr}',r'\toprule',
       r'$N$ & Initial classes & $(s,t)$ pairs & Input/time checks\\',r'\midrule']
for row in rings:
    lines.append(f"{row['N']} & {row['classes']:,} & {row['time_pairs']:,} & {row['input_time_pairs']:,}"+r'\\')
sums={k:sum(row[k] for row in rings) for k in ('classes','time_pairs','input_time_pairs')}
lines += [r'\midrule',f"Total & {sums['classes']:,} & {sums['time_pairs']:,} & {sums['input_time_pairs']:,}"+r'\\',r'\bottomrule',r'\end{tabular}\end{center}']
(ROOT/'coverage.tex').write_text('\n'.join(lines)+'\n')
print('WROTE repair_table.tex, coverage.tex')
