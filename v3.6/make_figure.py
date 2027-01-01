"""Rebuild exact figure and coverage fragments from the evidence files."""
import csv,json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
rows=list(csv.DictReader((ROOT/'three_candidate_gap.csv').open()))
old=' -- '.join('('+r['k']+','+r['old_minimum_prefix']+')' for r in rows)
new=' -- '.join('('+r['k']+','+r['new_prefix']+')' for r in rows)
(ROOT/'gap_curve.tex').write_text('\\draw[rust,very thick] '+old+';\n\\draw[sea,very thick] '+new+';\n')
rings=json.loads((ROOT/'results.json').read_text())['rings']
lines=['\\begin{center}','\\begin{tabular}{rrrr}','\\toprule',
       '$N$ & Initial classes & $(s,t)$ pairs & Input/time checks\\\\','\\midrule']
for r in rings:
 lines.append(f"{r['N']} & {r['classes']:,} & {r['time_pairs']:,} & {r['input_time_pairs']:,}\\\\")
sums={k:sum(r[k] for r in rings) for k in ('classes','time_pairs','input_time_pairs')}
lines+=['\\midrule',f"Total & {sums['classes']:,} & {sums['time_pairs']:,} & {sums['input_time_pairs']:,}\\\\",'\\bottomrule','\\end{tabular}','\\end{center}']
(ROOT/'coverage.tex').write_text('\n'.join(lines)+'\n')
