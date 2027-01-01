"""Regenerate the figure and coverage table from the verified evidence."""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
with (ROOT / 'horizons_161.csv').open() as f:
    rows = list(csv.DictReader(f))
points, previous = [], None
for row in rows:
    x, y = int(row['t']) - 90, int(row['prefix_bits'])
    if y != previous:
        if previous is not None:
            points.append((x, previous))
        points.append((x, y))
        previous = y
points.append((50, previous))
curve = '\\draw[sea,very thick] ' + ' -- '.join(f'({x},{y})' for x, y in points) + ';\n'
(ROOT / 'curve.tex').write_text(curve, encoding='ascii')

results = json.loads((ROOT / 'results.json').read_text())
rings = results['rings']
table = ['\\begin{center}', '\\begin{tabular}{rrrr}', '\\toprule',
         '$N$ & Initial classes & $(s,t)$ pairs & Input/time checks\\\\', '\\midrule']
for r in rings:
    table.append(f"{r['N']} & {r['classes']:,} & {r['time_pairs']:,} & {r['input_time_pairs']:,}\\\\")
totals = {key: sum(r.get(key, 0) for r in rings) for key in
          ('classes', 'time_pairs', 'input_time_pairs', 'exact_candidate_lists',
           'zero_first_coordinate_intervals', 'one_bit_short_collisions')}
table += ['\\midrule', f"Total & {totals['classes']:,} & {totals['time_pairs']:,} & {totals['input_time_pairs']:,}\\\\",
          '\\bottomrule', '\\end{tabular}', '\\end{center}']
(ROOT / 'coverage.tex').write_text('\n'.join(table) + '\n', encoding='ascii')
