"""Rebuild the two integer-valued step curves from the verified 161-column timeline."""
from pathlib import Path
import csv
import json

root = Path(__file__).resolve().parent
with (root / 'timeline_161.csv').open() as f:
    rows = [row for row in csv.DictReader(f) if 76 <= int(row['s']) <= 132]
commands = []
for field, style in [('three_gap_cell','sea,thick'),('two_gap_cell','rust,thick,dashed')]:
    points = []
    previous = None
    for row in rows:
        x = int(row['s'])-76
        y = int(row[field])
        if y != previous:
            if previous is not None:
                points.append((x,previous))
            points.append((x,y))
            previous = y
    points.append((56,previous))
    path = ' -- '.join(f'({x},{y})' for x,y in points)
    commands.append(f'\\draw[{style}] {path};')
(root / 'curve.tex').write_text('\n'.join(commands)+'\n',encoding='ascii')

rings = json.loads((root / 'results.json').read_text(encoding='utf-8'))['rings']
def total(field):
    return sum(r[field] for r in rings)

coverage = (
    f"Across the six full input families, {total('classes'):,} inputs and "
    f"{total('time_pairs'):,} ring-specific time pairs give {total('input_time_pairs'):,} "
    f"input/time-pair checks. Of these, {total('late_input_time_pairs'):,} have "
    "$N\\ge109$ and $s\\ge78$. "
    f"The 120-column comparison covers {sum(r.get('exact_list_comparisons',0) for r in rings):,} "
    "exact candidate lists across the 69 checkpoints.\n"
)
(root / 'coverage.tex').write_text(coverage, encoding='ascii')
