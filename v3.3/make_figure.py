"""Produce the exact step curve on page 1 from the distributed CSV."""
from pathlib import Path
import csv

root = Path(__file__).resolve().parent
with (root/'checkpoint_120.csv').open() as stream:
    rows = [(int(row['checkpoint'])-74, int(row['unique_inputs'])) for row in csv.DictReader(stream)
            if 74 <= int(row['checkpoint']) <= 98]
x0, last_y = rows[0]
path = [f'({x0},{last_y})']
for x, y in rows[1:]:
    if y != last_y:
        path.extend((f'({x},{last_y})', f'({x},{y})'))
    last_y = y
path.append(f'({rows[-1][0]},{last_y})')
(root/'curve.tex').write_bytes(('\\draw[sea,line width=1.25pt] '+' -- '.join(path)+';\n').encode())
