"""Produce the overview figure's eight rows from the distributed incidence CSV."""
import csv
from pathlib import Path

root = Path(__file__).resolve().parent
with (root/'incidence_120_t98.csv').open(encoding='utf8') as handle:
    table = csv.DictReader(handle)
    words = table.fieldnames[1:]
    rows = {r['history']: r for r in table}
labels = ['one'] + [f'{gap}-{kind}' for kind in ('equal','different') for gap in range(44,89,2)]
parts = []
for y, word in enumerate(reversed(words)):
    parts.append(r'\node[anchor=east] at (-0.4,%s) {%s};' % (y+0.5,word))
    for x,label in enumerate(labels):
        weight = int(rows[label][word])
        if weight:
            parts.append(r'\fill[weight%d] (%d,%d) rectangle (%d,%d);' % (weight,x,y,x+1,y+1))
(root/'incidence_figure.tex').write_text('\n'.join(parts)+'\n', encoding='ascii')
