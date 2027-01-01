"""Make the proof obligations and record membership easy to inspect in CSV."""
from pathlib import Path
import csv, io, sys
from itertools import combinations, product
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from model import BASE, I, H, GROUPS, TRIPLES, F, targets, records, probes, CELLS, NAMES
assert sys.argv[1:] in ([], ['--make-index'])

def audit(name, headings, data):
    s = io.StringIO()
    w = csv.writer(s, lineterminator='\n')
    w.writerow(headings.split())
    w.writerows(data)
    path = here / 'index' / (name+'.csv')
    if sys.argv[1:]:
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(s.getvalue().encode())
    assert path.read_bytes() == s.getvalue().encode()
    print('PASS', name, len(data), 'rows')

def ids(items):
    return ' '.join(map(str,sorted(items)))

def witnesses(q):
    return [j for j,(_,_,v) in enumerate(new) if q.isdisjoint(v)]

old, new, Q = records(True), records(), probes()
audit('cells','cell_id name size beta states',[(i,NAMES[i],len(c),(len(c)-1).bit_length(),ids(c)) for i,c in enumerate(CELLS)])
a = []
for j,row in enumerate(new):
    v = set(row[2])
    assert len(v & BASE)<=1
    a.append([j,old.index(row) if row in old else '',row[1],ids(v & BASE) or 'none',ids(v)])
assert sum(x[1]!='' for x in a)==57
audit('records','id old_id_if_identical length violations_on_B violations',a)
audit('probes','id group size witnesses_in_66 cells',[(i,next(j for j,g in enumerate(GROUPS) if i in g),len(q),ids(witnesses(q)),ids(q)) for i,q in enumerate(Q)])
d = [('catalogue',str(i)) for i in range(len(F))]
d += [('omit',str(x)) for x in (11,12,13,79,96)]
d += [('union_omit_add','61 33'),('union_omit_add','62 34')]
d += [('omit_H',str(i)) for i in H]
d += [('cross',f'{i} {j}') for g,h in combinations(GROUPS,2) for i,j in product(g,h)]
d += [('triple',ids(g)) for g in TRIPLES]
neg = list(targets())
assert len(neg)==len(d)==615
first = {}
a = []
for j,(q,(tag,key)) in enumerate(zip(neg,d)):
    assert not witnesses(q)
    a.append([j,tag,key,first.setdefault(frozenset(q),j),len(q),ids(q)])
assert len(first)==521
audit('negative','row type argument first_row_for_same_set size cells',a)
