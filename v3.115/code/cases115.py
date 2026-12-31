"""Regenerate every assignment and its reason for exclusion."""
import limit
from pathlib import Path
import Astationary as A
import Nstationary as N
assert set(N.flags)==set(A.flags)|{()}
assert N.planes==A.planes and N.res==A.res
rows=['case\tflag\tG\tM\tK\tN\trays\tdecision']
def write(*fields):
    assert len(fields)==8
    rows.append('\t'.join(map(str,fields)))
N.run(write)
A.run(write)
assert len(rows)==341 and len({tuple(line.split('\t')[:6]) for line in rows})==341
Path('assignments.tsv').write_bytes(('\n'.join(rows)+'\n').encode('ascii'))
print('340 distinct marked multiplicity assignments recorded, including infeasible supports.')
