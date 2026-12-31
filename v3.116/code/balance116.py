"""Check the contact balance and nine-dimensional image from the 431 published rays."""
import limit
import csv
from pathlib import Path
from sympy import Matrix, ones, linsolve
root=Path(__file__).resolve().parents[1]/'results'
with (root/'rays.tsv').open('r',encoding='ascii') as f:
    reader=csv.reader(f,delimiter='\t')
    names=next(reader)
    V=Matrix([list(map(int,z)) for z in reader]).T
assert V.shape==(41,431)
letters='ABFHIJLNOQZPSWV'
diff=[]
for y in letters:
    rows=[V.row(j) for j,c in enumerate(names) if y==c[-1]]
    diff.extend([r-rows[0] for r in rows[1:]])
B=Matrix.vstack(*diff)
H=V[[names.index('G'+y) for y in letters[:9]],:]
assert B.shape==(26,431) and B.rank()==13 and B.col_join(H).rank()==22
print('Rows',B.rows,'rank',B.rank(),'with split sums',B.col_join(H).rank())
ids=[54,55,56,107,115,126,191,197,198,199,267,275,289]
w=ones(V.cols,1)
M=B[:,[j-1 for j in ids]]
assert M.rank()==13
extra,=linsolve((M,-B*w))
for j,e in zip(ids,extra):
    assert e>0
    w[j-1]+=e
    print('Extra',j,e)
assert (B*w).is_zero_matrix and all(t>0 for t in H*w)
print('Balanced strictly positive weights verified, split height dimension 9.')
