"""Independent exact interpolation of the factor in equation (10)."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_poly, fmpz_mat, fmpq_mat, fmpq


def score(x, y):
    w, p = 1+x, 9+y
    # Expand the two projections directly in ascending order of powers.
    r = fmpz_poly([-360*p*p+720*p-72, 60*p*p-360*p+60, -30*p+10, 15*p-15, 0, 1])
    i = fmpz_poly([-72*p*p+720*p-360, -240*p+240, -10*p+30, -30])
    proj = r*r(4*w) + i*(p*i(4*w))
    a0, a1, a2, a3, a4, a5 = proj(fmpz_poly([-w, 1])).coeffs()
    resultant = fmpz_mat([[a5, a3, a1, 0], [0, a5, a3, a1],
                          [a4, a2, a0, 0], [0, a4, a2, a0]]).det()
    den = 8192*(p+(2*w-1)**2)**6*a5
    assert den
    return fmpq(-resultant, den)


V = fmpq_mat([[i**j for j in range(14)] for i in range(14)])
W = fmpq_mat([[i**j for j in range(7)] for i in range(7)])
data = fmpq_mat([[score(i, j) for j in range(7)] for i in range(14)])
G = V.inv()*data*W.inv().transpose()
positive = [x for x in G.entries() if x]
assert len(positive)==56 and min(positive)==10935
assert all(x.denominator==1 for x in G.entries())
assert max(i+2*j for i in range(14) for j in range(7) if G[i,j])==13
print('Nonzero coefficients, minimum, constant and sum:',
      len(positive), min(positive), G[0,0], sum(positive))
# The two sides before division have degrees at most 30 in x and 15 in y.
for x in range(31):
    for y in range(16):
        assert score(x,y)==sum(G[i,j]*x**i*y**j for i in range(14) for j in range(7))
rows = Path(__file__).resolve().parents[1]/'results'/'positive182.tsv'
saved = {(i,j):c for i,j,c in [map(int,l.split()) for l in rows.read_text('ascii').splitlines()[1:]]}
assert all(G[i,j]==saved.get((i,j),0) for i in range(14) for j in range(7))
assert len(saved)==56 and all(i+2*j<=13 and c>0 for (i,j),c in saved.items())
print("496 exact specializations and the saved certificate agree.")
