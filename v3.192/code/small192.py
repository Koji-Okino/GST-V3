"""Exact rank check at the low end of the terminal list.
The polynomial-ring calculation is adapted from v3.191, code/cross191.py.
"""
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))

from math import gcd, factorial
from flint import fmpz_mat

def rational_ranks(e, m, q, h):
    n = q + h
    # Encode monomials as mixed-radix integers. Within weight n each
    # exponent of x_j is at most n//j, so products use ordinary addition.
    basis = [[] for _ in range(n + 1)]
    basis[0] = [0]
    step = {}
    stride = 1
    for j in range(2, e + 1):
        step[j] = stride
        for t in range(j, n + 1):
            basis[t].extend(x + stride for x in basis[t - j])
        stride *= n//j + 1
    index = {x: col for col, x in enumerate(basis[n])}
    assert len(index) == len(basis[n])

    def multiples(u, end):
        # E = 1 + sum x_j z^j. Apply e E (E^(u/e))' = u E' E^(u/e)
        # to get P_t = e^t t! [z^t] E^(u/e), an integral polynomial.
        polys = [{0: 1}]
        for t in range(1, end + 1):
            p = {}
            for j in range(2, min(t, e) + 1):
                c = ((u + e)*j - e*t) * e**(j - 1)
                c *= factorial(t - 1) // factorial(t - j)
                for x, v in polys[t - j].items():
                    y = x + step[j]
                    p[y] = p.get(y, 0) + c*v
            polys.append(p)
            if t <= u:
                continue
            # Remove content for these rows only, retaining P_t above.
            common = gcd(*p.values()) or 1
            for x in basis[n - t]:
                row = [0]*len(index)
                for y, v in p.items():
                    row[index[x + y]] = v // common
                yield row

    rows = list(multiples(m, min(n, m + e - 1)))
    rows.extend(multiples(q, n))  # last row is C_h(q) up to a nonzero scalar
    before = fmpz_mat(rows[:-1]).rank()
    after = fmpz_mat(rows).rank()
    assert after == before + 1, (e, m, q, h, before, after)
    return len(index), before, after



data = (here.parent / "data" / "terminal192.tsv").read_text(encoding="ascii").splitlines()
assert data[0].split()==["e","m","q","i","j","r","k"]
count=0
print("e m q h dimension before after")
for line in data[1:]:
    e,m,q,i,j,r,k=map(int,line.split())
    if q+6<=28:
        print(e,m,q,6,*rational_ranks(e,m,q,6))
        count+=1
assert count==68
print("Exact rank increases:",count)
