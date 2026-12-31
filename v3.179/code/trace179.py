"""Test (7) for delta_3 by solving for the socle functional over Q.
This supplements the general Koszul argument. No residue formula is used.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from fractions import Fraction as Q
from functools import cache
from math import factorial, prod, gcd, lcm
from flint import fmpz_mat

@cache
def parts(w, m):
    """A monomial is a sorted tuple of variable indices."""
    if w == 0:
        return ((),)
    if w < 2 or m < 2:
        return ()
    return parts(w, m-1) + tuple(t+(m,) for t in parts(w-m, m))

def check(e, m):
    top = (e-1)*(m-1)
    inds = {t:i for i,t in enumerate(parts(top,e))}
    # Relations in the top homogeneous piece are monomial multiples of C_i(m).
    rows = []
    for i in range(1,e):
        coeff = {}
        for t in parts(m+i,e):
            falling = prod(Q(m,e)-j for j in range(len(t)))
            coeff[t] = falling/prod(factorial(t.count(l)) for l in set(t))
        den = lcm(*(v.denominator for v in coeff.values()))
        for w in parts(top-m-i,e):
            row = [0]*len(inds)
            for t,v in coeff.items():
                row[inds[tuple(sorted(w+t))]] = int(v*den)
            rows.append(row)
    A = fmpz_mat(len(rows),len(inds),[x for row in rows for x in row])
    basis, dim = A.nullspace()
    assert dim == 1 and (A*basis).is_zero()
    def value(t):
        return int(basis[inds[tuple(sorted(t))],0])
    assert any(value(t) for t in inds)
    # Delta_3 x_l = (l+2)x_{l+2} - 2 x_2 x_l - 3(e-l+1)x_3 x_{l-1}/e.
    # Obtain it by comparing coefficients in (3) at q=e, with x_1=0.
    trace = Q((e-1)*m,e) + Q(2*e-3+2*m,2) - Q(2*m,e)
    divergence = e + Q(3,2) - Q(3,e)
    nonzero = 0
    for b in parts(top-2,e):
        lhs = 0
        for i,l in enumerate(b):
            w = b[:i]+b[i+1:]
            if l+2 <= e:
                lhs += (l+2)*value(w+(l+2,))
            lhs -= 2*value(w+(2,l))
            if l >= 3:
                lhs -= Q(3*(e-l+1),e)*value(w+(3,l-1))
        assert lhs == (trace-divergence)*(-2)*value(b+(2,))
        nonzero += int(lhs != 0)
    return len(inds),len(parts(top-2,e)),nonzero

counts = []
for e in range(3,7):
    for m in range(e+1,14):
        if gcd(e,m)==1 and (e-1)*(m-1)<=36:
            counts.append(check(e,m))
            print("e m top-monomials tests nonzero",e,m,*counts[-1])
print("Socle functional unique up to scale. Pairs, monomials tested, nonzero values:",
      len(counts),sum(c[1] for c in counts),sum(c[2] for c in counts))
