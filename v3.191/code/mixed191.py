"""Verify the four rational identities for the closed lists of Section 4.

Treat D, M, i, c as indeterminates. In the first determinant normalize
the Z terms by Z_M and substitute i = M-D. No samples are used.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from sympy import symbols, prod, together, expand

i, c, D, M = symbols('i c D M')


def check(lhs, rhs):
    num, den = together(lhs-rhs).as_numer_denom()
    assert expand(num) == 0 and den != 0


def pair(top, index, d, f):
    j, k = top-d, top-f
    L = j+k-2*index-1

    def Z(s):
        return prod((top-index-u-c)/(top-index-u+c) for u in range(1, s+1))

    def row(u, v):
        return (k*Z(d)*(j/u-1)+j*Z(f)*(k/v-1))/(1+int(d == f))

    return row(c*L, c*L), row(c+j-index-1, c+k-index-1)


def det(top, index):
    a, b = pair(top, index, 2, 0)
    d, e = pair(top, index, 1, 1)
    return a*e-b*d


R = (-c**2+(2*D*M-2*D-4*M+5)*c-D**2-D*M+5*D-M**2+4*M-6)
check(det(M, M-D), 2*(D-2)*(2*c-1)*(M-1)*(c-D+1)*(M-D+1-c)*R
      / (c*(2*D-3)*(D+c-3)*(D+c-2)**2*(D+c-1)**2))
check(pair(2*i+1, i, 2, 1)[0],
      (i-c)*(c**2-(4*i**2-5*i+1)*c+4*i**2-2*i)/(c*(c+i)*(c+i-1)))
p, t = pair(2*i+1, i, 1, 1)
check(t-p, 4*i**2*(i-c)*(2*c-1)*(i-1)/(c*(c+i)*(2*i-1)*(c+i-1)))
Q = c**2-(4*i**2-4*i+1)*c+7*i**2-4*i
check(det(2*i+1, i), 4*i*(c-i)*(2*c-1)*(i-1)*(c-i-1)*Q
      / (c*(c+i)**2*(2*i-1)*(c+i-2)*(c+i-1)**2))
print('Section 4: four rational identities checked with symbolic indices')
