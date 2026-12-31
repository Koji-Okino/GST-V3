"""Optional integer checks of the full denominator in (43) at 32 pairs."""
import limit
import json
from pathlib import Path
from flint import fmpz_mat
from endpoint137 import tests, W

P = 998244353
ROOT = Path(__file__).resolve().parents[1]

def phi(x):
    return W(x)**4 * x**5 * (x*x+1) * (2*x-1)

def H(u, v):
    return (u*u-1)*v-u*u

def monomials(bound):
    return [(i,d-i) for d in range(bound+1) for i in range(d+1)]

def determinant(inputs, u, v):
    matrix = []
    for f,degree in inputs:
        terms = f.subs({'u': u, 'v': v}).to_dict()
        assert all(not any(e[:4]) for e in terms)
        coeffs = {e[4:]: c for e,c in terms.items()}
        for a,b in monomials(9-degree):
            matrix.append([coeffs.get((i-a,j-b),0) for i,j in monomials(9)])
    assert len(matrix) == len(matrix[0]) == 55
    return int(fmpz_mat(matrix).det())

def horner(t, coeffs):
    result = 0
    for c in reversed(coeffs):
        result = (result*t+c) % P
    return result

def main():
    data = json.loads((ROOT/'data'/'F139.json').read_bytes())
    assert len(data) == 323 and all(len(row) == 327 for row in data)
    inputs = [(f,max(sum(e[4:]) for e in f.to_dict())) for _,f in tests()]
    assert len(inputs) == 26
    # No negative u or v is used in the bivariate interpolation grids.
    pairs = [(u,v) for u in (-2,-5,-7,-11) for v in (-3,-4,-6,-8,-9,-10,-12,-13)]
    assert len(set(pairs)) == 32
    for u,v in pairs:
        den = phi(u)*phi(v)*(u-v)*H(u,v)*H(v,u)*(u*u-1)
        assert den % P
        quotient, rest = divmod(determinant(inputs,u,v), den)
        assert rest == 0, (u,v)
        value = horner(u,[horner(v,row) for row in data])
        assert quotient % P == value, (u,v)
        print(u,v,value)
    print('32 exact integer divisions in (43) and modular comparisons verified.')

if __name__=='__main__':
    main()
