"""Supplementary rational row-span check of the three terminal cases in (47)."""
import limit
from flint import fmpq_poly, fmpz_mat
from prop127 import F, K, L, convert, t

def check(coeffs, exponent, expected):
    modulus = fmpq_poly(coeffs)
    h = modulus.degree()
    var = fmpq_poly([0, 1])
    basis = [(a,b,k) for a in range(7) for b in range(7-a) for k in range(h)]

    def reduced(poly):
        out = {}
        for (a,b,k),v in poly.terms():
            w = var**int(k)*v % modulus
            for i in range(h):
                key = (int(a),int(b),i)
                out[key] = out.get(key,0)+w[i]
        return {m:v for m,v in out.items() if v}

    def vector(poly, a=0, b=0):
        assert all(i+a+j+b <= 6 and k < h for i,j,k in poly)
        vals = [poly.get((i-a,j-b,k),0) for i,j,k in basis]
        den = 1
        for v in poly.values():
            den = v.q.lcm(den)
        assert all((v*den).q == 1 for v in poly.values())
        return [int(v*den) for v in vals]

    rows = []
    for form in F:
        for i in range(h):
            f = reduced(form*t**i)
            bound = 6-max(a+b for a,b,k in f)
            for a in range(bound+1):
                for b in range(bound-a+1):
                    rows.append(vector(f,a,b))
    goal = vector(reduced(convert(K*L)**exponent))
    assert len(rows) == 25*h
    assert fmpz_mat(rows).rank() == fmpz_mat(rows+[goal]).rank() == expected
    print('Factor coefficients (ascending in t)',coeffs,'rows',len(rows),'columns',len(basis),
          'equal ranks',expected,'exponent',exponent)

if __name__ == '__main__':
    check([1,-3,3],1,46)
    check([-1,-1,1],1,44)
    check([1,1],2,22)
