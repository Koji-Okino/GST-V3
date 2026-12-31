"""No non-axis line of common zeros on H=0, using only three tests."""
import limit
from functools import lru_cache
from flint import fmpz_poly
from endpoint137 import tests

U = fmpz_poly([0,1])
W = U**2-1


def leading(f,degree,start,end):
    """Keep the leading form, clear denominators, divide by X^start Y^end.
    The coefficients in the resulting list use Y=1 and increasing powers of X.
    """
    coeff = f.to_dict()
    assert max(sum(e[4:]) for e in coeff) == degree
    m = int(f.degrees()[3])
    out = [fmpz_poly([]) for _ in range(degree-start-end+1)]
    for (h,k,a,b,i,j),c in coeff.items():
        assert h == k == 0
        if i+j == degree:
            assert i >= start and j >= end
            out[i-start] += c*U**(a+2*b)*W**(m-b)
    return m,out


def resultant(f,g):
    """Sylvester determinant with fixed degrees, including specializations."""
    d,e = len(f)-1,len(g)-1
    zero = fmpz_poly([])
    rows = [[zero]*i + a + [zero]*(k-1-i) for k,a in ((e,f),(d,g)) for i in range(k)]

    @lru_cache(None)
    def determinant(cols):
        if not cols:
            return U**0
        j = d+e-len(cols)
        return sum((-1)**k * rows[j][i] * determinant(cols[:k]+cols[k+1:])
                   for k,i in enumerate(cols) if rows[j][i])

    return determinant(tuple(range(d+e)))


def main():
    polynomials = dict(tests())
    a,p = leading(polynomials['0235'],8,4,0)
    b,q = leading(polynomials['theta0'],7,2,2)
    c,r = leading(polynomials['theta1'],8,2,2)
    assert (a,b,c) == (12,14,18)
    first,second = resultant(p,q),resultant(p,r)
    assert (first.degree(),second.degree()) == (270,350)
    g = first.gcd(second)
    g = g//g.content()
    assert g == U**15*(U**2+1)**8*(U**2-U-1)**14*(U-1)**37*(U+1)**38
    print('Degrees in the line parameter:',len(p)-1,len(q)-1,len(r)-1)
    print('Clearing exponents:',a,b,c)
    print('Resultant degrees:',first.degree(),second.degree())
    print('Exact primitive gcd of degree',g.degree(),'verified.')


if __name__ == '__main__':
    main()
