"""Exact perturbation example and integer bounds. The example is separate
from the GST realization space. Only a 7 by 7 determinant is constructed.
"""
import limit
from math import comb
from sympy import Matrix, Poly, cancel, expand, resultant, sqrt, symbols


def matrix_size(n, k):
    # Degree k+n(k-2) in n variables and one homogenizing variable.
    return comb(k+n*(k-2)+n, n)


def example():
    # Curve (a,T,X)=(-2T-4T^2,T,T^2). Only B=2 gives a constant map.
    B, Y, T, X, u = symbols('B Y T X u')
    e, r, s, w, d, v = symbols('e r s w d v')
    L = (B-2)*T + (B**2-4)*T**2
    assert Poly(L, T).nth(1) == B-2 and L.subs(B, 2) == 0

    # Eliminate a and translate X by T^2. Temporary variables keep the
    # resultant small. The first identity checks the full substitution.
    a = Y-B*T-B**2*X
    original = (X-T**2)**2 + (a+2*T+4*X)**2 + e*((X-u)**4-r)
    f = s**2 + (w-d*s)**2 + e*((s+v)**4-r)
    values = {s: X-T**2, w: Y-L, d: B**2-4, v: T**2-u}
    assert expand(f.subs(values)-original) == 0
    # The minimum before perturbation is w^2/(1+d^2).
    square = ((1+d**2)*s-d*w)**2 + w**2
    assert expand((1+d**2)*f.subs(e, 0)-square) == 0

    k = Poly(f, s).degree()
    rows = []
    for poly, count in [(f, k-1), (f.diff(s), k)]:
        for i in reversed(range(count)):
            rows.append(Poly(s**i*poly, s).all_coeffs())
            rows[-1] = [0]*(2*k-1-len(rows[-1])) + rows[-1]
    matrix = Matrix(rows)
    assert k == 4 and matrix.shape == (7, 7) and matrix_size(1, k) == 7
    R = Poly(matrix.det(method='domain-ge'), e)
    assert R == Poly(resultant(f, f.diff(s), s), e)
    assert R.degree() == 7 and R.LC() == -256*r**3
    assert R.nth(0) == R.nth(1) == 0
    assert expand(R.nth(2)-16*w**2*(1+d**2)**3) == 0
    print('Example only. Sylvester size 7, top coefficient -256*r^3, initial order 2.')

    A = R.nth(2).subs(values)
    assert expand(A.subs(Y, L)) == 0
    lead = Poly(A, T).LC()
    assert Poly(A, T).degree() == 4
    assert expand(lead-16*(B**2-4)**2*(1+(B**2-4)**2)**3) == 0
    assert lead.subs(B, 2) == lead.subs(B, -2) == 0
    assert L.subs(B, -2) == -4*T  # Extra root of the necessary test.
    print('Graph identity verified. Bad base 2 passes the leading test. Base -2 is extraneous.')

    # For every fixed real Y set T=1/h. As h decreases to zero, solve
    # L(B,T)=Y with B=2+h^2*z. The indicated branch tends to z=Y/4.
    h, z = symbols('h z')
    shifted = {B: 2+h**2*z, T: 1/h}
    z0 = 2*Y/(4+h+sqrt((4+h)**2+4*h**2*Y))
    assert cancel(L.subs(shifted)-((4+h)*z+h**2*z**2)) == 0
    assert cancel((4+h)*z0+h**2*z0**2-Y) == 0
    assert z0.subs(h, 0) == Y/4
    scaled = Poly(cancel(h**4*A.subs(shifted)), h)
    assert scaled.nth(0) == lead.subs(B, 2) == 0
    print('The exact branch tends to B=2 for every fixed real Y.')


def bounds():
    m = matrix_size(14, 8)
    assert m == comb(106, 14) == 105710363656182600
    # After retaining T, each equation has norm below 2^26. Bound
    # the perturbed sum of squares, its derivatives, and M! by M^M.
    norm = 32*2**52 + 14*2**8 + 1
    assert 8*norm < 2**61 and m < 2**57
    assert (61+57)*m < 128*m < 2**64
    assert 8*m == 845682909249460800 < 2**60
    # Four distinct xi values separate the four coordinates.
    assert Matrix([[x**j for j in range(4)] for x in range(4)]).det() == 12
    assert 7**15 == 4747561509943
    assert 2*9**16 == 3706040377703682
    print('GST arithmetic only. M =', m, 'and 128*M < 2^64.')
    print('8*M =', 8*m, '< 2^60. 7^15 =', 7**15, 'and 2*9^16 =', 2*9**16)


if __name__ == '__main__':
    example()
    bounds()
