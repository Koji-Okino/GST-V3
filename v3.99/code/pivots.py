"""Arithmetic and small exact tests for the two perturbation arguments."""
import limit
from math import comb
from sympy import Matrix, Poly, symbols


def exact_size(dim, degree):
    # Count the monomials with all exponents below s in two ways.
    s = 2*degree-1
    counts = [1]
    for _ in range(dim):
        new = [0]*(len(counts)+s-1)
        for i,c in enumerate(counts):
            for j in range(s):
                new[i+j] += c
        counts = new
    counts.append(0)
    for k,c in enumerate(counts):
        assert c == sum((-1)**r*comb(dim,r)*comb(dim-1+k-r*s,dim-1)
                        for r in range(min(k//s,dim)+1))
        assert 0 <= c <= comb(dim-1+k,dim-1)
    assert len(counts)==dim*(s-1)+2 and sum(counts)==s**dim
    print('Variables',dim,'degree',degree,'first fully marked degree',len(counts)-1,'basis bound',sum(counts))


def small_pivots():
    x,y,e = symbols('x y e')
    # Two degree-two constraints. S uses the full fourth degree.
    f=(x**2+x*y-1)**2+(y**2-2*x*y-1)**2 + e*(x**4+y**4)
    derivatives = [f.diff(v) for v in (x,y)]
    for degree in range(3,6):
        marked = [(a,degree-a) for a in range(degree+1) if max(a,degree-a)>=3]
        rows = []
        for a,b in marked:
            V = x**(a-3)*y**b*derivatives[0] if a>=3 else x**a*y**(b-3)*derivatives[1]
            P = Poly(V,x,y)
            rows.append([P.coeff_monomial(pair) for pair in marked])
        det = Poly(Matrix(rows).det(),e)
        assert det.degree()==len(marked) and det.LC()==4**len(marked)
    print('Full-degree perturbation in two variables. Pivot minors in degrees 3, 4, 5 verified.')


def determinant_size():
    # Avoid X_0^8 and all X_i^7. Check the final permissible degree.
    c=[1]*8
    for _ in range(14):
        c=[sum(c[max(0,k-6):k+1]) for k in range(len(c)+6)]
    assert len(c)==92 and c[91]==1 and sum(c)==8*7**14
    assert comb(92+14,14)==105710363656182600
    print('One monomial avoids the leading powers in degree 91. None does in degree 92.')


if __name__=='__main__':
    small_pivots()
    for dim,degree in [(16,5),(15,4)]:
        exact_size(dim,degree)
    determinant_size()
