"""Local quotients, coefficient identities and finite checks of the cutoff argument."""
import limit
import sympy as s

x,y,z=s.symbols("x y z")
def C(m,k):
    # Extract [T^(-k)] from (T^3 + x*T + y)^(m/3) at infinity.
    w=m+k
    return s.expand(sum(s.binomial(s.Rational(m,3),i)*s.binomial(i,j)
        * x**(i-j)*y**j for i in range(w//2+1) for j in range(i+1)
        if 2*i+j==w))

for m,l,L,c in [(4,5,5,s.Rational(5,81)),(5,7,7,s.Rational(7,243))]:
    D=2*(m-1)
    H=s.Poly(s.cancel((1-z**(m+1))*(1-z**(m+2))/((1-z**2)*(1-z**3))),z)
    assert H.degree()==D and H.LC()==1 and H.eval(1)==L
    assert l+1==D and D-m<=3
    F,G=C(m,1),C(m,2)
    assert s.expand(3*C(m,3)+x*F)==0
    assert s.expand(3*C(l,3)+x*C(l,1))==0
    basis=s.groebner([F,G],y,x,domain=s.QQ,order="lex")
    rem=basis.reduce(C(l,1))[1]
    assert rem==c*x**(D//2)
    # The extra relation removes exactly the top graded piece.
    assert basis.reduce(rem*x)[1]==basis.reduce(rem*y)[1]==0
    print(f"e=3 m={m} next={l} top={D} extra={rem} lengths={L},{L-1}")
# Bounded checks of the formulas behind (54)-(57) and the index cutoff.
# In a monomial the slots correspond to variable weights 2,...,e.
from functools import lru_cache
from itertools import combinations
from math import gcd, comb


@lru_cache(None)
def coeff(e, q, k):
    """Multinomial expansion of the coefficient of T**(-k) in W**(q/e)."""
    data = {}

    def add(weight, rest, powers, factor):
        if weight > e:
            if not rest and factor:
                data[powers] = factor
            return
        for i in range(1 + rest // weight):
            add(weight+1, rest-weight*i, powers+(i,), factor)
            factor *= s.Rational(q-e*(sum(powers)+i), e*(i+1))

    add(2, q+k, (), s.Integer(1))
    return data


def check_recurrence(e, q, k):
    # At k=e the potential C_0 term has multiplier zero.
    rhs = {}
    for w in range(2, e+1):
        factor = e*(w-k)-q*(e-w)
        if not factor:
            continue
        assert k-w > 0
        for powers, val in coeff(e, q, k-w).items():
            new = list(powers)
            new[w-2] += 1
            new = tuple(new)
            rhs[new] = rhs.get(new, 0) + factor*val
    assert {p:v for p,v in rhs.items() if v} == {
        p:e*(q+k)*v for p,v in coeff(e, q, k).items()}


recurrences = derivatives = hilbert = matrices = 0
for e in range(2, 7):
    for q in range(1, 2*e):
        for k in range(e, 2*e+1):
            check_recurrence(e, q, k)
            recurrences += 1
        if gcd(e, q) != 1:
            continue
        prod = s.prod((1-z**(q+k))/(1-z**(k+1)) for k in range(1, e))
        series = s.Poly(s.cancel(prod), z)
        assert all(c >= 0 for c in series.all_coeffs())
        assert series.degree() == (e-1)*(q-1) and series.LC() == 1
        assert e*series.eval(1) == comb(q+e-1, e-1)
        hilbert += 1
        if q > e:
            for k in range(1, e):
                deriv = {p[:-1]+(p[-1]-1,): p[-1]*v
                         for p,v in coeff(e, q, k).items() if p[-1]}
                assert deriv == {p:s.Rational(q,e)*v
                                  for p,v in coeff(e, q-e, k).items()}
                derivatives += 1
    # One representative per class, all nonempty sets of classes.
    for u in range(1, e):
        for exponents in combinations(range(e+1, 2*e), u):
            matrix = s.Matrix([[s.Rational(m, m+q*e) for m in exponents]
                               for q in range(u)])
            assert matrix.det() != 0
            matrices += 1
print(f"e=2..6 recurrence={recurrences} derivative={derivatives} "
      f"Hilbert={hilbert} integration matrices={matrices}")
