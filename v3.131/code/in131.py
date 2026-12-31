"""Three contrast quotients exclude both IN orders. All arithmetic is exact."""
import limit
from itertools import product
from math import gcd
import sympy as s

blocks = dict(zip('ABFGHIJKLMNO', '1 2 12 13 14 15 23 24 25 34 35 45'.split()))
quadratics = 'FHIJLNO'
rows = [v for v in product(range(-2, 3), repeat=5)
        if sum(v) == 0 and gcd(*v) == 1 and v > tuple(-x for x in v)]
assert len(rows) == 165


def b(j, X):
    return sum(rows[j][int(i)-1] for i in blocks[X])


def invisible(j):
    return ''.join(X for X in blocks if not b(j, X))


def degree(j):
    return 9-sum(1+(X in quadratics) for X in invisible(j))


def quotient(pole, point, top, bottom, powers, residuals, value):
    # Compare exactly the uncancelled multiplicities of the split roots
    # and of the residual factors. At the pole all rows must be visible.
    indices = top+bottom
    assert all(b(j, pole)*b(j, point) for j in indices)
    exps = {}
    for X in blocks:
        n = sum(X in invisible(j) for j in top)-sum(X in invisible(j) for j in bottom)
        if n:
            exps[X] = n*(1+(X in quadratics))
    assert exps == powers
    assert {j: degree(j)*(1 if j in top else -1) for j in indices if degree(j)} == residuals

    def ratio(j):
        return s.Rational(b(j, point), b(j, pole))

    assert s.prod(map(ratio, top))/s.prod(map(ratio, bottom)) == value
    print('Pole', pole, 'point', point, 'rows', top, '/', bottom, 'value', value)


def equal(left, right):
    assert s.cancel(left-right) == 0


def verify():
    quotient('I','G',(60,80),(3,13), {'N':2,'A':-2,'K':-1}, {60:2,13:-1}, -1)
    quotient('I','K',(60,80),(0,17), {'N':4,'A':-2,'G':-2}, {60:2,17:-2}, 1)
    quotient('N','K',(0,17),(2,12), {'G':2,'I':-4}, {17:2}, 1)
    assert invisible(60) == 'FMNO' and b(60,'A') == b(60,'G') == 1
    for word in ('AGNkIbM','AGNkbMi'):
        cut = word.upper().index('I')
        chart = word[cut+1:] + word[:cut].swapcase()
        assert 'AG' in chart or 'ag' in chart
    print('Row 60 has equal residual signs at A and G in both orders.')

    t,a,k,w,p,c = s.symbols('t a k w p c')
    # Normalize G = -1. p and c are the products in rows 17 and 60.
    r13 = t+1+w
    r17 = t*t-(1+k-w)*t+p
    r60 = t*t-(-2*a+k-1-w)*t+c
    prime17 = t*t+2*t+1/p
    q1 = t*t*r60 / ((t+a)**2*(t-k)*r13)
    q2 = t**4*r60 / ((t+a)**2*(t+1)**2*r17)
    q3 = (t-1)**2*prime17 / t**4
    # The t^(-1) coefficients vanish, and the two charts transform by -1/t.
    for q in (q1,q2,q3):
        num,den = s.fraction(q)
        assert s.degree(num-den,t) <= s.degree(den,t)-2
    equal((p*prime17-t*t*r17.subs(t,-1/t)).expand(), (2*p-1-k+w)*t)
    d = 3+2*k
    equal(q3.subs(t,-1/k)-1, k**2*((1+k)**2-d*p)/p)
    equal(1+k-2*(1+k)**2/d, (1+k)/d)
    fixed = {p:(1+k)**2/d, w:(1+k)/d}
    equal(r17.subs(t,k).subs(fixed), 1/d)
    print('Reciprocal chart fixes p17 and w. R17(K) = 1/(3+2k).')

    equal((q1.subs(t,-1)+1)*(a-1)**2*(1+k)*w,
          (a-1)**2*(1+k)*w-r60.subs(t,-1))
    cv = 2*a-k+w+(a-1)**2*(1+k)*w
    r = r60.subs(c,cv).subs(fixed)
    equal(r.subs(t,-1), (a-1)**2*(1+k)**2/d)
    equal(r.subs(t,-a), (a**2-1)*(k**2-2)/d)
    poly = k**4*(2*a*d+(1+(a-1)**2)*(1+k))-(a+k)**2*(1+k)
    equal((q2.subs(t,k).subs(c,cv).subs(fixed)-1)*(a+k)**2*(1+k), poly)
    equal(s.discriminant(poly,a), -4*k**4*(k**2-2)*(k**4-k**2+1))
    equal(k**4-k**2+1, (k**2-s.Rational(1,2))**2+s.Rational(3,4))
    # At k^2 > 2 the quadratic coefficient is nonzero.
    equal(s.expand(poly).coeff(a,2),
          (1+k)*(k**4-1))
    print('R60(A) requires k^2 > 2, making the quadratic discriminant negative.')


if __name__ == '__main__':
    verify()
