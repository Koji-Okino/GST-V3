"""Supplement to Theorem 1. Enclose all gap vectors in [0.999,1.001]^5.

The two endpoints of each interval are rational. Operations enclose all
combinations of arguments, even when the arguments depend on each other.
Division requires a denominator interval entirely to one side of zero.
"""
import limit
from fractions import Fraction


class Interval:
    def __init__(self, lo, hi=None):
        if isinstance(lo, Interval):
            self.lo, self.hi = lo.lo, lo.hi
        else:
            self.lo = Fraction(lo)
            self.hi = self.lo if hi is None else Fraction(hi)
        assert self.lo <= self.hi

    def __add__(self, other):
        other = Interval(other)
        return Interval(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-Interval(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        other = Interval(other)
        prods = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(prods), max(prods))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Interval(other)
        assert other.lo*other.hi > 0
        return self*Interval(1/other.hi, 1/other.lo)

    def __rtruediv__(self, other):
        return Interval(other)/self


def smaller(*args):
    return Interval(min(Interval(x).lo for x in args), min(Interval(x).hi for x in args))


def larger(*args):
    return -smaller(*(-Interval(x) for x in args))


# Every occurrence of d encloses any single gap, regardless of its index.
d = Interval(Fraction(999, 1000), Fraction(1001, 1000))


def earlier():
    # [2, (3)] followed by [1, (4)] in the notation of gaps130.py.
    tests = ((2,0,-1,0,2), (0,-1,1,2,1), (-2,-2,2,2,3), (-1,0,2,0,2),
             (-2,3,8,3,2), (4,2,-2,0,3), (4,-1,1,0,2))
    for row in tests:
        assert sum(c*d for c in row).lo > 0
    # Signed numbers of gaps from N to A, B, G, K, M in the orders of (1).
    for order, coords in [(0, (-2,-4,-1,1,-3)), (1, (-2,2,-1,1,3)), (22, (3,1,-2,-1,2))]:
        A,B,G,K,M = (c*d for c in coords)
        a,b,g,k,m = (-1/t for t in (A,B,G,K,M))
        if order == 22:
            q = g+k+m+a
            assert larger(B-G+2*K,q).lo > 0 and larger(G-K+B+M,q).lo > 0
        else:
            P = A-G+2*K+M-B
            U = 2*a+b-k-g-(0 if order else b)
            w = larger(0,2*G-3*A+3*B-2*K-3*M)*larger(0,k+m+g)
            assert larger(P,U).lo > 0 and (19-w).lo > 0 and (19-w).lo**2 > 192
    print('Earlier gap tests hold on the closed box for orders 0, 1 and 22.')


def in_orders():
    a,g,k,b = 2*d,d,d,d
    # Here a-g is one gap and G-B in order 0 is a sum of three gaps.
    assert (2*k-g).lo > 0
    low = g*larger(k-g,0)/(2*k-g)
    high = smaller(k+g,b+k-d/2)
    assert high.hi < (3*d).lo and low.hi < high.lo
    rp = larger(0,2/a-1/g+1/k)

    def f(x):
        return 16*k*(2*b-x)*(a+x-b)-a*a*g*g*rp*rp*(k+g-x)

    assert f(low).lo > 23 and f(high).lo > 17
    print('Orders 0 and 1, (8) excluded. Both endpoint values exceed 17.')


def ln_order():
    A,B,G,K,M = 3*d,d,-2*d,-d,2*d
    a,b,c,k = A-K,B-K,M-K,-K
    C,W,P = a*b*c,a+b+c-2*k,G-K+B+M
    assert (a*a*b-2*k*k*(2*a+b-2*k)).lo > 0
    assert (C-2*k*k*a).lo > 0 and (C-2*k*k*c).lo > 0
    low = 2*k*k*smaller(c*(W-c),a*(W-a))/(C-2*k*k*c)-a+P
    high = k*k*W*W/(2*(C-2*k*k*a))-a+P
    y0 = larger(G,(3*low+B+G-2*K)/2)
    y1 = larger(y0,low-K)

    def phi(y):
        assert G.hi < y.lo and y.hi < B.lo
        # M-B and K-G are single gaps, and M-G is the sum of four.
        D = B*B*(B-K)*(B-y)/d
        E = G*G*d*(y-G)/(4*d)
        return (D-E)/(B*E-G*D)

    assert high.hi < 0 and (phi(y0)-1/M).hi < 0
    assert (phi(y1)-1/K-1/M-1/A).hi < -Fraction(1,250)
    print('Order 22, (16) excluded. The left side minus the right side is below -1/250.')


if __name__ == '__main__':
    earlier()
    in_orders()
    ln_order()
