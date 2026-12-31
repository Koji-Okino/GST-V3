"""Degree bookkeeping and exact gcd examples for GST v3.85."""
from rebuild import ROOT
from fractions import Fraction
from functools import reduce
from itertools import combinations, combinations_with_replacement
from math import prod
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions")


def same(left, right):
    assert sp.expand(left-right) == 0


def degrees():
    k,s,n,v = sp.symbols('k s n v')
    delta = k+s/2
    e = 2*n-k
    d = (n-delta)/3+k
    same(10*n-6*d-4*e,s)
    same(7*n-3*(d+e),delta)
    same(e-3*(n-d),k-s/2)
    same(4*d+3*e-(7*n-2),d-delta+2)
    same(58*(7*n-3*v)-n-96,3*(135*n-58*v-32))
    a,b = k+3*s/2-6, 2*k+5*s/2-6
    same(a-s,delta-6)
    same(b-a,k+s)
    def to_n(bound):
        return 3*bound-3*k+delta
    same(to_n(5*b-2-3*s),58*delta-30*k-96)
    same(to_n(4*b-3*s),43*delta-21*k-72)
    m = sp.Symbol('m')
    rhs = 4*b-3*m-sp.Rational(3,4)*(2*b-2*m-2*a)
    same(rhs, (5*b+3*a-3*m)/2)
    same(to_n((5*b+3*a)/2),52*delta-sp.Rational(69,2)*k-72)
    assert 4*3-6 <= 58*3-96 and 4 < 58
    for slope, offset in [(43,72),(52,72),(Fraction(310,16),0)]:
        assert slope<58 and slope*6-offset <= 58*6-96
    assert Fraction(7,3)-Fraction(135,58)==Fraction(1,174)
    assert Fraction(142,61)-Fraction(135,58)==Fraction(1,3538)
    print("Degree identities, both coefficient differences and all branch bounds verified.")
    # Degree six with one singleton: the three p's sum to 12-A.
    for total in range(13):
        cap = (10-total)//2
        if 3*cap < 12-total or 3*(7-total)>12-total:
            continue
        assert total==6 and cap==2 and 3*cap==12-total
        assert all(2*i!=3 for i in range(7))
    print("Degree six: total 6 is forced and its equal pair sums are impossible.")


def sextic_weights():
    """Exhaust the ten pair weights with total 12, fixing singleton label 0."""
    edges = list(combinations(range(5), 2))
    # A diagonal through i,j contains the singleton if 0 is outside the edge.
    # Its pair points are ij and the three pairs disjoint from ij.
    diagonals = [(int(0 not in ij), tuple(h for h,ab in enumerate(edges)
                  if ab == ij or set(ij).isdisjoint(ab))) for ij in edges]
    # At the balanced planes, label 0 is omitted and the four crossing pairs appear.
    cuts = [tuple(h for h,ab in enumerate(edges)
                  if 0 not in ab and len(set(ab) & {1,j}) == 1) for j in (2,3,4)]
    assert len(cuts) == 3 and all(len(cut) == 4 for cut in cuts)
    total = diagonal_ok = balanced_ok = 0
    for indices in combinations_with_replacement(range(10), 12):
        total += 1
        weights = [0]*10
        for i in indices:
            weights[i] += 1
        if any(offset + weights[a] + weights[b] + weights[c] + weights[d] > 6
               for offset,(a,b,c,d) in diagonals):
            continue
        diagonal_ok += 1
        if all(1 + sum(weights[h] for h in cut) <= 6 for cut in cuts):
            balanced_ok += 1
    assert (total, diagonal_ok, balanced_ok) == (293930, 93, 0)
    print("Degree six: 293930 weight vectors, 93 pass all diagonals, 0 also pass all three balanced planes.")


def gcd_tests():
    x,y = sp.symbols("X Y")
    def even(p,q):
        return 0,p*(p-q),q*(p+q),p*(p+q),q*(q-p)
    def triples(f):
        return [prod(f[i]-f[j] for i,j in combinations(t,2)) for t in combinations(range(5),3)]
    sym = [sp.Poly(z,x,y,domain=sp.QQ) for z in triples(even(x,y))]
    h = sp.Poly(x*y*(x*x-y*y),x,y,domain=sp.QQ)
    for f in sym:
        f.exquo(h)
    assert reduce(sp.Poly.gcd,sym).monic()==h
    print("Symbolic family (42) of GST v3.84: ten products and gcd verified.")
    tests=0
    def check(n,forms,expected,inf):
        nonlocal tests
        f=[sp.Poly(z,x,domain=sp.QQ) for z in forms]
        assert f[0].is_zero and max(z.degree() for z in f)==n
        assert reduce(sp.Poly.gcd,f).degree()==0
        data=triples(f)
        assert len(data)==10 and not any(t.is_zero for t in data)
        gcd=reduce(sp.Poly.gcd,data).monic()
        assert gcd==sp.Poly(expected,x,domain=sp.QQ).monic()
        assert 3*n-max(t.degree() for t in data)==inf
        v=gcd.degree()+inf
        assert 58*v<=135*n-32 and (n>6 or v<=2*n)
        tests+=1

    check(1,(0,x,2*x,3*x,1),x,0)
    for n in (2,3,4,5,6,7,8,10,13,16,61,122,183,300):
        a=n//2
        t=x**a
        for c,b in [(1,4),(0,0)]:
            check(n,(0,x**n+1+c*t,1+b*t,2*t,3*t),t,n-a)
        if n%2==0:
            check(n,even(t,1),t*(t*t-1),a)
    assert tests==37
    print("37 examples checked over QQ through n=300, including infinity and repeated roots.")
    for n in [1,4,5,6,7,10,16,30,36,61,300,3000]:
        old=(142*n-1)//61
        new=(135*n-32)//58
        if n<=6:
            new=min(new,2*n)
        print(f"n={n} old={old} new={new}")
if __name__=='__main__':
    degrees()
    sextic_weights()
    gcd_tests()
