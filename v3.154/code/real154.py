"""An independent sign certificate for all eighteen real roots of profile B."""
import limit
from functools import reduce
from itertools import combinations
import sympy as sy

s=sy.Symbol('s')
m=sy.Poly(243*s**3-918*s**2-3948*s+856,s)
nodes=(-100,-75,-67,-64,-60,-50,0,100,130,140,200,210,225,230,240,300,400,500)

def main():
    assert m.is_irreducible
    lo,hi=[sy.Rational(j,1000) for j in (6276,6277)]
    assert m.eval(lo)*m.eval(hi)<0 and m.count_roots(lo,hi)==1
    assert m.count_roots(hi,sy.oo)==0
    E=sy.QQ.algebraic_field(sy.CRootOf(m.as_expr(),2))
    A,t=sy.ring('t',E)
    a=E.unit
    b=(81*a*a-560*a-348)/808
    y=(-9*a*a+152*a-96)/404
    z=(-297*a*a+1380*a-340)/4848
    w=(18*a*a-a-212)/202
    P=12*t**3+(-13*a-2*b+8)*t**2+(3*a*a-a*b-7*a-2*b*b+2*b)*t+a*a-3*a*b-2*b*b
    Q=12*t**3+(-4*a+4*b+8)*t**2+(-a+6*b)*t+a+2*b
    I=-6*t**2+(2*a-2*b-4)*t+a-2*b
    R=3*t**2+(-a+b-1)*t+a+b
    L=-12*t**2+(7*a+2*b-8)*t+5*a+2*b
    N=-3*t**2+(a-b-2)*t+a
    K=(t-w)*(t-y)*(t-z)
    J=K+(I*R).exquo(18*(y-t))
    H=3*P*Q*K
    forms=[-(3*t+1)*I*P*J,A.zero,H-I*R*L*J,-(a+2*b)*R*Q*J,H]
    def gcd(seq):
        return reduce(lambda f,g:f.gcd(g),seq).monic()
    assert gcd(forms).is_one and max(h.degree() for h in forms)==9
    triples=[(f-g)*(g-h)*(h-f) for f,g,h in combinations(forms,3)]
    F=P*Q*I*R*L*N*J
    assert len(triples)==10 and all(triples)
    assert gcd(triples)==F.monic() and F.degree()==17
    assert 27-max(h.degree() for h in triples)==1
    assert F.gcd(F.diff(t)).is_one
    print('B: primitive nonics. The ten products have affine gcd proportional to P Q I R L N J.')
    print('The squarefree affine degree is 17. The order at infinity is one.')
    signs=''
    assert len(nodes)==18 and all(k<j for k,j in zip(nodes,nodes[1:]))
    for k in nodes:
        sign=1
        for f in (P,Q,I,R,L,N,J):
            c=f.evaluate(0,E.convert(sy.Rational(k,100)))
            p=sy.Poly.from_list(c.to_list(),s,domain=sy.QQ)
            # The three quadratic Bernstein coefficients have the same strict sign.
            left=p.eval(lo)
            middle=left+(hi-lo)*p.diff().eval(lo)/2
            assert p.degree()<=2 and left*middle>0 and left*p.eval(hi)>0
            sign*=1 if left>0 else -1
        signs+='+' if sign>0 else '-'
    assert signs=='+-'*9
    print('Root interval for a:',lo,hi)
    print('100*t:',*nodes)
    print('Signs of P Q I R L N J:',signs)
    print('Seventeen disjoint intervals and infinity give eighteen distinct real projective roots.')

if __name__=='__main__':
    main()
