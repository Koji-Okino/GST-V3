"""Exact tangent data on rational coordinates. The default checks the full model."""
import limit
from fractions import Fraction as Fr
from math import prod
from itertools import combinations
import model


def evaluate(p, v):
    assert all(ex[0]==0 and not any(ex[-4:]) for ex in p)
    return sum(int(c)*prod(v0**k for v0,k in zip(v,e[1:-4])) for e,c in p.items())


def direction(x8,y8):
    """Coordinates of the image in (1) and its real encoding after (39)."""
    if not y8:
        return (Fr(1),Fr(0)),Fr(1)
    s=Fr(x8)/Fr(y8)
    return (s,Fr(1)),s/(1+abs(s))


def projections(values, *, require_model=True):
    """Order: a,b, followed by (linear,constant) for F,H,I,J,L,N,O."""
    values=tuple(values)
    if any(isinstance(x,float) for x in values):
        raise TypeError('Use integers or exact rationals.')
    values=tuple(map(Fr,values))
    a,b,f,f0,h,h0,i,i0,j,j0,l,l0,n,n0,o,o0=values
    if require_model:
        from sympy import symbols, Poly, QQ
        t=symbols('t')
        parts=[t-a,t-b,t,t-1]+[t**2+p*t+r for p,r in zip(values[2::2],values[3::2])]
        parts=[Poly(p,t,domain=QQ) for p in parts]
        if not h-j-1+n-o or any(p.gcd(q).degree()>0 for p,q in combinations(parts,2)):
            raise ValueError('The open conditions fail.')
        if any(evaluate(p,values) for p in model.model()):
            raise ValueError('The 18 equations do not all hold.')
    yg,wg,xk,zk=[evaluate(p,values) for p in model.auxiliary()[0]]
    if not wg or not zk:
        raise ValueError('A finite tangent denominator vanishes.')
    x8=f-a-h-l-(n-o)
    y8=f-b-1-i-j+(n-o)
    line,real=direction(x8,y8)
    return dict(g=yg/wg,q=xk/zk,x8=x8,y8=y8,pi_M=line,encoded=real)


def test():
    from sympy import symbols, Poly, QQ
    t=symbols('t')
    v=[2,3,0,1,2,7,1,6,0,3,0,4,1,5,0,2]
    for x,y in ((2,3),(-2,3),(0,3),(2,0),(0,0)):
        # Only ambient coefficient data are being probed. Force the top coefficients.
        v[0]=v[2]-v[4]-v[10]-v[12]+v[14]-x
        v[1]=v[2]-1-v[6]-v[8]+v[12]-v[14]-y
        d=projections(v,require_model=False)
        assert (d['x8'],d['y8'])==(x,y)
        assert d['pi_M']==((Fr(x,y),1) if y else (1,0))
        assert d['encoded']==(Fr(x,abs(x)+y) if y else 1)
        A,B,G,K=t-v[0],t-v[1],t,t-1
        F,H,I,J,L,N,O=[t*t+p*t+r for p,r in zip(v[2::2],v[3::2])]
        z,w=A*B*F*H*K*N,A*B*F*G*J*O
        X,Y=[Poly(p,t,domain=QQ) for p in (w-B*H*J*L*N,z-A*H*I*J*O)]
        assert (X.nth(8),Y.nth(8))==(x,y)
        assert d['g']*w.diff(t).subs(t,0)==Y.diff().eval(0)
        assert d['q']*z.diff(t).subs(t,1)==X.diff().eval(1)
        try:
            projections(v)
        except ValueError:
            pass
        else:
            raise AssertionError('A synthetic tuple passed the full test.')
    print('5 ambient examples checked by expansion. The full model rejects all 5.')
    assert direction(2,-3)==direction(-2,3) and direction(-3,-4)==direction(3,4)
    assert direction(2,0)==direction(0,0)==((1,0),1)
    print('Negative denominators, zero slope, infinite direction and common zero checked.')
    for index,value in ((0,0),(1,1),(9,0),(13,-1-v[12])):
        w=v.copy()
        w[index]=value
        try:
            projections(w,require_model=False)
        except ValueError as e:
            assert 'denominator' in str(e)
        else:
            raise AssertionError(index)
    print('4 vanishing finite denominators rejected.')


if __name__=='__main__':
    test()
