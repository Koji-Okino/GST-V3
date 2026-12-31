"""Check a rational vector (u,v',x,p,q) and compute its projected direction."""
import limit
from fractions import Fraction as Q
import sys
from forms import inputs
from reconstruct import reconstruct, Rejected, require

C = (1, -4, 3, -1, 5)
DIRECTION = (2, 3, 5, 7, 11)
OFFSET = (11, 7, -3, 2, -5)


def project(w):
    a, b = w[0]-1, w[1]+4
    z, s = (11*b-7*a)/19, (3*a-2*b)/19
    n = [t-c-z*d-s*e for t,c,d,e in zip(w,C,DIRECTION,OFFSET)]
    assert not any(n[:2])
    scale = next((x for x in n[2:] if x), None)
    if scale is None:
        return z, s, Q(0), None
    return z, s, scale, tuple(x/scale for x in n[2:])


def test(w):
    u,v,x,p,q = w
    z,s,scale,point = project(w)
    require(point is not None, 'projection center, excluded by (19)')
    print('Projected chart coordinates, before testing:', *point)
    print('z, s, tau:',z,s,scale)
    assert all(t==c+z*d+s*e+scale*r for t,c,d,e,r in
               zip(w,C,DIRECTION,OFFSET,(0,0)+point))
    D = 1+v*v
    Y = (1+u*u)*x+(1-2*u)*p-(1-2*v)*q
    l1 = Y/D
    a,b = u*p,1-v*q
    require(x*p*q*Y*a*b*(1-a)*(1-b)*(b-a), 'degenerate input in (3)')
    g,_,f,h,E = inputs(*w)
    print('f, g, h, E:', f,g,h,E)
    require(not any((f,g,h,E)), 'nonzero minor or endpoint determinant')
    i,ell = q-x-1,l1-p-1
    # The square relation of [1] holds by construction. Test its sign as
    # well to confirm that the b encoded in w is precisely the selected b.
    omega = u*u*x
    y = l1/(q*q)
    r = 1+y*(omega-2*a-2-i-ell)
    assert r == (1+y*(b-1))**2
    require((1+y*(b-1))*(omega-a)*(1-a)*q/l1>0,'wrong or zero branch sign')
    assert (a/p,(1-b)/q,x,p,1+i+x)==w
    return reconstruct((a,i,x,ell,p))


def controls():
    w=tuple(map(Q,(-1,-1,3,1,1)))
    z,s,t,r=project(w)
    assert (z,s)==(Q(47,19),Q(-12,19)) and r is not None
    assert project(tuple(map(Q,C)))[-1] is None
    for k in range(3):
        for sign in (-1,1):
            b = [0]*5
            b[k+2] = 1
            v = tuple(Q(c+3*d-5*e+sign*j) for c,d,e,j in zip(C,DIRECTION,OFFSET,b))
            assert project(v)==(3,-5,sign,tuple(b[2:]))
    print('Projection center, three coordinate directions and both scales checked.')
    try:
        test(w)
    except Rejected as ex:
        assert str(ex)=='nonzero minor or endpoint determinant'
        print('REJECT:',ex)
    else:
        raise AssertionError('example accepted')


if __name__=='__main__':
    if len(sys.argv)==1:
        controls()
    elif len(sys.argv)==6:
        try:
            w=tuple(map(Q,sys.argv[1:]))
        except (ValueError,ZeroDivisionError):
            raise SystemExit('Use rational numbers such as -3 or 2/5.')
        try:
            test(w)
        except Rejected as ex:
            print('REJECT:',ex)
    else:
        raise SystemExit("Usage: python3 -B code/point.py u v_prime x p q")
