"""At most seven values of R for fixed t,w on the constant branch."""
import limit
import sympy as sp
from rank130 import ring,z,R,t,w,P,Q,J,K,F,G,H,L,coefficients,exact

T, W, m, q = t-1, w-1, t*w-1, t*w-2


def det(A,B,C):
    a,b,c = map(coefficients, (A,B,C))
    return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))


f = exact(det(F,H,L), P*J*K*m**2*T)
g = exact(det(G,H,L), Q*J*K*m**2*W)
h = exact(H.resultant(L,'z'), m*P*Q*J**2*K**2)


def coeff(a, k):
    return ring.from_dict({(i,0,b,c):v for (i,j,b,c),v in a.terms() if j==k})


def minor(a,b,i,j):
    return coeff(a,i)*coeff(b,j)-coeff(a,j)*coeff(b,i)


def rev(a):
    return ring.from_dict({(0,8-i,k,j):c for (_,i,j,k),c in a.terms()})


def verify():
    assert [v.degrees() for v in (f,g,h)] == [(0,8,15,13),(0,8,13,15),(0,8,14,14)]
    assert (rev(f),rev(g),rev(h)) == (g,f,h)
    print('Three octics and their reversals verified.')
    # tw = 2. Compute t^k v(R,t,2/t) directly, cancelling t powers.
    def at_two(v, k):
        d = int(v.degrees()[3])
        numerator = sum(c*2**int(j)*R**int(r)*t**int(i+d-j)
                        for (_,r,i,j),c in v.terms())
        return exact(numerator, t**(d-k))
    f2 = exact(at_two(f,4), R)
    g2 = exact(at_two(g,7), R**2)
    j2 = exact(at_two(F.resultant(H,'z'),6), R**4*T**4)
    assert [v.degrees()[1:3] for v in (f2,g2,j2)] == [(5,11),(5,11),(6,16)]
    s1, s2 = f2.resultant(g2,'R'), f2.resultant(j2,'R')
    assert (s1.degrees()[2], s2.degrees()[2]) == (100,138)
    assert s1.gcd(s2).primitive()[1] == t**10*T**5*(t-2)**5
    print('At tw = 2, resultants of degrees 100 and 138 have the stated gcd of degree 20.')
    A = exact(minor(f,g,0,8), (t*w*T*W*q)**2)
    B = exact(minor(f,g,0,1), 4*t**4*T**3*q**2)
    C = exact(minor(f,g,7,8), 4*w**4*W**3*q**2)
    D = exact(minor(f,h,0,8), t*w*T**3*W*q**2)
    assert [v.degrees()[2:] for v in (A,B,C,D)] == [(13,13),(15,14),(14,15),(15,14)]
    values = [A.resultant(v,'t') for v in (B,C,D)]
    assert [v.degrees()[3] for v in values] == [318,311,304]
    print('Three resultants of degrees 318, 311 and 304 verified.')
    G0 = values[0].gcd(values[1]).gcd(values[2])
    assert G0.primitive()[1] == w**59*(w-1)**17*(w-2)**4*(w*w-3*w+1)**2
    print('Primitive gcd verified, degree', G0.degrees()[3])
    x,y = sp.symbols('t w')
    def E(s):
        return (s-2)*(s*s-3*s+1)
    def reduced(a):
        v = a%E(t)%E(w)
        return sp.Poly.from_dict({(int(i),int(j)):int(c) for (_,_,i,j),c in v.terms()},
                                 (x,y), domain=sp.QQ).as_expr()
    gb = sp.groebner([E(x),E(y)]+[reduced(v) for v in (A,B,C,D)], x, y,
                     domain=sp.QQ, order='lex')
    assert list(gb)==[1]
    print('Terminal basis over QQ verified.')


if __name__=='__main__':
    verify()
