"""Exact evaluation of the two gates and both slopes on rational test data.

Order of arguments to select: a,b and (linear,constant) for F,H,I,J,L,N,O.
A normalized realization must be checked separately. This function tests
only the denominators and the selection rule. The examples fail (25).
"""
import limit
from fractions import Fraction as Q
from itertools import product
from math import prod


def select(values):
    a,b,f,f0,h,h0,i,i0,j,j0,ell,ell0,n,n0,o,o0=map(Q,values)
    A,B,G,K=(-a,1),(-b,1),(0,1),(-1,1)
    F,H,I,J,L,N,O=[(v,u,1) for u,v in [(f,f0),(h,h0),(i,i0),(j,j0),(ell,ell0),(n,n0),(o,o0)]]

    def at(P,t):
        return sum(c*t**k for k,c in enumerate(P))

    def derivative(t,*parts):
        return sum(sum(k*c*t**(k-1) for k,c in enumerate(P) if k)
                   *prod(at(Q0,t) for l,Q0 in enumerate(parts) if l!=j0)
                   for j0,P in enumerate(parts))

    z=(A,B,F,H,K,N)
    w=(A,B,F,G,J,O)
    w0,z1=derivative(0,*w),derivative(1,*z)
    if not w0 or not z1 or not at(I,1)*at(J,1):
        raise ValueError('A required denominator vanishes')
    y0=derivative(0,*z)-derivative(0,A,H,I,J,O)
    x1=derivative(1,*w)-derivative(1,B,H,J,L,N)
    g,q=Q(y0)/w0,Q(x1)/z1
    D=n-o
    Z=2*D-1
    conditions=(Z*at(I,1)*at(J,1)==(b-a-Z)*at(H,1)*at(O,1),
                (a-1)*at(H,a)*at(O,a)==(a-2*D)*at(J,a)*at(N,a))
    return (q if all(conditions) else g), conditions, g, q


def check():
    # Cross-check the product rule against generic polynomial expansion.
    import model
    eq=model.model()
    derivatives, gates = model.auxiliary()

    def evaluate(P):
        return sum(int(c)*prod(v**k for v,k in zip(values,powers[1:-4]))
                   for powers,c in P.items())

    for first,second in product((False,True),repeat=2):
        h0=17 if second else 18
        b=1-Q(28,3*(h0+1)) if first else 3
        values=[2,b,0,1,0,h0,0,6,0,3,0,4,0,5,0,2]
        eta,conditions,g,q=select(values)
        assert conditions==(first,second)==tuple(evaluate(p)==0 for p in gates)
        assert any(evaluate(p) for p in eq[:6])
        yg,wg,xk,zk=map(evaluate,derivatives)
        assert (g,q)==(Q(yg)/wg,Q(xk)/zk) and g!=q
        assert eta==(q if first and second else g)
        print('Synthetic gates',int(first),int(second),'select','q' if eta==q else 'g','=',eta)
    for index,bad in ((0,0),(1,1),(9,0),(7,-1)):
        test=values[:]
        test[index]=bad
        try:
            select(test)
        except ValueError:
            continue
        raise AssertionError(index)
    print('Four vanishing-denominator inputs rejected. All examples are outside the realization set.')


if __name__=='__main__':
    check()
