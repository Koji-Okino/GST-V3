"""Extra quadric at infinity, using the thirteen-coordinate ring of lifted.py."""
from lifted import (a, b, f, h, i, I0, j, l, L0, n, o, r, p, P, Q, la, val,
                    I, U1, U2, quads, cubics, leading, deg, x8, y8)
from sympy import Matrix, Rational

def restrict(g):
    for x in (i, l, r, p, n, o, f):
        g = g.compose(x, 0)
    return g.compose(j, -h)

def at(g):
    g = restrict(g)
    for x, k in ((a, 2), (b, 1), (h, 2), (I0, 7), (L0, 11)):
        g = g.compose(x, k)
    return g.as_expr()

def verify():
    assert [deg(g) for g in quads + cubics] == [2]*6 + [3]*11
    assert cubics[7:9] == [r*r*Q-la*L0, p*p*P+la*val(I,1)]
    assert cubics[:2] == [val(U1,0), val(U2,1)]
    d = a*b-h*(a-b)
    top = [leading(g) for g in quads + cubics]
    assert [restrict(g) for g in top] == [0,0,-d,d]+[0]*13
    assert restrict(leading(x8)) == -a-h
    assert restrict(leading(y8)) == h-b
    assert (a-b)*(-a-h) == -a*a+d
    assert (a-b)*(h-b) == b*b-d
    assert at(d) == 0
    assert [at(leading(g)) for g in (la,P,Q,val(I,1),L0)] == [4,-4,1,7,11]
    print('Quadric: all 17 leading equations and both infinity coordinates verified.')
    # X1 eliminates z with z of order at least two. Set p=s.
    coords = (a,j,f,n,o,i,l,r)
    J = Matrix([[at(g.diff(x)) for x in coords] for g in top[:8]])
    rhs = Matrix([-at(g.diff(p)) for g in top[:8]])
    assert J.det() == -896
    solution = J.inv()*rhs
    dr = solution[-1]
    assert dr == Rational(22,7)
    coeff = at(leading(val(I,1)*Q))*dr**2 + at(leading(L0*P))
    assert coeff == Rational(176,7)
    print('Minor', J.det(), 'r slope', dr, 'quadratic coefficient', coeff)
    B = ((24*16*3-4)*3-2*2)*9
    assert B == 30960
    print('Base', B, 'three times', 3*B, 'seven halves', 7*B//2,
          'nine halves', 9*B//2, 'ten times', 10*B)
if __name__ == '__main__':
    verify()
