"""Third cubic cut at the plane where both P and Q vanish."""
from lifted import (a,b,f,h,i,I0,j,l,L0,n,o,r,p,P,Q,la,val,I,U3,U4,E,coeff,
                    quads,cubics,leading,deg)
from sympy import Matrix, Rational, symbols, expand

# Work on n=1. The free coordinates on the plane are I0 and L0.
coords = (a,b,f,h,j,o,i,l,r,p)
origin = (0,0,0,2,-2,-1,0,0,0,0)
dx = (1,-1,0,-1,1,0,0,0,0,0)
dy = (-1,-1,1,-2,0,1,0,0,0,0)
dependent = (b,h,j,o,i,l,r,p)
x,y = symbols('x y')

def plane(g):
    for v,k in zip(coords,origin):
        g = g.compose(v,k)
    return g.compose(n,1)

def value(g):
    return plane(g).compose(I0,7).compose(L0,11).as_expr()

def diff(g,d):
    return sum(k*g.diff(v) for v,k in zip(coords,d))

def linear(g):
    return Matrix([[value(g.diff(v)) for v in dependent]])

def second(g):
    return (value(diff(diff(g,dx),dx))*x*x/2 + value(diff(diff(g,dx),dy))*x*y
            + value(diff(diff(g,dy),dy))*y*y/2)

def verify():
    tests = quads + cubics
    assert list(map(deg,tests)) == [2]*6 + [3]*11
    assert [cubics[t] for t in (2,6,4)] == [val(U3,0),coeff(E,2),val(U4,0)]
    assert cubics[7:9] == [r*r*Q-la*L0, p*p*P+la*val(I,1)]
    top = [leading(g) for g in tests]
    for g in top+[leading(P),leading(Q)]:
        assert not plane(g)
        assert not plane(diff(g,dx)) and not plane(diff(g,dy))
    assert plane(leading(la)) == 6
    print('Plane, 17 equations, P, Q and two tangent directions verified.')
    # X1 eliminates z. Since r and Q have zero constant and linear terms,
    # z has order at least six and does not affect these quadratic terms.
    rows = top[:6] + [top[8],top[12]]
    J = Matrix.vstack(*map(linear,rows))
    assert J.det() == 43008
    corr = -J.inv()*Matrix(list(map(second,rows)))
    r2,p2 = corr[-2:]
    def term(g):
        return expand(second(g)+(linear(g)*corr)[0])
    Q2,P2 = term(leading(Q)),term(leading(P))
    assert expand(r2 + Rational(33,16)*(x-y)**2) == 0
    assert expand(p2 + Rational(21,16)*(x-y)**2) == 0
    assert expand(Q2 + (237*x*x-490*x*y+237*y*y)/8) == 0
    assert expand(P2 + Rational(261,8)*(x-y)**2) == 0
    assert term(top[10]) == 22*x*y
    sixth = expand(7*r2**2*Q2 + 11*p2**2*P2)
    assert expand(sixth + Rational(693,1024)*(x-y)**4*(2217*x*x-4522*x*y+2217*y*y)) == 0
    assert sixth.coeff(x,6) and sixth.coeff(y,6)
    print('Minor',J.det(),'residual 22*x*y and coprime sextic verified.')
    B = (((24*16*3-4)*3-4)*3-12)*3
    assert B == 30924
    print('Base',B,'three times',3*B,'seven halves',7*B//2,
          'nine halves',9*B//2,'ten times',10*B)
if __name__ == '__main__':
    verify()
