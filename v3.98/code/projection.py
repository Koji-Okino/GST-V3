"""Exact checks for Section 5, including an illustrative curve distinct from S."""
import limit
from itertools import product
from sympy import Matrix, Poly, QQ, expand, prod, resultant, sign, symbols


def signature(matrix):
    """Rational congruences, including the case of zero diagonal."""
    value = 0
    A = matrix
    while A.rows and not A.is_zero_matrix:
        n = A.rows
        i = next((i for i in range(n) if A[i,i]), None)
        if i is None:
            i,j = next((i,j) for i in range(n) for j in range(i+1,n) if A[i,j])
            E = Matrix.eye(n)
            E[i,j] = 1
            A = E*A*E.T
        A.row_swap(i,0)
        A.col_swap(i,0)
        value += sign(A[0,0])
        A = A[1:,1:] - A[1:,:1]*A[:1,1:]/A[0,0]
    return value


def traces():
    t = symbols('t')
    # One triple real root in the input product and one nonreal pair.
    tests = [(t-1)**2*(t+2), t*t+1, t-1]
    P = Poly(prod(tests),t,domain=QQ)
    Q = (P*P.diff()).sqf_part()
    assert Q.gcd(Q.diff()).degree()==0
    n = Q.degree()
    assert n == 7 and Q.count_roots() == 3
    cubic = 6*t**3+7*t**2+5
    assert expand(P.diff().as_expr()-(t-1)**2*cubic) == 0
    assert expand(cubic.diff(t)-2*t*(9*t+7)) == 0
    assert cubic.subs(t,-2)<0 and cubic.subs(t,0)>0 and cubic.subs(t,-QQ(7,9))>0
    def mul(f):
        return Matrix(n,n,lambda i,j: Poly(f*t**j,t,domain=QQ).rem(Q).nth(i))
    T = mul(t)
    powers = [T**j for j in range(2*n-1)]
    signs = list(product((-1,0,1),repeat=len(tests)))
    rows, values = [],[]
    for exps in product(range(3),repeat=len(tests)):
        M = mul(prod(f**e for f,e in zip(tests,exps)))
        tr = [(M*A).trace() for A in powers]
        values.append(signature(Matrix(n,n,lambda i,j: tr[i+j])))
        rows.append([prod(x**e for x,e in zip(v,exps)) for v in signs])
    A = Matrix(rows)
    assert A.det()!=0
    counts = dict(zip(signs,A.inv()*Matrix(values)))
    # Direct check by isolating roots of the squarefree polynomial.
    roots = Q.intervals()
    assert len(roots)==values[0] and all(m==1 for _,m in roots)
    direct = dict.fromkeys(signs,0)
    for (a,b),_ in roots:
        c = (a+b)/2
        direct[tuple(sign(f.subs(t,c)) for f in tests)] += 1
    assert counts==direct
    assert {k:v for k,v in counts.items() if v} == {(0,1,-1):1,(1,1,-1):1,(0,1,0):1}
    print('Trace forms for a repeated-root example:',n,'distinct complex roots including',
          len(roots),'real roots. All 27 sign counts agree with isolation.')


def projection():
    z,X,Y,n,q,T = symbols('z X Y n q T')
    V = Matrix([[r**j for j in range(5)] for r in range(5)])
    assert V.det()==288
    print('Interpolation at 0,1,2,3,4 has determinant',V.det())
    # Here c_j=z^j. The image of the actual GST realizations is not used.
    x = z
    bound = 1
    for j in range(2,6):
        H = Poly(resultant(x-X,z**j-Y,z),X,Y,domain=QQ)
        assert expand(H.as_expr().subs({X:x,Y:z**j}))==0
        d = H.total_degree()
        lead = sum(v*(-n)**a for (a,b),v in H.terms() if a+b==d)
        u = next(i for i in range(d+1) if lead.subs(n,i)!=0)
        equation = Poly(H.as_expr().subs({X:q-u*T,Y:T}),T)
        assert equation.degree()==d and equation.LC()==lead.subs(n,u)
        assert (d, u, equation.LC()) == (j, 1, 1)
        x += u*z**j
        assert expand(equation.as_expr().subs({q:x,T:z**j}))==0
        print('Example only. Step',j,'degree',d,'n',u,'leading coefficient',equation.LC())
        bound *= d
    print('On the example (z,z^2,z^3,z^4,z^5) the product bound is',bound)
    # Test a case where the first two directions fail.
    top = X*(X+Y)
    assert [top.subs({X:-i,Y:1}) for i in range(3)]==[0,0,2]
    print('For X(X+Y) the first admissible n is 2.')


if __name__ == '__main__':
    traces()
    projection()
