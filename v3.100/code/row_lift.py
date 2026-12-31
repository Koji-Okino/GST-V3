"""Exact checks for the sextic row test. No GST realization is assumed.

Delta = det(1,F,F',F^2,F^3). The row B acts by det(1,F,F',C,Y)
where C = (3/2) alpha F^2 - beta F^3. Powers are entrywise.
"""
import limit
from itertools import combinations
from sympy import Matrix, Poly, Rational, expand, symbols


def same(x, y=0):
    assert expand(x-y) == 0


def degrees():
    # Upon reversal, F^bar(s)=s^9 F(1/s) and its derivative, modulo F^bar,
    # is -s^7 F'(1/s). The first and last test columns are constant.
    s, f, d = symbols('s f d')
    same(9*s**8*f-s**7*d-9/s*(s**9*f), -s**7*d)
    n, v = 9, 19
    cdeg = 12+2*n
    assert cdeg == 3+3*n == 30
    delta = n+(n-2)+2*n+3*n
    bdeg = n+(n-2)+cdeg
    assert (delta, bdeg) == (61, 46)
    q, num = delta-(2+3*v), bdeg-2*v
    assert (q, num, num-q) == (2, 8, 6)
    assert 6+2*n == 2+v+3 and 6+3*n == 2+v+12
    print('Homogeneous degrees: Delta 61, B 46, Q 2, N 8, row 6.')


def split(singleton):
    # Independent symbols represent h, h', a nonzero-block entry c and
    # moment parameters. No division by h' or by a root difference.
    h, hp, c, b, a, r, u = symbols('h hp c beta alpha r u')
    if not singleton:
        a = c*b+h*r
    # F=ce+hU. Remove the c'/c multiple of F from F' to get h'U+hW.
    # Formal column coordinates: e, U, e*U, U^2, e*U^2, U^3, W.
    # Products with e vanish on the singleton because there U=0.
    z = int(not singleton)
    F = Matrix([c, h, 0, 0, 0, 0, 0])
    Y = Matrix([0, hp, 0, 0, 0, 0, h])
    D = Matrix([0, -c, 2*c*z, h, 0, 0, 0])
    E = Matrix([0, -c**2, 3*c**2*z, 0, 3*c*h*z, h**2, 0])
    C0 = Rational(3, 2)*a*D-b*E
    for e in (0, 1):
        t = 0 if singleton and e else u
        row = Matrix([[e, t, e*t, t**2, e*t**2, t**3, 0]])
        x = c*e+h*t
        same((row*F)[0], x)
        same((row*D)[0]*h, x**2-c*x)
        same((row*E)[0]*h, x**3-c**2*x)
        # For the converse, 3c S2 - 2 S3 = c^3 R.e modulo h^2.
        same(3*c*x**2-2*x**3-c**3*e,
             h**2*(3*c*(1-2*e)*t**2-2*h*t**3))
    # In the pair case E-(3/2)cD is a multiple of U modulo h.
    # In the singleton case D and E separately have this property.
    for i in range(7):
        if i != 1:
            same((E[i]-Rational(3, 2)*c*D[i]).subs(h, 0))
            same(C0[i].subs(h, 0))
            if singleton:
                same(D[i].subs(h, 0))
                same(E[i].subs(h, 0))
    # Check all maximal minors in the formal column space. Restoring
    # the omitted common column 1 cannot lower any guaranteed order.
    for columns, order in [((F, Y, h*D, h*E), 3+int(singleton)),
                           ((F, Y, h*C0), 2)]:
        mat = Matrix.hstack(*columns)
        orders = []
        for rows in combinations(range(7), mat.cols):
            p = Poly(mat.extract(rows, range(mat.cols)).det(method='domain-ge'), h)
            if not p.is_zero:
                orders.append(min(m[0] for m in p.monoms()))
        assert min(orders) == order
    # For V=hV0, AB carries h at a singleton. At a pair a-cb carries h.
    # Thus the two prescribed moments force h^2 | R.e, also if h is repeated.
    ab = h if singleton else 1
    same(3*ab*h*(c*b-a), 3*h**2*((c*b-a) if singleton else -r))
    print(('Singleton' if singleton else 'Pair') +
          ': all 35 Delta and 35 B minors checked. Orders at least',
          3+int(singleton), 'and 2. Converse moment congruence verified.')


def cramer():
    # Express the test column in the ordered basis 1,F,F',F^2,F^3. Unit determinant
    # coordinates separate the Cramer signs from the scalar Delta.
    a, b, V, A, B, Q = symbols('alpha beta V A B Q')
    cols = [Matrix.eye(5)[:, j] for j in range(5)]
    C = Rational(3, 2)*a*cols[3]-b*cols[4]
    delta = A*B*V**3*Q
    vals = []
    for w in cols:
        det = Matrix.hstack(*cols[:3], C, w).det()
        vals.append(det)
    assert vals == [0, 0, 0, b, Rational(3, 2)*a]
    # N=B(row)/V^2, Q=Delta/(AB V^3). Test without specializing Q.
    for val, moment in zip(vals, [0, 0, 0, b, Rational(3, 2)*a]):
        same(delta*val, V**2*Q*A*B*V*moment)
    # An explicit calculation in a chart verifies the degree cancellation
    # and Cramer identities on unrelated polynomial data.
    t = symbols('t')
    F = Matrix([t**9+t, t**8+2, t**7+t**2+3, t**6+4, 0])
    Y = F.diff(t)
    F2, F3 = [F.applyfunc(lambda x: x**j) for j in (2, 3)]
    one = Matrix.ones(5, 1)
    alpha, beta = t**12+t+1, t**3+2
    C = Rational(3, 2)*alpha*F2-beta*F3
    M = Matrix.hstack(one, F, Y, F2, F3)
    d = M.det(method='domain-ge')
    assert d != 0 and Poly(d, t).degree() <= 61
    R = Matrix([[Matrix.hstack(one, F, Y, C, w).det(method='domain-ge')
                 for w in cols]])
    assert all(x == 0 or Poly(x, t).degree() <= 46 for x in R)
    for x, y in zip(R*M, [0, 0, 0, d*beta, d*Rational(3, 2)*alpha]):
        same(x, y)
    print('Cramer signs and five pairings verified in formal and polynomial tests.')


def wedge():
    # In the rank-three quotient by 1,F choose a unit coordinate of Y
    # and normalize it to one. A row annihilating Y is a wedge Y x X.
    y, z, r, s, h = symbols('y z r s h')
    Y = Matrix([1, y, z])
    R = Matrix([-y*r-z*s, r, s])
    X = Matrix([0, s, -r])
    assert Y.dot(R) == 0 and Y.cross(X) == R
    # At a split of multiplicity m the projected derivative is z0^(m-1)Y.
    # If the desired row includes z0^(m-1), a lift vanishing to order m
    # produces the corresponding numerator V R up to a local unit.
    for m in (1, 2):
        assert ((h**(m-1)*Y).cross(h**m*X) - h**(2*m-1)*R).expand().is_zero_matrix
    print('Local wedge lifting identity verified for multiplicities 1 and 2.')


def divide_five(quadratic, numerators):
    '''Exact rational homogeneous division, coefficients in ascending t order.

    Input lengths 3 and 5 by 9. Zero high coefficients encode roots at infinity.
    Return five length-7 tuples for the sextics, or None at each failed division.
    '''
    from sympy import QQ
    t=symbols('t')
    def form(row,n):
        if len(row)!=n+1 or any(isinstance(c,float) for c in row):
            raise ValueError('Supply all coefficients as exact rationals.')
        return Poly(sum(c*t**k for k,c in enumerate(row)),t,domain=QQ)
    q=form(quadratic,2)
    if q.is_zero or len(numerators)!=5:
        raise ValueError('A nonzero quadratic and five octics are required.')
    out=[]
    for row in numerators:
        n=form(row,8)
        s,r=n.div(q)
        if not r.is_zero or s.degree()>6:
            out.append(None)
        else:
            assert s*q==n
            out.append(tuple(s.nth(i) for i in range(7)))
    return out


def division_checks():
    t=symbols('t')
    def vec(p,n):
        return tuple(Poly(p,t).nth(i) for i in range(n+1))
    sextics=[0,1,t+1,t**6,t**6+t**3-2]
    for q in (t*t+1,(t-1)**2,t-1,1):
        row=[vec(q*s,8) for s in sextics]
        assert divide_five(vec(q,2),row)==[vec(s,6) for s in sextics]
    # Ordinary affine remainders alone miss a factor at infinity.
    for q,n in (((t-1)**2,t-1),(t-1,(t-1)*t**7),(1,t**7),(1,t**8)):
        assert divide_five(vec(q,2),[vec(n,8)]*5)==[None]*5
    print('Homogeneous divisions: 20 exact and 20 rejected, including roots at infinity.')


if __name__ == '__main__':
    degrees()
    split(False)
    split(True)
    cramer()
    wedge()
    division_checks()
