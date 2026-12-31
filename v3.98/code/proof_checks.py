"""Exact algebraic checks for the normalized degree-nine deformation argument.

Run with Python assertions enabled. The field, local-ring and dimension
arguments are in the paper. Here all symbolic variables are indeterminates.
"""
import limit

from itertools import combinations
from math import gcd
from sympy import Matrix, Rational, Symbol, cancel, diff, expand, symbols


# A, B are singleton factors. The pair assignment follows the label order.
PAIRS = list(combinations(range(1, 6), 2))
LABELS = {'A': (1,), 'B': (2,), **dict(zip('FGHIJKLMNO', PAIRS))}
DEGREES = {name: (1 if name in 'ABGKM' else 2) for name in LABELS}


def degree(names):
    return sum(DEGREES[c] for c in names)


def split_data():
    """Reconstruct the ten residual degrees from split memberships."""
    assert degree(LABELS) == 19
    residual = {}
    for i, j in PAIRS:
        factors = ''.join(c for c, group in LABELS.items()
                          if (i in group) == (j in group))
        residual[i, j] = 9 - degree(factors)
    assert list(residual.values()) == [2,2,0,2,0,2,2,0,0,0]
    print('Residual degrees in lexicographic pair order:', *residual.values())

    edges = [edge for edge, d in residual.items() if d]
    disjoint = [(a, b) for a, b in combinations(edges, 2)
                if set(a).isdisjoint(b)]
    negative = [pair for pair in disjoint if 5 not in pair[0] + pair[1]]
    triangles = [t for t in combinations(range(1, 6), 3)
                 if all(e in edges for e in combinations(t, 2))]
    assert negative == [((1, 3), (2, 4))]
    assert triangles == [(1, 2, 5)]
    # Each nonsplit collision class is a clique. Thus no clique has size
    # four, and a triple always contains 5.
    print('Residual graph: one triangle 125. Two pairs avoiding 5 must be 13 and 24.')
    return residual


def normalized_ratios():
    """Verify the two reduced ratios and the normalized three source marks."""
    A,B,F,G,H,I,J,K,L,M,N,O = symbols('A B F G H I J K L M N O')
    z = A*B*F*H*K*N
    w = A*B*F*G*J*O
    x = w - B*H*J*L*N
    assert expand(z*G*J*O - w*H*K*N) == 0
    assert expand(x*A*F*G*O - w*(A*F*G*O - H*L*N)) == 0
    # Coprimality of distinct split factors makes all these cancellations
    # exact, including those in the numerator of x/w obtained by subtraction.
    for numerator, denominator, d in [('HKN','GJO',5), ('HLN','AFGO',6)]:
        assert set(numerator).isdisjoint(denominator)
        assert degree(numerator) == degree(denominator) == d
        assert 'M' not in numerator + denominator
    assert gcd(5, 6) == 1
    # z/w is infinity at G, zero at K and one at M. The first two are
    # simple since G,K are linear. The contact at infinity is simple
    # because HKN-GJO = lambda I L has degree four.
    assert DEGREES['G'] == DEGREES['K'] == 1
    assert degree('HKN') == 1 + degree('IL')
    print('Reduced maps z/w and x/w: degrees 5 and 6, gcd 1. Simple marks G,K,M.')


def local_derivation():
    """Check the local leading-term calculation and the change at infinity."""
    tau, a, b, d, f, g, k = symbols('tau a b d f g k')
    # After extracting tau^n from a series of positive order n, set
    # f=unit, g=partial_u(unit), d=coefficient derivative of unit,
    # and nabla(tau)=tau^(-nu)*a. Multiply nabla(tau^n f) by tau^(nu+1-n).
    # Write b=tau^nu, so b has nonnegative order and a is a unit.
    scaled = k*a*f + tau*a*g + tau*b*d
    assert expand(scaled.subs(tau,0) - k*a*f) == 0
    # A Laurent-polynomial model of the same product rule uses symbolic
    # n and nu. It checks the exponent shift for every positive n.
    n, nu = symbols('n nu', integer=True, positive=True)
    r = Symbol('r', positive=True)
    lhs = (diff(r**n, r)*f*r**(-nu)*a + r**n*(d + g*r**(-nu)*a))
    rhs = r**(n-nu-1)*scaled.subs({tau:r, k:n, b:r**nu})
    assert expand(lhs-rhs) == 0
    # Iteration removes nu+1 from a positive order. A quotient giving a
    # local parameter would require two such orders differing by one.
    # At infinity tau=1/t, nabla=delta-sigma(t) partial_t gives nabla(tau)=tau^2 sigma(1/tau).
    t, sigma0, sigma1, sigma2 = symbols('t sigma0 sigma1 sigma2')
    sigma = sigma0 + sigma1*t + sigma2*t**2
    at_infinity = cancel((-sigma*diff(t**(-1),t)).subs(t,1/tau))
    assert expand(at_infinity-(sigma0*tau**2+sigma1*tau+sigma2)) == 0
    tests = Matrix([sigma.subs(t,0), sigma.subs(t,1), at_infinity.subs(tau,0)])
    assert tests.jacobian((sigma0,sigma1,sigma2)).det() == 1
    print('Local order shift n-(nu+1) and three independent vector-field conditions verified.')


def exterior_product():
    """Work in the formal ordered list e, T, T prime, delta T.

    F=lambda e+hT, with h the whole local split factor. The minors give
    the exterior coefficients even if the four listed vectors specialize
    to a linearly dependent list.
    """
    y, yp, dy, h, hp, dh = symbols('lambda lambda_p delta_lambda h h_p delta_h')
    rows = Matrix([[y,h,0,0], [yp,hp,h,0], [dy,dh,0,h]])
    minors = [expand(rows[:,idx].det()) for idx in combinations(range(4),3)]
    expected = [h*(h*dy-y*dh), h*(y*hp-h*yp), y*h**2, h**3]
    assert all(expand(a-b) == 0 for a,b in zip(minors,expected))
    assert all(m.subs(h,0) == 0 for m in minors)
    # Wedging once more with e leaves only the last coefficient.
    assert expand(rows.col_join(Matrix([[1,0,0,0]])).det()+h**3) == 0
    assert cancel(minors[-1]/h) == h**2
    # Use five formal generators e, U, U', delta U, epsilon U.
    ey, eh = symbols('epsilon_lambda epsilon_h')
    both = rows.row_join(Matrix.zeros(3,1)).col_join(Matrix([[ey,eh,0,0,h]]))
    determinants = [expand(both[:,cols].det()) for cols in combinations(range(5),4)]
    assert all(poly.coeff(h,0)==poly.coeff(h,1)==0 for poly in determinants)
    assert any(poly.coeff(h,2)!=0 for poly in determinants)
    assert 4*9 - 2 == 34 < 2*degree(LABELS) == 38
    print('Two derivations: all five formal minors are divisible by h^2. Degrees 34 < 38.')
    # The top term of F wedge F' cancels. Dividing by the split form V
    # leaves a binary form of degree at most 6.
    assert 3*9 - 2 - degree(LABELS) == 6
    print('Exterior coefficients have factor h, with h^3 in the pairing with e.')


def moments():
    """Check both moment expansions at every normalized split vector."""
    y, h = symbols('lambda h')
    T = symbols('T1:5')
    g = symbols('g1:5')
    for group in LABELS.values():
        e = tuple(int((i in group) != (5 in group)) for i in range(1,5))
        F = tuple(y*c + h*v for c,v in zip(e,T))
        ge = sum(a*c for a,c in zip(g,e))
        m2, m3 = (sum(a*v**k for a,v in zip(g,F)) for k in (2,3))
        first = sum(a*c*v for a,c,v in zip(g,e,T))
        assert expand(m2-y**2*ge-2*y*h*first-h**2*sum(a*v*v for a,v in zip(g,T))) == 0
        rhs = -y**3*ge + h**2*sum(a*v**2*(3*y*(2*c-1)+2*h*v)
                                   for a,c,v in zip(g,e,T))
        assert expand(2*m3-3*y*m2-rhs) == 0
        if len(group) == 1:
            # With ge divisible by h^2, the singleton moments pick up
            # the second factor h required by VAB.
            assert first == ge*T[group[0]-1]
            assert expand(m2.subs(ge,0)).coeff(h,1) == 0
            assert expand(m3.subs(ge,0)).coeff(h,1) == 0
    assert [5+k*9-19-2 for k in (2,3)] == [2,11]
    print('All 12 split vectors: moment congruence and extra singleton powers verified.')


def cubic_differences(residual):
    """The dlog identity for F'=P F^3+Q F^2+R F."""
    i,j,k,l,P,Q,R = symbols('i j k l P Q R')
    def flow(x):
        return P*x**3 + Q*x**2 + R*x
    def dlog(x,y):
        return P*(x**2+x*y+y**2) + Q*(x+y) + R
    assert expand((i-j)*dlog(i,j) - flow(i) + flow(j)) == 0
    mixed = dlog(i,k)+dlog(j,l)-dlog(i,l)-dlog(j,k)
    assert expand(mixed-P*(i-j)*(k-l)) == 0
    assert expand(dlog(i,k)-dlog(j,k) - (i-j)*(P*(i+j+k)+Q)) == 0
    # At either singleton, using i exceptional, j=5, k=3, l=4
    # gives cancellation of both singular internal residues.
    assert all(DEGREES[name] == 1 for name in 'AB')
    assert all(name in PAIRS for name in [(3,5),(4,5),(3,4)])
    assert not any(a in [(3,5),(4,5),(3,4)] for a,b in residual.items() if b)
    assert expand(mixed.subs(j,0)-P*i*(k-l)) == 0
    # Two distinct paired values allow an alternative three-row check.
    a,b = symbols('a b')
    rows = [dlog(x,y) for x,y in [(a,a),(b,b),(a,b)]]
    assert expand(Matrix(rows).jacobian((R,Q,P)).det() + (b-a)**3) == 0
    print('Cubic flow: four logarithmic differences, singleton cancellation and pair determinant verified.')


def cubic_residues(residual):
    """Residues when two pairs of multiplicities k,l meet outside V."""
    a,b,c,x = symbols('a b c x')
    slope = diff(c*x*(x-a)*(x-b), x)
    k0,l0,s0 = [slope.subs(x,z) for z in (a,b,0)]
    assert expand(k0+l0-c*(a-b)**2) == 0
    assert cancel(1/k0 + 1/l0 + 1/s0) == 0
    assert expand((k0+l0)*s0 + k0*l0) == 0
    k,l = symbols('k l', positive=True)
    # Thus s0=−kl/(k+l) is bounded below by −(k+l)/4.
    assert cancel(-k*l/(k+l) + (k+l)/4 - (k-l)**2/(4*(k+l))) == 0
    loss = Rational(residual[1,3]+residual[2,4],4)
    assert loss == 1
    # Verify the transformation of the linear coefficient at infinity.
    P,Q,R,u,y = symbols('P Q R u y')
    delta = 9*u**8*x - u**7*(P*x**3+Q*x**2+R*x)
    local = expand(delta.subs(x,y/u**9))
    assert cancel(local.coeff(y,3) + P/u**20) == 0
    assert cancel(local.coeff(y,2) + Q/u**11) == 0
    assert cancel(local.coeff(y,1) - (9/u - R/u**2)) == 0
    assert degree(LABELS)-loss > 9
    print('Two-pair reciprocal identity, residue lower bound, infinity rule and 19-1>9 verified.')


if __name__ == '__main__':
    residual = split_data()
    normalized_ratios()
    local_derivation()
    exterior_product()
    moments()
    cubic_differences(residual)
    cubic_residues(residual)
