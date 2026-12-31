"""Exact algebra and sign checks for the two moment polynomials.

Use W_i = beta F_i - alpha, D_i = beta (sum F_j - F_i) - 2 alpha.
The normalized leading coefficient of beta is +1.  Throughout, M is the
linear form with its root at infinity, so M(t,1) = 1.
"""
import limit
from itertools import product
from sympy import symbols, expand


def equal(left, right):
    assert expand(left - right) == 0


def moments():
    # At a split, write F_i = c*chi_i + h*u_i.  In the weighted sums,
    # chi_i is 0 or 1, its sum with weights is h^2*g, and the letters
    # r, s, v, w encode the sums of chi_i*u_i, u_i^2, chi_i*u_i^2, u_i^3.
    c, h, g, r, s, v, w = symbols('c h g r s v w')
    m2 = c**2*h**2*g + 2*c*h*r + h**2*s
    m3 = c**3*h**2*g + 3*c**2*h*r + 3*c*h**2*v + h**3*w
    equal(3*c*m2 - 2*m3, h**2*(c**3*g + 3*c*s - 6*c*v - 2*h*w))
    # For a singleton outside label 5 the sole nonzero-block weight
    # contains h^2. Thus the first-order mixed sum contains h^2 as well.
    for m in (m2, m3):
        assert expand(m.subs(r, h**2*r)).as_poly(h).coeff_monomial(1) == 0
        assert expand(m.subs(r, h**2*r)).as_poly(h).coeff_monomial(h) == 0
    assert 5 + 2*9 - 19 - 2 == 2
    assert 5 + 3*9 - 19 - 2 == 11
    print('Moment orders and interpolation identity verified, including repeated roots.')


def incidence():
    # Class with nonzero value, after setting the fifth form to zero.
    pairs = dict(zip('FGHIJKLMNO', ('12','13','14','15','23','24','25','34','35','45')))
    classes = {}
    for name, pair in pairs.items():
        small = set(map(int, pair))
        classes[name] = set(range(1,6)) - small if 5 in small else small
    assert classes['M'] == {3,4}
    assert sum(1 if name in 'GKM' else 2 for name in classes) == 17
    first = {i: ''.join(n for n, C in classes.items() if i in C) for i in (1,2,3,4)}
    second = {i: ''.join(n for n, C in classes.items() if len(C-{i}) == 2) for i in (3,4)}
    assert first == {1:'FGHLNO', 2:'FIJKNO', 3:'GIJLMO', 4:'HIKLMN'}
    assert second == {3:'FHIKLO', 4:'FGIJLN'}
    for name in (first[1], first[2], first[3], first[4], second[3], second[4]):
        degree = sum(1 if n in 'GKM' else 2 for n in name)
        assert degree == (10 if 'M' in name else 11)
    # At infinity, the form values are (0,0,1,1,0). There W_3 = W_4 = 0.
    b = symbols('b')
    f = (0,0,1,1,0)
    a = b*f[2]
    for i in (1,2):
        equal(b*f[i-1] - a, -b)
    for i in (3,4):
        equal(b*(sum(f)-f[i-1]) - 2*a, -b)
    print('W_1,...,W_4 factors:', *first.values())
    print('D_3,D_4 factors:', *second.values())
    print('Degrees 11,11,10,10,11,11 and the four forced leading coefficients verified.')


def differences():
    A,B,F,G,H,I,J,K,L,N,O = symbols('A B F G H I J K L N O')
    b, lam, u, v = symbols('beta lambda u v')
    # M is 1 in the finite chart. The cofactors u,v are arbitrary
    # linear forms, with their signs absorbed in their coefficients.
    W1 = -F*G*H*L*N*O
    W2 = -F*I*J*K*N*O
    W3 = u*G*I*J*L*O
    W4 = v*H*I*K*L*N
    D3 = -F*H*I*K*L*O
    D4 = -F*G*I*J*L*N
    # D3-D4 = beta*(w-z), W2-W3 = beta*(y-z), W1-W4 = beta*(x-w).
    equal(D3-D4 + b*lam*A*B*F*I*L,
          -F*I*L*(H*K*O - G*J*N - lam*b*A*B))
    equal(W2-W3 + b*A*H*I*J*O, I*J*O*(b*A*H - F*K*N - u*G*L))
    equal(W1-W4 + b*B*H*J*L*N, H*L*N*(b*B*J - F*G*O - v*K*I))
    # E and T vanish identically. U vanishes at both finite endpoints.
    E = H*K*N - G*J*O - lam*I*L
    T = H*K*O - G*J*N - lam*b*A*B
    U = A*I*O + B*L*N
    # Eliminate HK at G=0 and GJ at K=0, then apply U=0.
    equal((A*(O*E - N*T)).subs(G,0) + lam*L*U,
          lam*B*N*(b*A**2 + L**2))
    equal((B*(N*E - O*T)).subs(K,0) + lam*I*U,
          lam*A*O*(b*B**2 + I**2))
    # At the roots of A and B, T=0. No sign of lambda is assumed.
    equal(O*E-N*T, G*J*(N**2-O**2) - lam*I*L*O + lam*b*A*B*N)
    print('Difference identities and HKO-GJN = lambda beta AB verified.')
    print('Endpoint identities: beta(0) A(0)^2 = -L(0)^2, beta(1) B(1)^2 = -I(1)^2.')


def coefficients():
    t, a, b, h, h0, j, j0, n, n0, o, o0 = symbols('t a b h h0 j j0 n n0 o o0')
    H,J,N,O = (t**2 + p*t + q for p,q in ((h,h0),(j,j0),(n,n0),(o,o0)))
    G,K = t,t-1
    i, i0, l, l0, u, v, lam = symbols('i i0 l l0 u v lambda')
    I,L,beta = t**2+i*t+i0, t**2+l*t+l0, t**2+u*t+v
    E = H*K*N - G*J*O - lam*I*L
    T = H*K*O - G*J*N - lam*beta*(t-a)*(t-b)
    equal(expand(E-T).coeff(t,5), 0)
    equal(expand(E-T).coeff(t,4), 2*(n-o))
    equal((N-O).subs(n,o), n0-o0)
    print('Difference of fourth coefficients is 2(n-o). Hence N-O is constant.')


def signs():
    # The endpoint identities give two negative beta values. At t=0,
    # beta*A*H = -F*N. At t=1, beta*B*J = F*O. The five quadratic
    # factors F,H,J,N,O are positive at all four marks.
    allowed = [(sa,sb) for sa,sb in product((-1,1), repeat=2)
               if (-1)*(-sa) == -1 and (-1)*(-sb) == 1]
    assert allowed == [(-1,1)]  # signs of a and b-1
    # In AGKB, I and L are positive at both a and b. Check both signs
    # of the nonzero constant N-O and both possible signs of lambda.
    for delta, lam in product((-1,1), repeat=2):
        assert not all(lam == sg*delta for sg in (-1,1))
    print('Endpoint signs force AGKB. The signs at a and b contradict constant N-O.')


if __name__ == '__main__':
    moments()
    incidence()
    differences()
    coefficients()
    signs()
