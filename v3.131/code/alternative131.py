"""Alternative exact checks: one linear system for IN, local coefficients for LN."""
import limit
import sympy as sp


def equal(f, g):
    assert sp.cancel(f-g) == 0


def signs():
    # A finite monic residual has the sign of the normalized contrast
    # times (-1) for each invisible linear mark on its right. Quadratic
    # factors are positive at every visible real mark used here.
    blocks = dict(zip('ABGIKLMN', ((1,), (2,), (1,3), (1,5), (2,4), (2,5), (3,4), (3,5))))
    def value(word, pole, row, X):
        def block(Z):
            return sum(row[i-1] for i in blocks[Z])
        def letter(Z):
            return 1 if Z in word else -1
        pos = word.upper().index(X)
        parity = sum(z.upper() in 'ABGKM' and block(z.upper()) == 0 for z in word[pos+1:])
        assert block(X)*block(pole.upper()) != 0
        return (-1)**parity*letter(X)*sp.sign(block(X)*block(pole.upper()))*(-1 if pole.isupper() else 1)

    # The order of signs in each check is the increasing finite order.
    for word, pole in [('bMagnK','I'), ('agnKBm','i')]:
        for X in 'AG':
            assert value(word,pole,(1,-1,0,0,0),X) == 1
    for row, points, expected in [
        ((0,1,-1,-1,1), 'GB', [-1,1]),
        ((1,-1,0,1,-1), 'NBMA', [1,-1,-1,1]),
        ((1,-1,1,0,-1), 'MA', [-1,1]),
        ((1,0,-1,-1,1), 'A', [-1])]:
        assert [value('GkNbMa','l',row,X) for X in points] == expected
    print('Direct signs at finite visible marks agree in all three orders.')


def in_case():
    # The unknowns are the three root sums and the two quadratic products.
    t,a,k = sp.symbols('t a k')
    r,u,v,p,b = unknowns = sp.symbols('r u v p b')
    R13, R17, R60 = t-r, t**2-u*t+p, t**2-v*t+b
    # Cross-multiply the three quotient conditions. Use t for the local
    # variable of each chart, reversing the coefficients in the last one.
    f = sp.Poly(t**2*R60-(t+a)**2*(t-k)*R13, t)
    g = sp.Poly(t**4*R60-(t+a)**2*(t+1)**2*R17, t)
    h = sp.Poly((t-1)**2*(1+u*t+p*t**2)-p*t**4, t)
    # The first quotient takes value -1 at -1. The other two take value 1.
    eqs = [f.nth(3), g.nth(5), h.nth(3),
           2*R60.subs(t,-1)-f.eval(-1), sp.cancel(k**4*h.eval(-1/k))]
    A, B = sp.linear_eq_to_matrix(eqs, unknowns)
    equal(A.det(), k**2*(2*k+3))
    sol = dict(zip(unknowns, A.inv()*B))
    equal(R60.subs(t,-a).subs(sol), (a*a-1)*(k*k-2)/(2*k+3))
    equal(R60.subs(t,-1).subs(sol), (a-1)**2*(k+1)**2/(2*k+3))
    # Thus k > 1. All coefficients of the last test in a and k-1
    # are nonnegative, and its constant coefficient is strictly positive.
    x = sp.Symbol('x')
    last = sp.cancel(g.eval(k).subs(sol)*(2*k+3)/(k+1))
    poly = sp.Poly(last.subs(k,1+x), a, x)
    assert poly.nth(0,0) == 2 and min(poly.coeffs()) > 0 and len(poly.terms()) == 17
    print('IN: invertible five-equation system. Final polynomial has',
          len(poly.terms()), 'positive terms in a and k-1.')


def ln_local():
    # Rescale to G=0 and M=1. Use monic factors in this chart.
    # R=(x-d)(x-c)^2 with N at c and K at d. Write T=(x-B)F, V=JO.
    # H,I,R,T,V denote values at 0 and Ip,Rp derivatives there.
    # H'(0)=-q, and w is the transformed root of row 11.
    H,I,R,T,V,Ip,Rp,C,q,w = sp.symbols('H I R T V Ip Rp C q w')
    # Constant and linear terms of xT+HI=2R(x-w), xV=HR+CI(x-1).
    e0, e1 = H*I+2*w*R, T-q*I+H*Ip-2*R+2*w*Rp
    f0, f1 = H*R-C*I, V+q*R-H*Rp-C*(I-Ip)
    j0 = H*V-C*T  # row 16 at x=0
    # Eliminate without introducing the residual quadratic of row 16.
    equal(I*H*f1-I*j0+f0*(T-H*(I-Ip))-H*R*e1+H*(R+Rp)*e0,
          2*H*R*(q*I+(1+w)*R))
    equal(q*e0-H*(q*I+(1+w)*R), R*(2*q*w-(1+w)*H))
    print('LN: two local coefficient identities recover H(0) and I(0).')


def ln_bounds():
    # Here 0<d<c<1, 0<w<1, q>c. The sums are q and 2c-s.
    c,d,w,q = sp.symbols('c d w q')
    # Use x=(t-G)/(M-G). In the unshifted chart G=-1 and K=-k.
    M,k,y,h = sp.symbols('M k y h')
    shift = {c: 1/(M+1), d: (1-k)/(M+1), w: (y+1)/(M+1), q: (h+2)/(M+1)}
    equal((2*(d+w)-3*(q-c)).subs(shift), (1+2*y-2*k-3*h)/(M+1))
    equal(((1-c)**2*(1-d)*(1-w)).subs(shift), M**2*(M+k)*(M-y)/(M+1)**4)
    s = q-d-w
    equal((2*c-s).subs(shift), (y-k-h+2)/(M+1))
    disc = q*(2*c-s)**2-4*d*c**2*(1+w)
    # A negative discriminant of I forces s>0.
    equal(disc, q*s**2+4*c*(c-q)*s+4*c**2*w*(1-d))
    # For q<=2c the two square bounds contradict the product at x=1.
    equal((1-q/2)*(1-c+s/2)-(1-c)*(1-(d+w)/2), s*(2*c-q)/4)
    equal((1-(d+w)/2)**2-(1-d)*(1-w), (d-w)**2/4)
    # For q>2c, H(1)<(1-c)^2. The root-sum bound gives gap>0.
    gap = 2*(d+w)-3*(q-c)
    H1 = 1-q+2*q*w/(1+w)
    equal(1-c+s/2-(1-(d+w)/2), (q-2*c)/2)
    equal(2*w-c, gap+3*(q-2*c)+2*(c-d))
    equal((1-w)*(q-2*c*(1+w)), (1+w)*((1-c)**2-H1+c*(2*w-c)))
    equal(2*(2*c-s)-3*c, gap+q-2*c)
    # Now 2c-s > 3c/2 and q > 2c(1+w). Both terms are positive.
    equal(disc, q*((2*c-s)**2-2*c**2)+2*c**2*(q-2*d*(1+w)))
    print('LN: shifted square comparisons and the two sign cases verified.')


if __name__ == '__main__':
    signs()
    in_case()
    ln_local()
    ln_bounds()
