"""Symbolic identities for exclusion of a kernel pair with beta(infinity)=0.

Run with assertions enabled. This file uses exact polynomial arithmetic and
rational-function substitution. It checks the reductions to reflection.
Coprimality, allowed cancellations, the order signs, and the impossibility
of a reflected realization are hypotheses or arguments in the paper.
No sample is used as a realization.
"""
import limit
from sympy import Poly, cancel, expand, symbols


def equal(left, right=0):
    difference = cancel(left - right)
    assert difference == 0, difference


def reduction():
    # Formal factor values. The letter lam denotes lambda.
    G, K, H, I, J, L, N, O, c, lam, P, m = symbols(
        'G K H I J L N O c lam P m')
    split = H*K*N - G*J*O - lam*I*L
    # At a singleton the first cofactor equation gives HKO=GJN.
    equal(lam*I*L*O - G*J*(N**2-O**2),
          N*(H*K*O-G*J*N) - O*split)

    # In the d=0 branch take r=s=1 and u=v=c. Since HK-GJ=lam*c*P,
    # the difference of squares gives H(KP-GL)=J(KI-GP).
    product = (H*K)**2 - (G*J)**2 - lam*c*(G*H*L + I*J*K)
    equal(product, (H*K-G*J-lam*c*P)*(H*K+G*J)
          + lam*c*(H*(K*P-G*L)-J*(K*I-G*P)))

    # P is coprime to H and J by the formula for HK-GJ.
    # Exact identities make both divisibilities transparent.
    a = lam*c*P - (H*K-G*J)
    b = K*I-G*P-m*H
    e = K*P-G*L-m*J
    equal(lam*P*(c*K*O-G*L)-H*(K**2*(O-N)+lam*m*L),
          K*O*a + K*split + lam*L*b)
    equal(lam*P*(c*G*N-K*I)-J*(G**2*(O-N)-lam*m*I),
          G*N*a + G*split - lam*I*e)

    t, h, j, h0, j0, i, ell, i0, ell0, linear, const = symbols(
        't h j h0 j0 i ell i0 ell0 linear const')
    H, J = t**2+h*t+h0, t**2+j*t+j0
    G, K = t, t-1
    I, L = t**2+i*t+i0, t**2+ell*t+ell0
    P = t**2+linear*t+const
    equal(Poly(product.subs(dict(zip(symbols('G K H I J L'),
                                      (G,K,H,I,J,L)))), t).nth(5),
          2*(h-j-1-lam*c))
    equal(Poly(H*K-G*J,t).nth(2), h-j-1)
    equal(Poly(K*I-G*P,t).nth(2), i-1-linear)
    equal(Poly(K*P-G*L,t).nth(2), linear-1-ell)
    assert Poly(K*I-G*P,t).degree()==Poly(K*P-G*L,t).degree()==2
    print('Singleton identity, difference of squares and two divisibilities verified.')
    print('Degree comparisons give lambda*c=h-j-1 and i+ell=2*[t]P.')


def endpoints():
    # p=lambda*m, q=c*p. Inputs P0,P1,L0,I1 are nonzero.
    t, m, lam, c, P0, P1, L0, I1 = symbols('t m lam c P0 P1 L0 I1')
    p, q = lam*m, c*lam*m
    I0, L1 = q*P0, q*P1
    H0, J0 = -I0/m, -P0/m
    H1, J1 = -P1/m, -L1/m
    N0, O1 = p*L0, p*I1
    # Endpoint evaluations of the two equations defining m.
    equal(m*H0, -I0)
    equal(m*J0, -P0)
    equal(m*H1, -P1)
    equal(m*J1, -L1)
    equal(-H0*N0, lam*I0*L0)
    equal(-J1*O1, lam*I1*L1)
    equal(H0*L0, c*J0*N0)
    equal(I1*J1, c*H1*O1)

    # At t=1 and t=0 the linear quotients are fixed respectively by
    # -L1/H1 and I0/J0. Their slopes are both c-1 by monicity.
    quotient_H = (c-1)*(t-1) + m*q
    quotient_J = (c-1)*t - m*q
    equal(quotient_H.subs(t,1)*H1, -L1)
    equal(quotient_J.subs(t,0)*J0, I0)
    sigma = q+(1-c)/m
    O0, N1 = p*sigma*P0, p*sigma*P1
    equal(quotient_H.subs(t,0)*H0, -c*O0)
    equal(quotient_J.subs(t,1)*J1, c*N1)
    print('Both endpoint quotients and O(0)=p*sigma*P(0), N(1)=p*sigma*P(1) verified.')

    a, b, w, z = symbols('a b omega zeta')
    # GK | AIO+BLN, with omega=a^2 I0/L0^2 and zeta=(b-1)^2 L1/I1^2.
    Og, Nk = -a*b*p/w, (1-a)*(b-1)*p/z
    equal((-a*I0*Og-b*L0*N0).subs(w, a**2*I0/L0**2),0)
    equal(((1-a)*I1*O1+(1-b)*L1*Nk).subs(z,(b-1)**2*L1/I1**2),0)

    # beta W=IK-2c GN and beta Z=2c KO-GL, at G and K.
    beta0, beta1 = -I0/w, -L1/z
    equal(beta0*w, -I0)
    equal(beta1*z, -L1)
    equal(beta0*(z-1)+2*c*O0, -I0/w*(z-1-2*sigma*w))
    equal(beta1*(w-1)+2*c*N1, -L1/z*(w-1-2*sigma*z))
    equal((w-1-2*sigma*z)-(z-1-2*sigma*w), (1+2*sigma)*(w-z))
    equal((beta0*(z-1)+2*c*Og).subs(P0,-2*a*b/(z-1)),0)
    equal((beta1*(w-1)+2*c*Nk).subs(P1,2*(1-a)*(b-1)/(w-1)),0)
    print('Two GK evaluations and both beta endpoint identities verified.')


def reflection():
    a, b, w, m, t, P0, P1 = symbols('a b omega m t P0 P1')
    # With omega=zeta=w, P has the stated endpoint values.
    p0 = -2*a*b/(w-1)
    p1 = 2*(1-a)*(b-1)/(w-1)
    linear = P1-P0-1
    i, ell = linear+1+m, linear-1-m
    equal((2*a+2*b+i+ell).subs({P0:p0,P1:p1}),
          2*(a+b-1)*(w+1)/(w-1))
    equal(p1.subs(b,1-a),p0.subs(b,1-a))
    # A monic quadratic under t -> 1-t is identified by its slope
    # coefficient and its value at 1.
    q = symbols('q')
    I = t**2+i*t+q*P0
    L = t*(t-1)+ell*(t-1)+t-1+q*P1
    equal(L.subs(t,1), q*P1)
    equal(Poly(L,t).nth(1),ell)
    equal((L-I.subs(t,1-t)).subs(P1,P0),0)
    print('Symmetry factor 2*(a+b-1)*(omega+1)/(omega-1) verified.')
    print('Equal P endpoints imply L(t)=I(1-t).')


if __name__ == '__main__':
    reduction()
    endpoints()
    reflection()
