"""Exact identities for the seven orders and the bounds in the NO case.
The order arguments and strict positivity hypotheses are in the text.
"""
import limit
from sympy import symbols, Rational as rat, cancel, expand


def same(left, right):
    assert cancel(left - right) == 0


def factors():
    # A = -a and B = b-1. C,D stand for the two monic quadratics N,O.
    t, A, B, F, H, I, J, L, C, D = symbols("t A B F H I J L C D")
    a, b, G, K = -A, 1+B, t, t-1
    X, Y = t-a, t-b
    FT = X*I*D - Y*L*C
    E = J*FT - X*Y*F*K*C
    same(E, X*I*J*D - Y*C*(J*L+X*F*K))
    same(G*E, X*(K*C*(H*I-Y*F*G)-I*(H*K*C-G*J*D))-Y*G*C*J*L)
    x, p, y, q, C0, D0, c, d = symbols("x p y q C0 D0 c d")
    # At zero J/F=A/p, FT=2AxD0 and bpC0=AxD0.
    m, n = A**2*x/p**2, B**2*y/q**2
    same((A/p)*(2*A*x*D0)-A*b*(A*x*D0/(b*p)), p*D0*m)
    same(m.xreplace({A:B, p:q, x:y}), n)

    # Obtain the endpoint relation again from the two leading coefficients.
    table = {I:t*K+(1-t)*x+t*q, L:t*K+(1-t)*p+t*y,
             C:t**2+c*t+C0, D:t**2+d*t+D0}
    def coeff(f, j):
        return expand(f.xreplace(table)).coeff(t, j)
    mu = coeff(FT, 4)
    same(mu, A+B+1+q+p-x-y+d-c)
    # JT-XYKC=LD(m-t) and [t^4]JT=mu.
    e = mu - coeff(X*Y*K*C+L*D*(m-t), 4)
    same(e, q+2*b+2*(d-c)-x-m)
    N, O = symbols("N O")
    U = 6+4*(N+O)
    same(e.xreplace({c:-2*(1+N), d:2*O}), q+2*B+U-x-m)
    print("Both divisibility identities, endpoint evaluation and leading coefficient checked.")


def bounds():
    A, B, P, Q, N, O = symbols("A B P Q N O")
    U = 6+4*(N+O)
    R = (1+N)**2/O**2
    x, q = (1+B)*R*P, B*Q
    same(x+x/P**2-q-2*B-U, (1+B)*R*(P+1/P)-B*(Q+2)-U)
    same(P**2*(q+2*B+U)/(1+P**2)-q, ((2*P**2-Q)*B+U*P**2)/(1+P**2))
    s, t = symbols("s t")
    same((1+s**2)*(1+t**2)-(1+s*t)**2, (s-t)**2)
    same((5*P**2-1)*(2*P-1)-(1+P**2)**2, P*(P-1)*(-P**2+9*P+2))
    same((3*N+U)*(1+B)-(3*B+U)*(1+N), (B-N)*(U-3))
    same(9*(1+N)-(11*N+6), 3-2*N)
    assert (1+rat(4,3))**2 == rat(49,9) > rat(9,2)
    cubic = -P**3+22*P**2-13*P-2
    same((11*P**2-1)*(2*P-1)-(1+P**2)**2, P*cubic)
    assert cubic.subs(P,rat(3,4)) == rat(13,64)
    # For 3/4 <= P <= 1 use -3P**2 >= -3 and 44P >= 33.
    same(cubic.diff(P), -3*P**2+44*P-13)
    assert -3+33-13 > 0
    # Put t = sqrt(3B) and complete the square in B - sqrt(3B).
    same(t**2/3-t+rat(3,4), (t-rat(3,2))**2/3)
    assert 12-rat(11,4) == rat(37,4)
    print("The two arithmetic-geometric mean tests and NO endpoint bounds checked.")

    k, z = symbols("k z")
    same(R.subs({N:1/z,O:k/z}), (1+z)**2/k**2)
    same(((1+O)**2/N**2).subs({N:1/z,O:k/z}), (z+k)**2)
    same((Q+2+4*(1+k))*(1+B)-(B*(Q+2)+U.subs(O,k*N)),
         Q+4*k+4*(1+k)*(B-N))
    assert rat(3,4)+2+4*(1+rat(5,8)) == rat(37,4)
    assert (1+rat(3,4)**2)/2 == rat(25,32) < rat(9,10)**2
    assert rat(9,10)*rat(5,8) == rat(9,16)
    assert 4*rat(8,5)**4/37 > rat(21,25)**2
    same(rat(21,25)*(1+z)**2-rat(9,16)-rat(9,10)*z,
         rat(21,25)*(z-rat(1,6))**2+rat(53,50)*z+rat(61,240))
    assert 4*rat(53,50)*rat(61,240)>1
    print("The 5/8 and 8/5 ratio test checked over the rationals.")


if __name__ == "__main__":
    factors()
    bounds()
