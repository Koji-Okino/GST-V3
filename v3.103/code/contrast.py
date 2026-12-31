"""Check two compact tests for F | AIO - BLN, with no specialization.

All divisibility certificates are polynomial identities over ZZ before any
equations are imposed. The sparse ring and notation come from model.py.
"""
import limit
import model as m


def certificates():
    A, B, F, G, H, I, J, K, L, N, O = (
        m.A, m.B, m.F, m.G, m.H, m.I, m.J, m.K, m.L, m.N, m.O)
    t, a, b, f, h, i, j, ell, n, o = (
        m.t, m.a, m.b, m.f, m.h, m.i, m.j, m.ell, m.n, m.o)
    d = n - o
    lam = h - j - 1 + d
    E = H*K*N - G*J*O - lam*I*L
    P = 2*t + j + ell + f - a - 1 - 2*o
    Q = 2*t + h + i + f - b + 2 - 2*n
    S = (j + ell - f + a + 1)*t + m.Y
    Z = (h + i - f + b)*t + m.r
    U1 = J*L + A*F*K - G*O*P
    U2 = H*I + B*F*G - K*N*Q
    U3 = J*L - A*F*K - I*S
    U4 = H*I - B*F*G - L*Z
    D = A*I*O - B*L*N
    W = -t + i + 2*b + 1 - 2*d
    V = t - ell - 2*d - 2*a
    R = J*D - A*B*F*K*N - L*O*F*W
    T = H*D + A*B*F*G*O - I*N*F*V
    # R is a multiple of O, and G*R a multiple of L, modulo the old rows.
    assert R == O*(A*I*J - B*G*N*P - L*F*W) - B*N*U1
    assert G*R == L*(-A*(lam*I**2-K*N*Z)-B*G*J*N-G*O*F*W)-A*I*E+A*K*N*U4
    # T is a multiple of N, and K*T a multiple of I, modulo the old rows.
    assert T == N*(A*K*O*Q - B*L*H - I*F*V) + A*O*U2
    assert K*T == I*(B*(-G*O*S-lam*L**2)+A*K*H*O-K*N*F*V)-B*L*E-B*G*O*U3
    # Conversely R or T vanishing implies F | D by cancellation of J or H.
    assert R.rem(F) == (J*D).rem(F)
    assert T.rem(F) == (H*D).rem(F)
    assert R.degree(t) == T.degree(t) == 5
    return R, T


def main():
    R,T = certificates()
    print('Four polynomial certificates and two congruences verified over ZZ.')
    print('Degrees in t after cancellation:', R.degree(m.t), T.degree(m.t))
    weights = [1 if x not in (m.f0,m.h0,m.i0,m.j0,m.ell0,m.n0,m.o0)
               else 2 for x in m.R.gens]
    for p in R,T:
        for k in 5,4:
            q = p.coeff_wrt(m.t,k)
            assert max(sum(a*b for a,b in zip(w,weights)) for w in q) <= 7-k
    print('Natural weights at t^5 and t^4 are at most 2 and 3 for both tests.')


def endpoint_certificates():
    A, B, F, G, H, I, J, K, L, N, O = (
        m.A, m.B, m.F, m.G, m.H, m.I, m.J, m.K, m.L, m.N, m.O)
    t, a, b, f, h, i, j, ell, n, o = (
        m.t, m.a, m.b, m.f, m.h, m.i, m.j, m.ell, m.n, m.o)
    lam = h - j - 1 + n - o
    E = H*K*N - G*J*O - lam*I*L
    P = 2*t + j + ell + f - a - 1 - 2*o
    Q = 2*t + h + i + f - b + 2 - 2*n
    U1 = J*L + A*F*K - G*O*P
    U2 = H*I + B*F*G - K*N*Q
    z, w = A*B*F*H*K*N, A*B*F*G*J*O
    x, y = w-B*H*J*L*N, z-A*H*I*J*O
    C = lam*L*Q-H**2
    T = lam*I*P+J**2
    Phi = A*I*O+B*L*N
    at = m.at
    assert G*(y-w) == A*I*(K*N*C+lam*L*U2+H*E)+G*A*B*F*E
    assert K*(x-z) == -B*L*(G*O*T+lam*I*U1+J*E)-K*A*B*F*E
    assert at(L*(y-w)+A*H*F*Phi,0) == -at(A*H*I*O*U1,0)
    assert at(I*(x-z)-B*J*F*Phi,1) == -at(B*J*L*N*U2,1)
    r, p = m.Y, m.r
    C1 = at(C.diff(t),0).compose(m.h0,r*at(Q,0))
    T1 = at(T.diff(t),1).compose(m.j0,p*at(P,1)-j-1)
    ag = lam*ell + 2*r**2 - 2*r*h
    ak = lam*(i+2) - 2*p**2 + 2*p*(j+2)
    assert C1 == at(Q,0)*ag+2*(lam*at(L,0)-r**2*at(Q,0))
    assert T1 == at(P,1)*ak+2*(lam*at(I,1)+p**2*at(P,1))
    assert at(C.coeff_wrt(t,2),0) == lam*(2*ell+at(Q,0)) - h**2 - 2*m.h0
    assert T.compose(t,t+1).coeff_wrt(t,2) == lam*(2*(i+2)+at(P,1))+(j+2)**2+2*at(J,1)
    print('Two endpoint identities, two GK tests and both new quadrics verified.')
    return ag,ak


if __name__ == '__main__':
    main()
    endpoint_certificates()
