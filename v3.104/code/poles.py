"""Verify identities used in the pole calculation, in the 13 coordinates.

Run in the same directory as lifted.py. All tests are exact polynomial
identities. The argument on branches of the normalized curve is in the text.
"""
import limit
import lifted as m


def main():
    A,B,F,G,H,I,J,K,L,N,O=m.A,m.B,m.F,m.G,m.H,m.I,m.J,m.K,m.L,m.N,m.O
    t,a,b,f,h,i,I0,j,l,L0,n,o,r,p=m.t,m.a,m.b,m.f,m.h,m.i,m.I0,m.j,m.l,m.L0,m.n,m.o,m.r,m.p
    val,deg=m.val,m.deg
    Q,P,lam=m.Q,m.P,m.la
    H0,J0,N0,O0,F0=m.H0,m.J0,m.N0,m.O0,m.F0
    H1,I1,J1,L1,N1,O1,F1=[val(c,1) for c in (H,I,J,L,N,O,F)]
    dg,dq=-b*F0,(1-a)*F1
    cg=lam*(2*l+Q)-h**2-2*H0
    cq=lam*(2*(i+2)+P)+(j+2)**2+2*J1
    assert [deg(x) for x in (cg,cq,I0**2*cg,L1**2*cq)] == [2,2,4,4]
    # Identities that permit cancellation of r,p in the tangent fractions.
    assert -I0*N0*cg == r*I0**2*cg
    assert -L1*O1*cq == -p*L1**2*cq
    assert val(B*F*K*N-I*J*O,0) == -I0*(J0*O0-r*dg)
    assert val(A*F*G*O-H*L*N,1) == -L1*(H1*N1-p*dq)
    print('Shifted tangent numerators and endpoint cancellations verified.')
    assert val(m.R1,0) == -O0*(a*I0*J0+L0*F0*val(m.W,0))+b*N0*val(m.U1,0)
    assert val(m.R2,1) == -N1*((1-b)*L1*H1+I1*F1*val(m.Z,1))+(1-a)*O1*val(m.U2,1)
    assert L0*(a*I0*J0+L0*F0*val(m.W,0)) == F0*(L0**2*val(m.W,0)-a*a*I0)+a*I0*val(m.U1,0)
    assert I1*((1-b)*L1*H1+I1*F1*val(m.Z,1)) == F1*(I1**2*val(m.Z,1)-(1-b)**2*L1)+(1-b)*L1*val(m.U2,1)
    assert val(m.W,0)-val(m.Z,1)==i+l+2*a+2*b
    print('Both contrast evaluations and their difference verified.')
    zz=h+i-f+b
    z0=m.coeff(H*I-B*F*G-L*zz*t,2)
    assert dg+H0*(i+I0)+Q*n-(2*r-h)*I0 == val(m.U2.diff(t)+m.U2,0)
    assert dg-H0*i+L0*zz-h*I0+l*z0 == -val(m.U4.diff(t),0)
    assert lam*L0*(l*z0-2*(h-r)*I0) == -lam*l*val(m.U4,0)+I0*(H0*(lam*l-2*r*(h-r))+2*(h-r)*(r**2*Q-lam*L0))
    print('The two formulas for d_g and the linear-coefficient cancellation verified.')

    # Involution (69) acts on coordinate polynomials before imposing u=0.
    coordinates = (a,b,r,p,f,h,i,j,l,n,o,I0,L0)
    images = (1-b,1-a,-p,-r,-2-f,-2-j,-2-l,-2-h,-2-i,-2-o,-2-n,L1,I1)
    substitution = dict(zip(coordinates, images))
    def iota(expr):
        return expr.compose(substitution)
    u = m.quads[0]
    assert all(iota(iota(z)) == z for z in coordinates)
    assert iota(lam) == lam and iota(Q) == -P and iota(P) == -Q
    assert iota(u) == -u and iota(F0) == F1-u
    assert iota(dg) == -dq+(1-a)*u
    assert iota(m.x8) == -m.y8 and iota(m.y8) == -m.x8
    for z, reflected in ((A,-B),(B,-A),(G,-K),(K,-G),(H,J),(I,L),
                         (N,O),(m.E,m.E),(F,F-u),(m.U1,m.U2-u*B*G),
                         (m.U2,m.U1-u*A*K)):
        assert iota(z) == val(reflected,1-t)
    assert iota(m.k1) == m.k2 and iota(m.k2) == m.k1
    print('Reflection (69) verified. iota(d_g) + d_q = (1-a)u before restriction.')


if __name__ == '__main__':
    main()
