"""Reconstruct the nineteen homogeneous boundary rows from their definitions."""
import limit
def compare_rows():
    """Build (27) again from the affine equations, then homogenize by degree.

    GST v3.113 (46)-(54), GST v3.118 (17)-(20).
    No intermediate polynomials or coefficient extractors from degree112
    are used to construct the comparison rows.
    """
    from sympy import Poly, QQ, symbols
    from boundary113 import chart1
    from plane115 import cubics

    t, a, b, f, h, i, X, j, l, Y, n, o, r, p, z = symbols(
        "t a b f h i I0 j l L0 n o r p z")
    coords = (a,b,f,h,i,X,j,l,Y,n,o,r,p)
    lam = h-j-1+n-o
    P, Q = j+l+f-a+1-2*o, h+i+f-b+2-2*n
    A, B, K = t-a, t-b, t-1
    H, N = t**2+h*t+r*Q, t**2+n*t-r*X
    J, O = t**2+j*t+p*P-j-1, t**2+o*t+p*(Y+l+1)-o-1
    I, L = t**2+i*t+X, t**2+l*t+Y
    F0 = 2*O.subs(t,0)-J.subs(t,0)-Y-j*l+a*f-a+f+o*(P-2)
    F = t**2+f*t+F0
    W, V = -t+i+2*b+1-2*(n-o), t-l-2*a-2*(n-o)
    def coeff(expr,k):
        return Poly(expr,t).nth(k)
    U1, U2 = J*L+A*F*K-t*O*(2*t+P-2), H*I+t*B*F-K*N*(2*t+Q)
    # Divide by monic quadratics instead of using the stored constants.
    U3 = Poly(J*L-A*F*K,t).rem(Poly(I,t)).as_expr()
    U4 = Poly(H*I-t*B*F,t).rem(Poly(L,t)).as_expr()
    E = H*K*N-t*J*O-lam*I*L
    Dstar = A*I*O-B*L*N
    RJ = J*Dstar-A*B*F*K*N-L*O*F*W
    RH = H*Dstar+t*A*B*F*O-I*N*F*V
    alpha, beta = h-r, j+2-p
    first = [2*r*alpha-lam*l, 2*p*beta+lam*(i+2),
             4*alpha**2*Y-lam*l**2*Q,
             Y*alpha**2*(i+2)**2*P+(X+i+1)*beta**2*l**2*Q]
    quads = [coeff(U2,2),coeff(E,3),coeff(RJ,5),coeff(RH,5)]
    last = [U4.subs(t,0),U3.subs(t,1)]
    system = [U1.subs(t,0),U2.subs(t,1),
              coeff(U3,0),coeff(U3,1),coeff(U4,0),coeff(U4,1),
              coeff(E,2),coeff(RJ,4),coeff(RH,4)]
    degrees = [2,2,4,6]+[2]*4+[3]*11
    for pos,(expr,ref,deg) in enumerate(zip(
            first+quads+last+system,chart1+cubics(),degrees,strict=True),1):
        lifted = Poly(expr,*coords,domain=QQ).homogenize(z)
        assert lifted.total_degree()==deg, pos
        assert lifted==Poly(ref,*coords,z,domain=QQ), pos
    print("All 19 homogeneous rows of v3.119 (27) agree coefficient by coefficient.")
    print("Four quadrics in order: [2]U2, [3]E, [5]RJ, [5]RH.")



if __name__=='__main__':compare_rows()

def closure():
    from sympy import symbols,expand,diff
    from boundary113 import H,J,O,U,V,F,N,A,B,R,T,X,Y,z,Zb,Sb,D,lam,p0,q0,restrictions
    L,P,Q=symbols('lambda P Q')
    tr={N:L-H+J+O,A:J+V+F-2*O-P,B:3*H+U+F-2*J-2*O-2*L-Q,z:0}
    assert all(expand(a.xreplace(tr)-b)==0 for a,b in zip([lam,p0,q0],[L,P,Q]))
    def bd(poly):
        return expand(poly.xreplace(tr).subs({L:0,R:0,T:0}))
    Z,S=bd(Zb),bd(Sb)
    assert not (Z.has(X,Y) or S.has(X,Y))
    assert bd(restrictions[-2])==expand(-Y*Z) and bd(restrictions[-1])==expand(-(X+U)*S)
    assert diff(bd(D),X)==J**2*V**2*Q
    assert diff(S,Q)==diff(S,H)==0
    assert diff(S,J)==2*(V-U) and diff(Z,Q)==V-F
    print('On the boundary, Z_h (derivative):',diff(Z,H))
    assert expand(diff(Z,H)-3*F-U+4*V)==0
    print('Closure chart: boundary Jacobian identities verified.')
if __name__=='__main__':closure()
