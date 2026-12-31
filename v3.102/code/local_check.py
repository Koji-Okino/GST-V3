"""Polynomial identities for (7), (18)-(19) and the example (58)-(59)."""
import limit
from math import prod
from sympy import Matrix, Rational, expand, symbols
from incidence import Incidence, dot, pol, rank, t, vec


def congruences():
    # Formal factor symbols suffice. At G set K=-1 and at K set G=1.
    A,B,F,G,H,I,J,K,L,N,O,lam = symbols("A B F G H I J K L N O lam")
    z,w = A*B*F*H*K*N,A*B*F*G*J*O
    x,y = w-B*H*J*L*N,z-A*H*I*J*O
    E = H*K*N-G*J*O-lam*I*L
    U,V,P = A*F-J*L,B*F+H*I,A*I*O+B*L*N
    at_g = {G:0,K:-1}
    at_k = {G:1,K:0}
    checks = [
        z-w-A*B*F*(E+lam*I*L),
        (x-z).subs(at_g)-B*H*N*U,
        (y-w).subs(at_k)+A*J*O*V,
        L*y.subs(at_g)+A*H*F*P-A*H*I*O*U,
        I*x.subs(at_k)-B*J*F*P+B*J*L*N*V,
        x-y-H*J*(A*I*O-B*L*N)+(z-w),
        K*x-B*J*G*O*(A*F*K-J*L)+B*J*L*(E+lam*I*L),
        G*y-A*H*K*N*(B*F*G-H*I)-A*H*I*(E+lam*I*L),
        (y-w).subs(N,0)+A*J*O*(H*I+B*F*G),
        (x-z).subs(O,0)+B*H*N*(J*L+A*F*K)]
    assert all(expand(p)==0 for p in checks)
    print("Ten polynomial identities for the incidence equations, including the two endpoint cancellations.")


def example():
    b = t**5+2
    forms = list(map(pol, (b,b*(t+t**3),b*t**4,t**9)))
    R = list(map(pol,(t**6+3*t**4,-4*t**3,1+3*t**2,0)))
    nodes = range(1,19)
    obj = Incidence(forms, [(str(i),t-i,[p.eval(i) for p in forms],i<3) for i in nodes])
    assert obj.inf == [0,0,1,1] and dot(R,obj.inf) == pol(1+3*t**2)
    assert dot(R,obj.inf).degree() <= 4
    assert dot(R,forms).is_zero and dot(R,[p.diff() for p in forms]).is_zero
    v, = obj.tangents
    v = v/v[0]
    assert dot(R,vec(v,9)).is_zero
    assert (rank(obj.A),rank(obj.M),rank(obj.A.row_join(obj.target(v)))) == (51,33,52)
    Q,tests = obj.three(v,R)
    # Use derivative evaluations at the simple nodes, then Lagrange interpolation.
    total = 0
    for i, (_,_,_,D,_) in zip(nodes,obj.local(v),strict=True):
        s = D.eval(i)**2 * sum(p.diff().diff().eval(i)*f.eval(i) for p,f in zip(R,forms))/2
        assert s == Q.eval(i)
        total += s/prod(i-j for j in nodes if j!=i)
    assert total == Q.nth(17) == Rational(-14402480017721725,413639548442218787281476572143152)
    h,l = obj.P.nth(17), obj.P.nth(16)
    B = Matrix([[1,0,0],[-h,1,0],[h*h-l,-h,1]])
    assert B.det()==1 and B*Matrix([Q.nth(j) for j in (17,16,15)]) == Matrix(tests)
    Q2,tests2 = obj.three(-3*v,[p*2 for p in R])
    assert Q2==Q*18 and tests2==[u*18 for u in tests]
    print("Example (58): infinity pairing 1+3*t^2. Ranks of A, M8 and augmented A: 51 33 52.")
    print("Lagrange leading coefficient:",total)
    print("Three tests agree with the unit triangular transform. Rescaling by 2 and -3 gives factor 18.")


if __name__=='__main__':
    congruences()
    example()
