"""Polynomial identities for the invertibility of h at length three."""
import limit
from flint import fmpz_mpoly_ctx


def exact(F, G):
    H, rest = divmod(F, G)
    assert not rest and H*G == F
    return H


def coeff(F, n):
    for i in range(n):
        F = exact(F.derivative("t"), i+1)
    return F.subs({"t":0})


def leads():
    t,r,u,v,x,p,y,q = fmpz_mpoly_ctx.get(("t","r","u","v","x","p","y","q")).gens()
    K = t-1
    I,L = (t*K+r*((1-t)*a+t*b) for a,b in ((x,q),(p,y)))
    A,B = t-r*u*p,K+r*v*q
    W,V = r*u**2*x-t,K+r*v**2*y
    P = exact(L**2*W + A**2*I*K, r*t)
    Q = exact(I**2*V - B**2*L*t, r*K)
    k = (1+u**2)*x+(1-2*u)*p
    m = (1+v**2)*y+(1-2*v)*q
    ell = k+p+q-2*x-2*y
    assert P.degrees()[0] == Q.degrees()[0] == 3
    assert coeff(P,3) == ell and coeff(Q,3) == ell + m-k
    print("Both cubic leading coefficients equal ell on the endpoint relation.")


def factor():
    # Expand (8) from (6) and F*T = A*I*O-B*L*N in v3.119.
    t,A,B,I,L,N,O,W,V = fmpz_mpoly_ctx.get(("t","A","B","I","L","N","O","W","V")).gens()
    K = t-1
    FT = A*I*O-B*L*N
    JT = A*B*K*N+L*O*W
    HT = I*N*V-A*B*t*O
    assert L*JT + A*K*FT == O*(L**2*W+A**2*I*K)
    assert I*HT + B*t*FT == N*(I**2*V-B**2*L*t)
    print("Both identities giving the common quadratic verified.")


def unit():
    t,r,h,ell,C,f,g,a,b,c,j = fmpz_mpoly_ctx.get(
        ("t","r","h","ell","C","f","g","a","b","c","j")).gens()
    U = t*(t-1)+(1-t)*f+t*g
    Q = U*(ell*t+C)
    D = h*U
    assert coeff(D,2) == h and coeff(Q,2) == C+ell*(g-f-1)
    e0,e1 = D.subs({"t":0})-r*a,D.subs({"t":1})-r*b
    e2,e3 = Q.subs({"t":0})-r*c,coeff(Q,2)-j
    Z = h*(j+ell)-ell*r*(b-a)
    assert Z-h*C == ell*(e1-e0)-h*e3
    assert r*(h*c-a*C) == C*e0-h*e2
    # In the case a=h*A, the quotient G/h belongs to the fiber ideal.
    A = t  # reuse the indeterminate after t-evaluation
    G = a*Z-h**2*c
    quotient = A*Z-h*c
    assert G-h*quotient == (a-h*A)*Z
    assert r*quotient == r*A*(Z-h*C)-r*C*(a-h*A)-C*e0+h*e2
    print("Z = h*C, h*c = a*C and the identity for G/h verified.")


if __name__ == "__main__":
    leads()
    factor()
    unit()
