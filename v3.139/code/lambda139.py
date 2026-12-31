"""Coefficient and endpoint identities for lambda in the scale algebra."""
import limit
from flint import fmpz_mpoly_ctx


def slopes():
    t,r,u,v,x,p,y,q,e,H,J,F,o = fmpz_mpoly_ctx.get(
        ("t","r","u","v","x","p","y","q","e","H","J","F","o")).gens()
    # e is ell/2; H,J,F,o denote slopes.
    a,b = r*u*p,1-r*v*q
    i,l = r*(q-x)-1,r*(y-p)-1
    n = o+i-l-a+b-r*e
    lam = H-J-1+n-o
    cp = J+l+F-a-1-2*o
    cq = H+i+F-b-2*n+2
    def M(d):
        return t*t+d*t
    def degree_at_most_two(P):
        return not P or P.degrees()[0] <= 2
    # The constant terms of monic quadratics do not affect t^3 and t^4.
    assert degree_at_most_two(M(J)*M(l)+(t-a)*M(F)*(t-1)-t*M(o)*(2*t+cp))
    assert degree_at_most_two(M(H)*M(i)+(t-b)*M(F)*t-(t-1)*M(n)*(2*t+cq))
    assert lam == -(cp-cq)+r*(2*(q-x-y+p)-4*u*p-4*v*q-3*e)
    print("Both quotient slopes and the formula for lambda verified.")


def endpoints():
    r,u,v,x,p,y,q,s,tau,e,cp,cq,lam,H,J = fmpz_mpoly_ctx.get(
        ("r","u","v","x","p","y","q","s","tau","e","cp","cq","lam","H","J")).gens()
    # H and J now stand for H(0), J(1).  e=ell/2.
    C,h = e*cq,e*(cp-cq)
    I0,L0,I1,L1 = r*x,r*p,r*q,r*y
    N0,O1 = -r*u*x*s,r*v*y*tau
    q0 = H*I0+N0*cq
    p1 = J*L1-O1*(2+cp)
    l0 = -H*N0-lam*I0*L0
    l1 = -J*O1-lam*I1*L1
    assert I0*(C*s**2*u**2-e*lam*r*p) == e*(l0-u*s*q0)
    assert L1*((C+h+2*e)*tau**2*v**2+e*lam*r*q) == e*(-l1-v*tau*p1)
    print("Both signed endpoint square relations verified.")


if __name__ == "__main__":
    slopes()
    endpoints()
