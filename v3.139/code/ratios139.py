"""Check the two affine identities and the ratio relation at the zero of h."""
import limit
from flint import fmpz_mpoly_ctx


def identities():
    r,h,k,h1,a,c,d,ell,j,m,n = fmpz_mpoly_ctx.get(
        ("r","h","k","h1","a","c","d","ell","j","m","n")).gens()
    # Verify the polynomial identity in (29) before imposing b = m*a+n*h.
    # The spare variable k is free here and serves as b.
    Z = h*(j+ell)-ell*r*(k-a)
    assert k*(a*Z-h**2*c)-a*(k*(Z+ell*h)-h**2*d) == h*(h*(a*d-k*c)-ell*a*k)
    b = m*a+n*h
    Z = h*(j+ell)-ell*r*(b-a)
    F = h*(a*d-b*c)-ell*a*b
    G = a*Z-h**2*c
    J = b*(Z+ell*h)-h**2*d
    P = h*(d-m*c)-ell*b-n*Z
    assert F-n*G == a*P
    assert J-m*G == -h*P
    Y = k*(d-m*c-n*j-ell*(2*n-n**2*r))+ell*m*a
    assert k*P-h*Y == ell*a*(r*(k*n*(m-1)-m*h1)+m*(r*h1-k-h))
    b0 = m*a
    F0,G0,J0 = -ell*a*b0,-ell*r*a*(b0-a),-ell*r*b0*(b0-a)
    assert J0 == m*G0
    assert F0-n*G0 == ell*a**2*(n*r*(m-1)-m)
    print("Ratio relation and the two affine identities verified.")


if __name__ == "__main__":
    identities()
