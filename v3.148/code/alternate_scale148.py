"""Negative-grid proof for the two large diagonal resultants."""
from scale148 import *


def alternate(f, g, N):
    # For each negative u write the two symmetric inputs as polynomials in S.
    a, b = f.degrees()[2], g.degrees()[2]
    def rows(w):
        assert not any(w.degrees()[3:]) and w.degrees()[1] == 0
        return [line(get(w, 2, i)) for i in range(w.degrees()[2] + 1)]
    P, Q = rows(f), rows(g)
    assert N == a*b + b*max(h.degree()-i for i,h in enumerate(P)) + a*max(h.degree()-i for i,h in enumerate(Q))
    T = []
    for k in range(7, N+8):
        F, G = [fmpz_poly([v(-k) for v in row]) for row in (P,Q)]
        assert F.degree()==a and G.degree()==b
        T.append(G.resultant(F))
    # A Newton basis built from the opposite end of the negative grid.
    T.reverse()
    C, fac = [], 1
    for i in range(N+1):
        q, r = divmod(T[0],fac)
        assert not r
        C.append(q)
        T = [v-u for u,v in zip(T,T[1:])]
        fac *= i+1
    H = fmpz_poly([])
    for i in range(N,-1,-1):
        H = H*fmpz_poly([N+7-i,1])+C[i]
    return H//H.content()


def main():
    K,L,N=[symm(exact(g,m-n)) for g in Kbuild(u,u,m,n)]
    X,P0,Y,Q0=chart(u,u,m,n)
    ell=(u*u-4*u+3)*m+4*u-9
    psi,chi=u*u-u-1,u*u-u+1
    Z=exact(K,(u-1)*psi)
    T=exact(L,u*u*(u-1)*psi)
    R=Z.resultant(T,4)
    F,=[f for f,e in R.factor()[1] if f.degrees()[2]==10]
    G,H=[exact(Z.resultant(exact(symm(exact(f,X*Y)),u**7),4),u**8*(u-1)) for f in minors(u,u,m,n)]
    P,Q=[alternate(F,g,d) for g,d in zip((G,H),(2380,2272))]
    assert (P.degree(),Q.degree())==(1744,1655)
    D=P.gcd(Q)
    d5=u**5+u**4+u**3-2*u**2+2*u-4
    expected=line(u**221*(u-1)**11*psi**132*chi**110*(u-2)*(u+1)**4*(u-3)**24*d5**2)
    assert D in (expected,-expected)
    print("Both large resultants recovered from 4654 evaluations on negative grids.")
    print("Full gcd degree",D.degree(),"with all exponents verified.")


if __name__=='__main__':
    main()
